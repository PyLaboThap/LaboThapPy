"""
Radial (centrifugal) compressor sizing: impeller + vaneless diffuser, mean line (2026-12-24 rewrite).

Design model of Meroni et al., Applied Energy 232 (2018) 139-156 (Meroni PhD thesis DTU 2018, ch. 4.2, Table 4.1):
decision variables psi_is, r1s/r2, r1h/r1s, b2/r2, beta2b (and the speed if bounded), blade number from eq. 4.1.
The geometry is evaluated with the equations of the off-design model (component/compressor/compressor_radial_mean_line.py),
so that the off-design model gives the design point back.
Changes against Meroni (Basile 2026-12-24): inlet blade angles from the flow at zero incidence loss (no decision
variable), vaneless diffuser radius from the radial integration up to the exit static pressure (Meroni: lumped
relations with CP fixed to 0.44).
Vaned diffuser (params diffuser = 'vaned', 2026-12-24): vaneless space up to r3 = r3_r2 r2, vane inlet angle = flow
angle (zero incidence), throat opening o4 = 2 pi r3/Z_vd cos(alpha3b) - t_b3, vane exit radius r5 = r5_r3 r3 (decision
variable), exit angle from the exit static pressure (Meroni p. 90).
"""

import pickle
import warnings

import numpy as np
import pyswarms as ps
import CoolProp.CoolProp as CP
from joblib import Parallel, delayed

from labothappy.component.compressor.compressor_radial_mean_line import CompressorRadialMeanLine


# Parallel PSO (2026-12-24): one design object per worker process, rebuilt when the case changes
_WORKER_DESIGN = None
_WORKER_CASE = None


def _evaluate_particle(x, fluid, params, inputs):
    """PSO cost of the design variables x, in a worker process."""
    global _WORKER_DESIGN, _WORKER_CASE
    warnings.filterwarnings("ignore")
    case = pickle.dumps((fluid, params, inputs))
    if _WORKER_DESIGN is None or case != _WORKER_CASE:
        _WORKER_DESIGN = RadialCPMLDesign(fluid)
        _WORKER_DESIGN.set_inputs(**inputs)
        _WORKER_DESIGN.set_parameters(**params)
        _WORKER_CASE = case
    return _WORKER_DESIGN.designSystem(np.asarray(x, dtype=float))


class RadialCPMLDesign(object):
    """
    Inputs : mdot [kg/s], p0_su [Pa], T0_su [K] (total inlet), p_ex [Pa] (STATIC pressure at the diffuser exit).
    Parameters:
      Omega [rpm] (or Omega_bounds), t_b (blade thickness [m]; or t_b1, t_b2), eps_imp (tip clearance [m]),
      eps_bf_imp (backface clearance [m]), k_imp (roughness [m]), b3_b2_ratio (default 1), r3_r2_max (default 3),
      bounds psi_is_bounds, r1s_r2_bounds, r1h_r1s_bounds, b2_r2_bounds, xhi2_bounds (beta2b [deg]),
      constraints M1s_rel_max, M1_rel_max, W2_W1s_min, alpha2_max [deg], o1_min, o1_max [m], DR_min, DR_max,
      U2_max [m/s], r3_r2_min, r3_r2_max.
      Vaned diffuser: diffuser = 'vaned', Z_vd [-], r3_r2 (vaneless space, default 1.05), t_b3, t_b5 (vane thickness at the
      throat and exit [m], default 0), r5_r3_bounds; constraint alpha5_max [deg] (default 85).
    Results: eta_is (total-to-static), eta_is_tt, W_dot, geometry (params), export_params_dict().
    """

    def __init__(self, fluid):
        self.fluid = fluid
        self.inputs = {}
        self.params = {}
        self.comp = CompressorRadialMeanLine()
        self.reject_reason = None

    def set_inputs(self, **inputs):
        for key, value in inputs.items():
            self.inputs[key] = value

    def set_parameters(self, **parameters):
        for key, value in parameters.items():
            self.params[key] = value

    #%% Geometry from the design variables

    def build_geometry(self, psi_is, r1s_r2, r1h_r1s, b2_r2, beta2b_deg, Omega):
        """Impeller geometry [m, rad] of the design variables. Omega [rpm]."""
        p, comp = self.params, self.comp
        comp.set_inlet(self.inputs['p0_su'], self.inputs['T0_su'], self.fluid)
        s0 = comp.states['0']
        omega = Omega*2*np.pi/60

        # Exit radius from the isentropic work coefficient psi_is = Dh0s/u2^2 (Dh0s to the static exit pressure)
        h_is = comp.state(CP.PSmass_INPUTS, self.inputs['p_ex'], s0['S'])['H']
        self.Dh0s = h_is - s0['H']
        u2 = np.sqrt(self.Dh0s/psi_is)
        r2 = u2/omega
        r1s = r1s_r2*r2
        r1h = r1h_r1s*r1s
        b2 = b2_r2*r2

        # Blade number, Meroni eq. 4.1 (no splitter blades), with the total-to-static pressure ratio
        PR = self.inputs['p_ex']/self.inputs['p0_su']
        Z_full = int(np.floor(12.03 + 2.544*PR))

        # Axial length: former code r2 (0.1 + 2 phi), phi = 4 Q/(pi u2 (2 r2)^2) (source not given in the code)
        Q = self.inputs['mdot']/s0['D']
        phi = 4*Q/(np.pi*u2*(2*r2)**2)
        L_z = r2*(0.1 + 2*phi)

        t_b1 = p.get('t_b1', p.get('t_b'))
        t_b2 = p.get('t_b2', p.get('t_b'))

        # Inlet blade angles: flow angle at the RMS radius at zero incidence loss, beta1_opt = beta1 (Meroni eq. C.1:
        # tan(beta1b) = A_th1/A1 tan(beta1)), A_th1 depends on beta1b: fixed point. tan(beta) proportional to r.
        r1 = np.sqrt((r1s**2 + r1h**2)/2)
        A1 = np.pi*(r1s**2 - r1h**2)
        h01, s01 = s0['H'], s0['S']
        rho1 = s0['D']
        for _ in range(100):
            vm1 = self.inputs['mdot']/(rho1*A1)
            rho_new = comp.state(CP.HmassSmass_INPUTS, h01 - vm1**2/2, s01)['D']
            if abs(rho_new - rho1) < 1e-12*rho1:
                break
            rho1 = rho_new
        tan_beta1 = omega*r1/vm1
        beta1b = np.arctan(tan_beta1)
        for _ in range(100):
            A_th1 = A1 - Z_full*t_b1*(r1s - r1h)/np.cos(beta1b)
            beta1b_new = np.arctan(A_th1/A1*tan_beta1)
            if abs(beta1b_new - beta1b) < 1e-12:
                break
            beta1b = beta1b_new
        beta1bs = np.arctan(np.tan(beta1b)*r1s/r1)
        beta1bh = np.arctan(np.tan(beta1b)*r1h/r1)

        return dict(r1s=r1s, r1h=r1h, r2=r2, b2=b2, L_z=L_z, Z_full=Z_full, Z_splitter=0, LR_splitter=0,
                    beta1bs=beta1bs, beta1bh=beta1bh, beta2b=np.radians(beta2b_deg), t_b1=t_b1, t_b2=t_b2,
                    eps_a=p['eps_imp'], eps_r=p['eps_imp'], eps_b=p['eps_bf_imp'], k_s=p['k_imp'])

    #%% One design

    def design_point(self, psi_is, r1s_r2, r1h_r1s, b2_r2, beta2b_deg, Omega=None, r5_r3=None):
        """
        One design without optimisation. Omega [rpm] (default params['Omega']); r5_r3: vane exit / inlet radius ratio
        (vaned diffuser only). Raises ValueError with the reason when the design cannot be solved (choked row, exit
        pressure not reached). Returns eta_is (total-to-static).
        """
        Omega = self.params['Omega'] if Omega is None else Omega
        self.Omega = Omega
        comp = self.comp
        comp.params = {}
        comp.set_parameters(**self.build_geometry(psi_is, r1s_r2, r1h_r1s, b2_r2, beta2b_deg, Omega))
        comp.solve_impeller(self.inputs['mdot'], Omega)
        if self.params.get('diffuser', 'vaneless') == 'vaned':
            self.design_vaned_diffuser(r5_r3)
            comp.performance(comp.states['5'], comp.states['05'])
        else:
            comp.vaneless_design_radius(self.inputs['p_ex'], b3_b2=self.params.get('b3_b2_ratio', 1.0),
                                        r3_r2_max=self.params.get('r3_r2_max', 3.0))
            comp.performance(comp.states['3'], comp.states['03'])
        self.eta_is, self.eta_is_tt, self.W_dot = comp.eta_is, comp.eta_is_tt, comp.W_dot
        return self.eta_is

    def design_vaned_diffuser(self, r5_r3):
        """Vaneless space up to r3 = r3_r2 r2, then vaned diffuser: inlet vane angle = flow angle, throat opening from
        the vane pitch, exit angle from the exit static pressure (see the module docstring)."""
        p, comp = self.params, self.comp
        cp = comp.params
        cp['r3'] = p.get('r3_r2', 1.05)*cp['r2']
        cp['b3'] = p.get('b3_b2_ratio', 1.0)*cp['b2']
        comp.vaneless_offdesign()
        alpha3b = comp.velocities['alpha3']
        cp['Z_vd'] = p['Z_vd']
        cp['alpha3b'] = alpha3b
        cp['o4'] = 2*np.pi*cp['r3']/p['Z_vd']*np.cos(alpha3b) - p.get('t_b3', 0.0)
        cp['b4'] = cp['b3']
        cp['b5'] = cp['b3']
        cp['r5'] = r5_r3*cp['r3']
        cp['t_b5'] = p.get('t_b5', 0.0)
        if cp['o4'] <= 0:
            raise ValueError("vaned diffuser: throat opening <= 0 (vane thickness larger than the pitch)")
        comp.vaned_design_angle(self.inputs['p_ex'], alpha5_max=np.radians(p.get('alpha5_max', 85.0)))

    def constraint_values(self):
        """Values checked against the constraints of Meroni Table 4.1."""
        comp, p = self.comp, self.comp.params
        V, g, st1 = comp.velocities, comp.geometry, comp.states['1']
        pitch1 = 2*np.pi*g['r1']/p['Z_full']
        return dict(M1s_rel=V['w1s']/st1['A'],
                    M1_rel=V['w1']/st1['A'],
                    W2_W1s=V['w2']/V['w1s'],
                    alpha2=np.degrees(V['alpha2']),
                    o1=pitch1*np.cos(g['beta1b']) - p['t_b1'],
                    DR=1 - V['vu2']/(2*V['u2']),            # degree of reaction, no inlet swirl
                    U2=V['u2'],
                    r3_r2=p['r3']/p['r2'])

    def designSystem(self, x):
        """Objective of the PSO: -eta_is + penalties (1000 + 0 when the design cannot be solved)."""
        self.reject_reason = None
        vaned = self.params.get('diffuser', 'vaneless') == 'vaned'
        r5_r3 = x[5] if vaned else None
        n_base = 6 if vaned else 5
        Omega = x[n_base] if len(x) > n_base else None
        try:
            self.design_point(*x[:5], Omega=Omega, r5_r3=r5_r3)
        except ValueError as error:
            self.reject_reason = str(error)
            return 1000

        p = self.params
        values = self.constraint_values()
        self.error_log = []
        penalty = 0.0
        maxima = dict(M1s_rel='M1s_rel_max', M1_rel='M1_rel_max', alpha2='alpha2_max', o1='o1_max', DR='DR_max',
                      U2='U2_max', r3_r2='r3_r2_max')
        minima = dict(W2_W1s='W2_W1s_min', o1='o1_min', DR='DR_min', r3_r2='r3_r2_min')
        if vaned:
            # r3 is fixed by r3_r2 with a vaned diffuser: the vaneless radius ratio constraints do not apply
            del maxima['r3_r2'], minima['r3_r2']
        for name, key in maxima.items():
            if key in p and values[name] > p[key]:
                delta = (values[name] - p[key])/abs(p[key])
                penalty += delta
                self.error_log.append((name, delta))
        for name, key in minima.items():
            if key in p and values[name] < p[key]:
                delta = (p[key] - values[name])/max(abs(p[key]), 1e-12)
                penalty += delta
                self.error_log.append((name, delta))
        return -self.eta_is + 100*penalty

    #%% Optimisation

    def design(self, n_particles=100, max_iter=100, patience=15, n_jobs=-1):
        """PSO on the design variables. n_jobs: worker processes for the particles (joblib; -1 = all cores, 1 = serial,
        same results)."""
        names = ['psi_is_bounds', 'r1s_r2_bounds', 'r1h_r1s_bounds', 'b2_r2_bounds', 'xhi2_bounds']
        if self.params.get('diffuser', 'vaneless') == 'vaned':
            names.append('r5_r3_bounds')
        if 'Omega_bounds' in self.params:
            names.append('Omega_bounds')
        lower = np.array([self.params[name][0] for name in names], dtype=float)
        upper = np.array([self.params[name][1] for name in names], dtype=float)

        def objective(X):
            if n_jobs == 1:
                return np.array([self.designSystem(x) for x in X], dtype=float)
            costs = Parallel(n_jobs=n_jobs)(delayed(_evaluate_particle)(x, self.fluid, self.params, self.inputs)
                                            for x in X)
            return np.array(costs, dtype=float)

        optimizer = ps.single.GlobalBestPSO(n_particles=n_particles, dimensions=len(names),
                                            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7}, bounds=(lower, upper))
        tol = 1e-3
        best_cost = np.inf
        no_improve = 0
        for i in range(max_iter):
            optimizer.optimize(objective, iters=1, verbose=False)
            current_best = optimizer.swarm.best_cost
            print(f"Iteration {i + 1}/{max_iter}: best cost {current_best:.5f}")
            if current_best < best_cost - tol:
                best_cost = current_best
                no_improve = 0
            else:
                no_improve += 1
            if no_improve >= patience:
                print("Stopping early due to stagnation.")
                break
        self.best_pos = optimizer.swarm.best_pos
        self.designSystem(self.best_pos)
        return self.best_pos

    #%% Export

    def export_params_dict(self):
        """Geometry for the off-design model: CompressorRadialMeanLine.set_parameters(**export) works, plus the design
        point (mdot_rated [kg/s], N_rot_rated [rpm], p0_su, T0_su, p_ex [Pa], efficiencies)."""
        params = dict(self.comp.params)
        params.update(type='Radial Compressor', mdot_rated=self.inputs['mdot'], N_rot_rated=self.Omega,
                      p0_su=self.inputs['p0_su'], T0_su=self.inputs['T0_su'], p_ex=self.inputs['p_ex'],
                      W_dot_rated=self.W_dot, total_to_static_efficiency=self.eta_is,
                      total_to_total_efficiency=self.eta_is_tt)
        return params


if __name__ == "__main__":

    case = "CO2"   # "CO2" / "R134a" / "Air"

    if case == "CO2":
        # Inlet conditions of the Sandia sCO2 compressor (Meroni Table C.1; Wright et al. 2010), vaned diffuser with
        # 17 vanes after a short vaneless space (r3/r2 = 1.02) as the Sandia compressor. About 3 s per design.
        Comp_des = RadialCPMLDesign('CO2')
        Comp_des.set_inputs(mdot=2.15, p0_su=76.9*1e5, T0_su=305.97, p_ex=96.894*1e5)
        Comp_des.set_parameters(t_b=0.762*1e-3, eps_imp=0.254*1e-3, eps_bf_imp=0.254*1e-3, k_imp=0.01*1e-3,
                                Omega=50000, psi_is_bounds=[0.3, 1.1], r1s_r2_bounds=[0.4, 0.7],
                                r1h_r1s_bounds=[0.25, 0.4], b2_r2_bounds=[0.02, 0.1], xhi2_bounds=[20, 55],
                                diffuser='vaned', Z_vd=17, r3_r2=1.02, r5_r3_bounds=[1.1, 1.6])

    elif case == "R134a":
        # Inlet conditions of the Schiffmann and Favrat compressor (Meroni Table C.1)
        Comp_des = RadialCPMLDesign('R134a')
        Comp_des.set_inputs(mdot=0.039, p0_su=1.65*1e5, T0_su=265, p_ex=3.8775*1e5)
        Comp_des.set_parameters(t_b=0.1*1e-3, eps_imp=0.15*1e-3, eps_bf_imp=1*1e-3, k_imp=0.01*1e-3,
                                Omega=180000, psi_is_bounds=[0.3, 0.8], r1s_r2_bounds=[0.4, 0.7],
                                r1h_r1s_bounds=[0.25, 0.4], b2_r2_bounds=[0.02, 0.3], xhi2_bounds=[20, 55])

    elif case == "Air":
        # Inlet conditions of the Eckardt O compressor (Meroni Table C.1)
        Comp_des = RadialCPMLDesign('Air')
        Comp_des.set_inputs(mdot=5.32, p0_su=1.01325*1e5, T0_su=288.15, p_ex=1.8*1e5)
        Comp_des.set_parameters(t_b=2.11*1e-3, eps_imp=0.372*1e-3, eps_bf_imp=0.372*1e-3, k_imp=0.002*1e-3,
                                Omega=14000, psi_is_bounds=[0.3, 1.1], r1s_r2_bounds=[0.4, 0.7],
                                r1h_r1s_bounds=[0.25, 0.4], b2_r2_bounds=[0.02, 0.15], xhi2_bounds=[0, 55])

    # Constraints of Meroni Table 4.1
    Comp_des.set_parameters(M1s_rel_max=1.4, M1_rel_max=0.9, W2_W1s_min=0.25, alpha2_max=85.0, o1_min=1e-3,
                            o1_max=50e-3, DR_min=-0.1, DR_max=0.9, U2_max=400.0, r3_r2_min=1.05, r3_r2_max=2.0)

    Comp_des.design(n_particles=30, max_iter=30, patience=8)
    print(f"eta_ts = {Comp_des.eta_is:.4f}, eta_tt = {Comp_des.eta_is_tt:.4f}, W_dot = {Comp_des.W_dot/1e3:.2f} kW")
    print({k: round(float(v), 5) for k, v in Comp_des.export_params_dict().items() if np.isscalar(v)
           and not isinstance(v, str)})
