"""
Radial (centrifugal) compressor, mean-line model: impeller + vaneless diffuser (2026-12-24 rewrite).

Model of Meroni et al., Applied Energy 232 (2018) 139-156, reproduced in Meroni A, PhD thesis, DTU 2018 (DCAMM S251),
ch. 4.2 (eq. 4.3-4.17, 4.24-4.27) and Appendix C (losses, slip). Losses: correlations/turbomachinery/loss_models/
radial_compressor_losses.py.

Stations: 0 total inlet, 1 impeller inlet (RMS radius, upstream of the blades), th inducer throat, 2 impeller exit,
3 vaneless diffuser exit (= vane leading edge when a vaned diffuser follows), 4 vaned diffuser throat, 5 vane exit. Angles in rad from the meridional direction, magnitudes (backsweep beta2b > 0).
The same equations are used by the sizing model (sizing/turbomachinery/compressor/radial/sizing_1D).
"""

from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.work_connector import WorkConnector
from labothappy.correlations.turbomachinery.loss_models import radial_compressor_losses as losses

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import CoolProp.CoolProp as CP
import numpy as np


class CompressorChokedError(ValueError):
    """The row ('inducer' / 'impeller exit') cannot pass the mass flow."""

    def __init__(self, row, m_dot):
        self.row, self.m_dot = row, m_dot
        super().__init__(f"{row} choked: cannot pass {m_dot:.4g} kg/s")


class CompressorRadialMeanLine(BaseComponent):
    """
    Radial compressor, impeller + vaneless diffuser (+ optional vaned diffuser), mean line.

    Inputs : P_su [Pa], T_su [K] (TOTAL inlet state), N_rot [rpm], m_dot [kg/s], fluid.
    Result : P_ex = static pressure at the diffuser exit (station 3, or 5 with vanes) [Pa], h_ex = total enthalpy [J/kg],
             W_dot [W], eta_is (total-to-static), eta_is_tt.

    Parameters (geometry, SI, angles in rad from meridional, magnitudes):
      r1s, r1h      : impeller inlet shroud and hub radii [m]
      r2, b2        : impeller exit radius and blade height [m]
      L_z           : impeller axial length [m]
      Z_full        : number of full blades [-];  Z_splitter (default 0), LR_splitter (length ratio, default 0)
      beta1bs, beta1bh, beta2b : blade angles at the inlet shroud, inlet hub and exit [rad]
      t_b1, t_b2    : blade thickness at the inlet and exit [m]
      eps_a, eps_r, eps_b : axial, radial and backface clearances [m]
      k_s           : surface roughness [m]
      r3, b3        : vaneless diffuser exit radius and width [m]
      Vaned diffuser (optional, present when Z_vd is given; eq. 4.18-4.23, C.17-C.20):
      Z_vd          : number of vanes [-]
      alpha3b, alpha5b : vane inlet and exit angles from the radial direction [rad]
      o4, b4        : throat opening and width [m] (b4 default b3);  o5, b5: exit opening and width [m] (b5 default b4)
      r5            : vane exit radius [m] (vane leading edge at r3)
      backend       : fluid properties 'auto' (default: HEOS near the critical point / two-phase, else tables),
                      'HEOS' or 'BICUBIC' (see set_fluid)
      k_vaneless    : constant of the vaneless friction factor C_f = k (1.8e5/Re)^0.2 (default 0.005, Meroni p. 91;
                      Japikse range 0.005-0.02). Re = rho2 U2 r2 / mu2, see vaneless_integrate.
    """

    def __init__(self):
        super().__init__()
        self.su = MassConnector()
        self.ex = MassConnector()
        self.W = WorkConnector()
        self.AS = None
        self.AS_heos = None
        self.AS_tables = None
        self.backend = 'HEOS'
        self.states = {}
        self.velocities = {}
        self.losses = {}

    def get_required_inputs(self):
        return ['P_su', 'T_su', 'N_rot', 'fluid', 'm_dot']

    def get_required_parameters(self):
        return ['r1s', 'r1h', 'r2', 'b2', 'L_z', 'Z_full', 'beta1bs', 'beta1bh', 'beta2b', 't_b1', 't_b2',
                'eps_a', 'eps_r', 'eps_b', 'k_s', 'r3', 'b3']

    #%% Fluid states

    def set_fluid(self, fluid, P_su=None, T_su=None):
        """
        Fluid properties (2026-12-24): exact equation of state (HEOS) near the critical point or when the flow may reach
        the two-phase region, else CoolProp tables (BICUBIC&HEOS, about 10 times faster, density within ~1e-6 of HEOS).
        params 'backend': 'auto' (default), 'HEOS' or 'BICUBIC' (forced). Choice from the inlet total state (P_su, T_su):
          HEOS when 0.9 < T/Tc < 1.2 and 0.5 < p/pc < 2 (near critical), or when the isentropic expansion from the inlet
          to h01 - 0.75 a01^2 (local Mach number about 1.2) is two-phase.
        Result: self.backend, self.backend_reason.
        """
        heos = getattr(self, 'AS_heos', None)
        if heos is None or heos.fluid_names()[0].lower() != fluid.lower():
            self.AS_heos = CP.AbstractState('HEOS', fluid)
            self.AS_tables = None
        heos = self.AS_heos

        choice = self.params.get('backend', 'auto')
        reason = 'forced'
        if choice == 'auto':
            choice, reason = 'BICUBIC', 'far from the critical point and from the two-phase region'
            if P_su is not None:
                heos.update(CP.PT_INPUTS, P_su, T_su)
                T_reduced = T_su/heos.T_critical()
                p_reduced = P_su/heos.p_critical()
                h01, s01, a01 = heos.hmass(), heos.smass(), heos.speed_sound()
                heos.update(CP.HmassSmass_INPUTS, h01 - 0.75*a01**2, s01)
                if 0.9 < T_reduced < 1.2 and 0.5 < p_reduced < 2:
                    choice, reason = 'HEOS', f"near the critical point (T/Tc = {T_reduced:.3f}, p/pc = {p_reduced:.3f})"
                elif heos.phase() == CP.iphase_twophase:
                    choice, reason = 'HEOS', "the expansion to Mach ~1.2 from the inlet is two-phase"
        if choice == 'HEOS':
            self.AS = heos
        else:
            if self.AS_tables is None:
                self.AS_tables = CP.AbstractState('BICUBIC&HEOS', fluid)
            self.AS = self.AS_tables
        self.backend, self.backend_reason = choice, reason
        self._p_guess = P_su

    def update(self, CP_INPUTS, value_1, value_2):
        """AS.update, with (h, s) inputs added for the tables (not supported by CoolProp): Newton on ln(p) along the
        isentrope, dh = dp/rho (same method as the radial turbine model)."""
        if CP_INPUTS != CP.HmassSmass_INPUTS or self.backend == 'HEOS':
            self.AS.update(CP_INPUTS, value_1, value_2)
            return
        h, s = value_1, value_2
        pressure = self._p_guess
        for _ in range(30):
            self.AS.update(CP.PSmass_INPUTS, pressure, s)
            step = self.AS.rhomass()*(h - self.AS.hmass())/pressure
            pressure = pressure*np.exp(min(max(step, -1), 1))
            if abs(step) < 1e-12:
                break
        else:
            raise ValueError(f"no state found at h = {h:.6g} J/kg, s = {s:.6g} J/kg/K (tables)")
        self.AS.update(CP.PSmass_INPUTS, pressure, s)
        self._p_guess = pressure

    def state(self, CP_INPUTS, value_1, value_2):
        """Updates AS and returns a dict of the state: H, S, P, D, T, A (speed of sound), V (viscosity), Q (quality).
        Two-phase states (e.g. inducer throat of CO2 compressors near the critical point) are equilibrium mixtures:
        speed of sound not defined (nan), viscosity of the saturated liquid and vapour weighted by the quality."""
        self.update(CP_INPUTS, value_1, value_2)
        result = {'H': self.AS.hmass(), 'S': self.AS.smass(), 'P': self.AS.p(), 'D': self.AS.rhomass(),
                  'T': self.AS.T(), 'Q': -1.0}
        if self.backend == 'HEOS' and self.AS.phase() == CP.iphase_twophase:
            quality = self.AS.Q()
            result['Q'] = quality
            result['A'] = np.nan
            mu_liquid = self.AS.saturated_liquid_keyed_output(CP.iviscosity)
            mu_vapour = self.AS.saturated_vapor_keyed_output(CP.iviscosity)
            result['V'] = (1 - quality)*mu_liquid + quality*mu_vapour
        else:
            result['A'] = self.AS.speed_sound()
            result['V'] = self.AS.viscosity()
        return result

    def property(self, CP_INPUTS, value_1, value_2, key):
        """One property of a state (key 'D', 'P', 'S' or 'H'): faster than state(), used inside the root searches
        (no speed of sound, no viscosity)."""
        self.update(CP_INPUTS, value_1, value_2)
        if key == 'D':
            return self.AS.rhomass()
        if key == 'P':
            return self.AS.p()
        if key == 'S':
            return self.AS.smass()
        return self.AS.hmass()

    #%% Geometry derived from the parameters

    def derived_geometry(self):
        p = self.params
        g = {}
        g['Z_splitter'] = p.get('Z_splitter', 0)
        g['LR_splitter'] = p.get('LR_splitter', 0)
        g['Z_eff'] = p['Z_full'] + g['LR_splitter']*g['Z_splitter']      # effective blade number (slip, losses)
        g['Z_exit'] = p['Z_full'] + g['Z_splitter']                         # blades at the exit (blockage)
        g['r1'] = np.sqrt((p['r1s']**2 + p['r1h']**2)/2)                    # RMS inlet radius
        g['A1'] = np.pi*(p['r1s']**2 - p['r1h']**2)

        # Blade angle at the RMS radius: tan(beta) linear in r between hub and shroud
        tan_h, tan_s = np.tan(p['beta1bh']), np.tan(p['beta1bs'])
        tan_rms = tan_h + (tan_s - tan_h)*(g['r1'] - p['r1h'])/(p['r1s'] - p['r1h'])
        g['beta1b'] = np.arctan(tan_rms)

        # Inducer throat: inlet annulus minus the leading edge thickness of the full blades, projected on the
        # tangential direction at the RMS blade angle (Galvas blockage at the RMS radius, Meroni p. 153).
        # Reconstructed: Meroni does not print A_th1. Equal to Z o1 b1 / cos(beta1b) with o1 = 2 pi r1/Z cos(beta1b) - t
        # (his throat width o1, Table 4.1) when r1 is the arithmetic mean radius.
        g['A_th1'] = g['A1'] - p['Z_full']*p['t_b1']*(p['r1s'] - p['r1h'])/np.cos(g['beta1b'])

        # Exit meridional area with blade blockage
        g['A2'] = 2*np.pi*p['r2']*p['b2'] - g['Z_exit']*p['t_b2']*p['b2']/np.cos(p['beta2b'])

        g['L_b'] = losses.impeller_blade_length(p['r1s'], p['r1h'], p['r2'], p['b2'], p['L_z'],
                                                p['beta1bs'], p['beta1bh'], p['beta2b'])
        g['d_hb'] = losses.impeller_hydraulic_diameter(p['r1s'], p['r1h'], p['r2'], p['b2'], g['Z_eff'],
                                                       p['beta1bs'], p['beta2b'])
        g['sigma'] = losses.slip_factor_wiesner(p['beta2b'], g['Z_eff'], g['r1']/p['r2'])
        return g

    #%% Impeller

    def subsonic_density(self, residual, rho_high, row):
        """Largest density root of residual(rho) below rho_high (subsonic branch). The residual has a maximum (choking,
        Meroni Fig. 4.3): no root = choked row."""
        # Scan from rho_high downwards, stop at the first sign change (2026-12-24: was the whole grid first)
        grid = np.linspace(rho_high, 0.05*rho_high, 60)
        value_previous = np.nan
        for k, rho in enumerate(grid):
            try:
                value = residual(rho)
            except ValueError:
                value = np.nan
            if k > 0 and np.isfinite(value_previous) and np.isfinite(value) and value_previous*value <= 0:
                return brentq(residual, rho, grid[k - 1], xtol=1e-10*rho_high)
            value_previous = value
        raise CompressorChokedError(row, self.m_dot)

    def solve_impeller(self, m_dot, N_rot):
        """Impeller at m_dot [kg/s] and N_rot [rpm] from the total inlet state self.states['0']."""
        p = self.params
        g = self.geometry = self.derived_geometry()
        self.m_dot = m_dot
        s0 = self.states['0']
        h01, s01 = s0['H'], s0['S']
        omega = N_rot*2*np.pi/60
        u1 = omega*g['r1']
        u2 = omega*p['r2']
        V = self.velocities = {'u1': u1, 'u2': u2}

        # 1) Impeller inlet, no pre-swirl: h1 = h01 - C1m^2/2, isentropic
        def inlet_residual(rho1):
            vm1 = m_dot/(rho1*g['A1'])
            return self.property(CP.HmassSmass_INPUTS, h01 - vm1**2/2, s01, 'D') - rho1
        rho1 = self.subsonic_density(inlet_residual, s0['D'], 'inlet')
        vm1 = m_dot/(rho1*g['A1'])
        st1 = self.state(CP.HmassSmass_INPUTS, h01 - vm1**2/2, s01)
        V['vm1'] = vm1
        V['w1'] = np.sqrt(vm1**2 + u1**2)
        V['beta1'] = np.arctan(u1/vm1)
        V['w1s'] = np.sqrt(vm1**2 + (omega*p['r1s'])**2)

        # 2) Inducer throat, eq. 4.3-4.5: W_th = m/(rho A_th), rothalpy h = h01 - W^2/2 + U1^2/2, isentropic.
        # Throat area normal to the relative flow: meridional throat area x cos(beta1b) (the meridional area is kept for
        # the optimal incidence, eq. C.1)
        A_th_normal = g['A_th1']*np.cos(g['beta1b'])

        def throat_residual(rho):
            w_th = m_dot/(rho*A_th_normal)
            return self.property(CP.HmassSmass_INPUTS, h01 - w_th**2/2 + u1**2/2, s01, 'D') - rho
        rho_th = self.subsonic_density(throat_residual, self.property(CP.HmassSmass_INPUTS, h01 + u1**2/2, s01, 'D'),
                                       'inducer')
        V['w_th'] = m_dot/(rho_th*A_th_normal)
        st_th = self.state(CP.HmassSmass_INPUTS, h01 - V['w_th']**2/2 + u1**2/2, s01)
        self.states['th'] = st_th
        self.M_th = V['w_th']/st_th['A']          # nan when the throat is two-phase (quality st_th['Q'])

        # Incidence loss, eq. C.1-C.2
        beta1_opt = np.arctan(g['A1']/g['A_th1']*np.tan(g['beta1b']))
        Dh_inc = losses.impeller_incidence_loss(V['w1'], V['beta1'], beta1_opt)

        # 3) Impeller exit: unknown density rho2
        def exit_state(rho2, full=True):
            vm2 = m_dot/(rho2*g['A2'])
            vu2 = g['sigma']*u2 - vm2*np.tan(p['beta2b'])             # eq. 4.9
            Dh_euler = u2*vu2                                         # eq. 4.7, no inlet swirl
            wu2 = u2 - vu2
            w2 = np.sqrt(vm2**2 + wu2**2)
            v2 = np.sqrt(vm2**2 + vu2**2)
            alpha2 = np.arctan2(vu2, vm2)

            # Exit density and viscosity used by the friction losses: from the previous pass (frozen during the
            # root search, so that the residual is a function of rho2 only)
            st2_previous = self._st2_previous
            rho_mean = (st1['D'] + st2_previous['D'])/2
            mu_mean = (st1['V'] + st2_previous['V'])/2

            # Internal losses
            w_mean = max(np.sqrt((V['w1']**2 + w2**2)/2), np.sqrt((V['w_th']**2 + w2**2)/2))
            Re = rho_mean*w_mean*g['d_hb']/mu_mean
            C_f = losses.fanning_friction_coefficient(Re, p['k_s'], g['d_hb'])
            Dh_sf = losses.impeller_skin_friction_loss(C_f, g['L_b'], g['d_hb'], V['w1'], V['w_th'], w2)
            D_f = losses.impeller_diffusion_factor(V['w1s'], w2, Dh_euler, u2, g['Z_eff'], p['r1s'], p['r2'],
                                                   g['Z_splitter'] > 0)
            Dh_bl = losses.impeller_blade_loading_loss(D_f, u2)
            Dh_cl = losses.impeller_clearance_loss(p['eps_a'], p['eps_r'], p['b2'], vu2, vm1, g['Z_eff'],
                                                   p['r1s'], p['r1h'], p['r2'], st1['D'], rho2)
            # Mixing loss: INTERNAL, as Oh et al. 1997 and Kovar et al. 2021 (sec. 3.1.7); Meroni (thesis p. 154)
            # counts it as external. Internal gives the measured work of Eckardt O and A within 0.1 % with the Wiesner
            # slip factor, external 2.4 % above (Basile 2026-12-24, tmp/radial_compressor_work_2026-12-24)
            Dh_mix = losses.impeller_mixing_loss(alpha2, v2)
            Dh_internal = Dh_inc + Dh_sf + Dh_bl + Dh_cl + Dh_mix

            # External losses
            Dh_df = losses.impeller_disc_friction_loss(st1['D'], rho2, u2, p['r2'], st2_previous['V'], p['eps_b'],
                                                       p['b2'], m_dot)
            Dh_rc = losses.impeller_recirculation_loss(alpha2, D_f, u2)
            Dh_external = Dh_df + Dh_rc

            # Exit total pressure from the internal losses (eq. 4.8): h(p02, s01) = h01 + Dh_euler - Dh_internal
            p02 = self.property(CP.HmassSmass_INPUTS, h01 + Dh_euler - Dh_internal, s01, 'P')
            # External losses: work at constant pressure
            h02 = h01 + Dh_euler + Dh_external
            if not full:                     # root search: exit static density only
                s02 = self.property(CP.HmassP_INPUTS, h02, p02, 'S')
                return self.property(CP.HmassSmass_INPUTS, h02 - v2**2/2, s02, 'D')
            st02 = self.state(CP.HmassP_INPUTS, h02, p02)
            st2 = self.state(CP.HmassSmass_INPUTS, h02 - v2**2/2, st02['S'])
            result = dict(vm2=vm2, vu2=vu2, wu2=wu2, w2=w2, v2=v2, alpha2=alpha2, beta2=np.arctan2(wu2, vm2),
                          Dh_euler=Dh_euler, C_f=C_f, D_f=D_f,
                          losses=dict(inc=Dh_inc, sf=Dh_sf, bl=Dh_bl, cl=Dh_cl, mix=Dh_mix, df=Dh_df, rc=Dh_rc,
                                      internal=Dh_internal, external=Dh_external),
                          st02=st02, st2=st2)
            return result

        def exit_residual(rho2):
            return exit_state(rho2, full=False) - rho2

        # Passes: the friction losses use the exit density and viscosity of the previous pass (first: inlet)
        self._st2_previous = st1
        rho2_old = None
        for _ in range(10):
            rho2 = self.subsonic_density(exit_residual, 4*st1['D'], 'impeller exit')
            out = exit_state(rho2)
            self._st2_previous = out['st2']
            if rho2_old is not None and abs(rho2 - rho2_old) < 1e-9*rho2:
                break
            rho2_old = rho2
        out = exit_state(rho2)
        for key in ('vm2', 'vu2', 'wu2', 'w2', 'v2', 'alpha2', 'beta2'):
            V[key] = out[key]
        self.Dh_euler, self.C_f, self.D_f = out['Dh_euler'], out['C_f'], out['D_f']
        self.losses = out['losses']
        self.states.update({'1': st1, '02': out['st02'], '2': out['st2']})
        self.M1s_rel = V['w1s']/st1['A']
        self.M2 = V['v2']/out['st2']['A']

    #%% Vaneless diffuser

    def vaneless_start(self):
        """State just downstream of the impeller blades (station 2+): no blade blockage, same mass flow, swirl and
        total enthalpy, entropy of station 2. Returns vm, vu, rho, p."""
        p, V = self.params, self.velocities
        st2, h02 = self.states['2'], self.states['02']['H']
        area = 2*np.pi*p['r2']*p['b2']
        rho = st2['D']
        for _ in range(50):
            vm = self.m_dot/(rho*area)
            rho_new = self.property(CP.HmassSmass_INPUTS, h02 - (vm**2 + V['vu2']**2)/2, st2['S'], 'D')
            if abs(rho_new - rho) < 1e-12*rho:
                break
            rho = rho_new
        return [self.m_dot/(rho*area), V['vu2'], rho, self.AS.p()]

    def vaneless_integrate(self, r3, b3, p_stop=None):
        """
        Radial integration of the vaneless diffuser from r2 to r3 [m] (Meroni eq. 4.24-4.27, after Japikse and
        Baines): meridional and tangential momentum, mass and energy equations, wall friction
        C_f = k (1.8e5/Re)^0.2 (k = params 'k_vaneless', default 0.005, Meroni p. 91), width linear from b2 to b3.
        Re = rho2 U2 r2 / mu2 (impeller exit static state and blade speed), constant along the diffuser
        (Basile 2026-12-24). Meroni does not define Re in his compressor chapter; in his turbine model the same Japikse
        correlation uses Re4 and the only Re4 he defines is rho4 U4 r4 / mu4 (thesis Table 3.2, p. 72). With this
        definition his k = 0.005 gives eta_tt 0.886 / 0.884 for Eckardt O / A (measured 0.886 / 0.876); with the local
        rho C b / mu 0.870 / 0.870 (tmp/radial_compressor_gap_2026-12-24/re_def.txt). Original source (Japikse 1984)
        not read.
        p_stop [Pa]: the integration stops where the static pressure reaches p_stop (design mode).
        Returns the solve_ivp solution.
        """
        p = self.params
        r2, b2 = p['r2'], p['b2']
        k = p.get('k_vaneless', 0.005)
        db_dr = (b3 - b2)/(r3 - r2)

        # Friction coefficient, constant: Reynolds number of the impeller exit (see docstring)
        st2 = self.states['2']
        Re = st2['D']*self.velocities['u2']*r2/st2['V']
        C_f = k*(1.8e5/Re)**0.2
        self.C_f_vaneless = C_f

        def derivatives(r, y):
            vm, vu, rho, pressure = y
            b = b2 + db_dr*(r - r2)
            self.AS.update(CP.DmassP_INPUTS, rho, pressure)
            dh_drho = self.AS.first_partial_deriv(CP.iHmass, CP.iDmass, CP.iP)
            dh_dp = self.AS.first_partial_deriv(CP.iHmass, CP.iP, CP.iDmass)
            v = np.sqrt(vm**2 + vu**2)
            # Tangential momentum (eq. 4.25): vm dvu/dr + vm vu/r + C_f v^2 sin(alpha)/b = 0
            dvu = -(vm*vu/r + C_f*v*vu/b)/vm
            # Meridional momentum (eq. 4.24): vm dvm/dr + (1/rho) dp/dr = vu^2/r - C_f v^2 cos(alpha)/b = F
            F = vu**2/r - C_f*v*vm/b
            # Mass (eq. 4.26): (1/rho) drho/dr + (1/vm) dvm/dr = -(1/b) db/dr - 1/r = G
            G = -db_dr/b - 1/r
            # Energy (eq. 4.27) differentiated: dh = -vm dvm - vu dvu, with dh = dh/drho|p drho + dh/dp|rho dp
            # and dp = rho (F - vm dvm), drho = rho (G - dvm/vm): one linear equation in dvm
            coefficient = -dh_drho*rho/vm - dh_dp*rho*vm + vm
            right_side = -vu*dvu - dh_drho*rho*G - dh_dp*rho*F
            dvm = right_side/coefficient
            drho = rho*(G - dvm/vm)
            dp = rho*(F - vm*dvm)
            return [dvm, dvu, drho, dp]

        events = None
        if p_stop is not None:
            def reach_pressure(r, y):
                return y[3] - p_stop
            reach_pressure.terminal = True
            reach_pressure.direction = 1
            events = reach_pressure

        sol = solve_ivp(derivatives, (r2, r3), self.vaneless_start(), method='LSODA', events=events,
                        rtol=1e-8, atol=[1e-8, 1e-8, 1e-10, 1e-4])
        if not sol.success:
            raise ValueError(f"vaneless diffuser: {sol.message}")
        return sol

    def vaneless_exit(self, y):
        """Stores the exit state 3 of the vaneless integration (y = vm, vu, rho, p)."""
        vm3, vu3, rho3, p3 = y
        V, h02 = self.velocities, self.states['02']['H']
        st3 = self.state(CP.DmassP_INPUTS, rho3, p3)
        V.update(vm3=vm3, vu3=vu3, v3=np.sqrt(vm3**2 + vu3**2), alpha3=np.arctan2(vu3, vm3))
        self.states['3'] = st3
        self.states['03'] = self.state(CP.HmassSmass_INPUTS, h02, st3['S'])
        self.energy_error_vaneless = (st3['H'] + V['v3']**2/2 - h02)/(h02 - self.states['0']['H'])

    def vaneless_offdesign(self):
        """Off-design: vaneless diffuser of the given geometry (params r3, b3)."""
        sol = self.vaneless_integrate(self.params['r3'], self.params['b3'])
        self.vaneless_exit(sol.y[:, -1])

    def vaneless_design_radius(self, p3, b3_b2=1.0, r3_r2_max=3.0):
        """
        Design: exit radius r3 [m] where the static pressure reaches p3 [Pa] (same integration as the off-design,
        so that the off-design model gives the design point back). Width b3 = b3_b2 b2, linear in r between r2 and r3.
        Raises ValueError when p3 is not reached before r3_r2_max r2.
        Replaces Meroni's lumped design relations (eq. 4.12-4.17, CP fixed to 0.44), whose radius ratio is not
        printed (Basile 2026-12-24: design and off-design consistent).
        """
        p = self.params
        r2, b2 = p['r2'], p['b2']
        b3 = b3_b2*b2
        r3_max = r3_r2_max*r2

        if b3_b2 == 1:
            # Constant width: one integration, stopped where p3 is reached
            sol = self.vaneless_integrate(r3_max, b3, p_stop=p3)
            if sol.status != 1:
                raise ValueError(f"vaneless diffuser: p3 = {p3/1e5:.4f} bar not reached before r3/r2 = {r3_r2_max} "
                                 f"(reached {sol.y[3, -1]/1e5:.4f} bar)")
            r3 = sol.t_events[0][0]
        else:
            # Width profile depends on r3: root of p(r3) - p3, one integration per trial
            def pressure_error(r3_trial):
                return self.vaneless_integrate(r3_trial, b3)['y'][3, -1] - p3
            error_max = pressure_error(r3_max)
            if error_max < 0:
                raise ValueError(f"vaneless diffuser: p3 = {p3/1e5:.4f} bar not reached before r3/r2 = {r3_r2_max} "
                                 f"(reached {(error_max + p3)/1e5:.4f} bar)")
            r3_min = 1.05*r2
            if pressure_error(r3_min) > 0:
                raise ValueError(f"vaneless diffuser: p3 = {p3/1e5:.4f} bar already exceeded at r3/r2 = 1.05")
            r3 = brentq(pressure_error, r3_min, r3_max, xtol=1e-8*r2)

        p['r3'], p['b3'] = r3, b3
        sol = self.vaneless_integrate(r3, b3)
        self.vaneless_exit(sol.y[:, -1])
        return r3

    #%% Vaned diffuser

    def has_vaned_diffuser(self):
        return 'Z_vd' in self.params

    def vaned_diffuser(self, alpha5, p5_target=None):
        """
        Vaned diffuser between the vaneless exit 3 (vane leading edge) and the vane exit 5, Meroni eq. 4.18-4.23 and
        losses C.17-C.20 (Conrad et al. 1980). Throat 4: C4 = m/(rho4 Z o4 b4), isentropic from 03 (eq. 4.18-4.20).
        Exit 5: C5 = m/(rho5 cos(alpha5) 2 pi r5 b5) (eq. 4.21), adiabatic (h05 = h03), losses as an enthalpy defect on
        the total state, h(p05, s3) = h03 - Dh_vd (eq. 4.23, read as the total-pressure relation of eq. 4.8).
        alpha5 [rad]: exit flow angle (off-design: vane angle alpha5b, no deviation, Meroni p. 90).
        Returns the exit static pressure [Pa]. Raises CompressorChokedError at the throat or at the exit.
        """
        p, V = self.params, self.velocities
        st3, st03 = self.states['3'], self.states['03']
        h03, s3 = st03['H'], st3['S']
        b4 = p.get('b4', p['b3'])
        b5 = p.get('b5', b4)
        A_th4 = p['Z_vd']*p['o4']*b4
        A5 = 2*np.pi*p['r5']*b5

        # Incidence loss at the vane leading edge (eq. C.17), absolute flow angle alpha3
        Dh_inc = losses.vaned_diffuser_incidence_loss(V['alpha3'], p['alpha3b'], V['v3'])

        # Throat (eq. 4.18-4.20)
        def throat_residual(rho4):
            C4 = self.m_dot/(rho4*A_th4)
            return self.property(CP.HmassSmass_INPUTS, h03 - C4**2/2, s3, 'D') - rho4
        rho4 = self.subsonic_density(throat_residual, st03['D'], 'vaned diffuser throat')
        C4 = self.m_dot/(rho4*A_th4)
        st4 = self.state(CP.HmassSmass_INPUTS, h03 - C4**2/2, s3)

        # Exit (eq. 4.21-4.23) with the friction loss (eq. C.18-C.20)
        d_h = p['o4']*b4/(p['o4'] + b4) + p['o5']*b5/(p['o5'] + b5)

        def exit_state(rho5, full=True):
            C5 = self.m_dot/(rho5*np.cos(alpha5)*A5)
            vm_vd = (C5 + max(V['v3'], C4))/2                                  # eq. C.19
            Re = st4['D']*vm_vd*d_h/st4['V']
            C_f = losses.fanning_friction_coefficient(Re, p['k_s'], d_h)
            Dh_sf = losses.vaned_diffuser_friction_loss(C_f, vm_vd, p['r3'], p['r5'], p['alpha3b'], p['alpha5b'],
                                                        p['o4'], b4, p['o5'], b5)
            p05 = self.property(CP.HmassSmass_INPUTS, h03 - Dh_inc - Dh_sf, s3, 'P')
            if not full:                     # root search: exit static density only
                s05 = self.property(CP.HmassP_INPUTS, h03, p05, 'S')
                return self.property(CP.HmassSmass_INPUTS, h03 - C5**2/2, s05, 'D')
            st05 = self.state(CP.HmassP_INPUTS, h03, p05)
            st5 = self.state(CP.HmassSmass_INPUTS, h03 - C5**2/2, st05['S'])
            return dict(C5=C5, Dh_sf=Dh_sf, C_f=C_f, st05=st05, st5=st5)

        def exit_residual(rho5):
            return exit_state(rho5, full=False) - rho5

        # Upper bound: exit static density below the stagnation density rho03 (losses lower it further)
        rho5 = self.subsonic_density(exit_residual, st03['D'], 'vaned diffuser exit')
        out = exit_state(rho5)
        V.update(v4=C4, v5=out['C5'], alpha5=alpha5, vm5=out['C5']*np.cos(alpha5), vu5=out['C5']*np.sin(alpha5))
        self.losses_vd = dict(inc=Dh_inc, sf=out['Dh_sf'], tot=Dh_inc + out['Dh_sf'])
        self.C_f_vd = out['C_f']
        self.states.update({'4': st4, '5': out['st5'], '05': out['st05']})
        return out['st5']['P']

    def vaned_offdesign(self):
        """Off-design: exit flow angle = vane exit angle (Meroni p. 90)."""
        self.vaned_diffuser(self.params['alpha5b'])

    def vaned_design_angle(self, p5, alpha5_min=0.0, alpha5_max=np.radians(85)):
        """
        Design (Meroni p. 90): exit flow angle alpha5 [rad] giving the exit static pressure p5 [Pa]; stored as the vane
        exit angle alpha5b (no deviation, so that the off-design model gives the design point back). The exit opening
        o5 = 2 pi r5/Z cos(alpha5b) - t_b5 follows the angle (fixed point, it enters the friction loss only).
        Raises ValueError when no angle in [alpha5_min, alpha5_max] gives p5.
        """
        p = self.params

        def pressure_error(alpha5):
            p['alpha5b'] = alpha5
            p['o5'] = 2*np.pi*p['r5']/p['Z_vd']*np.cos(alpha5) - p.get('t_b5', 0.0)
            return self.vaned_diffuser(alpha5) - p5

        # Larger exit angle = smaller flow area = less pressure recovery. Scan from the small angles; a choked exit
        # counts as a pressure below p5.
        def error_or_choked(alpha5):
            try:
                return pressure_error(alpha5)
            except CompressorChokedError:
                return -np.inf

        # Usual case (2026-12-24, faster): p5 reached between alpha5_min and the vane inlet angle alpha3b (beyond alpha3b
        # the vanes no longer diffuse; the exit area is larger than the throat area, no choking there)
        alpha3b = p['alpha3b']
        if alpha5_min < alpha3b < alpha5_max:
            error_min = error_or_choked(alpha5_min)
            if error_min < 0:
                raise ValueError(f"vaned diffuser: p5 = {p5/1e5:.4f} bar not reached even at alpha5 = "
                                 f"{np.degrees(alpha5_min):.0f} deg")
            if error_or_choked(alpha3b) < 0:
                alpha5 = brentq(pressure_error, alpha5_min, alpha3b, xtol=1e-12)
                pressure_error(alpha5)
                return alpha5

        # Otherwise: scan from the small angles, stop at the first sign change
        angles = np.linspace(alpha5_min, alpha5_max, 18)
        bracket = None
        error_previous = error_or_choked(angles[0])
        for k in range(1, len(angles)):
            error_k = error_or_choked(angles[k])
            if error_previous >= 0 > error_k:
                bracket = [angles[k - 1], angles[k], error_k]
                break
            error_previous = error_k
        if bracket is None:
            raise ValueError(f"vaned diffuser: no exit angle in [{np.degrees(alpha5_min):.0f}, "
                             f"{np.degrees(alpha5_max):.0f}] deg gives p5 = {p5/1e5:.4f} bar")
        lo, hi, error_hi = bracket

        # Choked at hi: bisection until hi is an unchoked angle with a pressure below p5
        while error_hi == -np.inf:
            middle = (lo + hi)/2
            error_middle = error_or_choked(middle)
            if error_middle >= 0:
                lo = middle
            else:
                hi, error_hi = middle, error_middle
            if hi - lo < 1e-10:
                break

        if error_hi == -np.inf:
            alpha5 = lo                          # p5 reached at the choking limit
        else:
            alpha5 = brentq(pressure_error, lo, hi, xtol=1e-12)
        pressure_error(alpha5)
        return alpha5

    #%% Performance

    def performance(self, exit_static, exit_total):
        s0 = self.states['0']
        self.work = exit_total['H'] - s0['H']
        h_is_ts = self.state(CP.PSmass_INPUTS, exit_static['P'], s0['S'])['H']
        h_is_tt = self.state(CP.PSmass_INPUTS, exit_total['P'], s0['S'])['H']
        self.eta_is = (h_is_ts - s0['H'])/self.work
        self.eta_is_tt = (h_is_tt - s0['H'])/self.work
        self.W_dot = self.m_dot*self.work

    def set_inlet(self, P_su, T_su, fluid):
        self.set_fluid(fluid, P_su, T_su)
        self.states = {'0': self.state(CP.PT_INPUTS, P_su, T_su)}

    #%% Component use (off-design)

    def solve(self):
        self.solved = False
        self.check_calculable()
        self.check_parametrized()
        if not (self.calculable and self.parametrized):
            return
        self.set_inlet(self.su.p, self.su.T, self.su.fluid)
        self.solve_impeller(self.inputs['m_dot'], self.inputs['N_rot'])
        self.vaneless_offdesign()
        if self.has_vaned_diffuser():
            self.vaned_offdesign()
        exit_station = self.exit_station()
        self.performance(self.states[exit_station], self.states['0' + exit_station])
        self.update_connectors()
        self.solved = True

    def exit_station(self):
        """'5' with a vaned diffuser, else '3'."""
        return '5' if self.has_vaned_diffuser() else '3'

    def update_connectors(self):
        self.su.set_m_dot(self.m_dot)
        self.ex.reset()
        self.ex.set_fluid(self.su.fluid)
        self.ex.set_p(self.states[self.exit_station()]['P'])
        self.ex.set_h(self.states['0' + self.exit_station()]['H'])
        self.ex.set_m_dot(self.m_dot)
        self.W.set_W_dot(self.W_dot)
        self.W.set_N_rot(self.inputs['N_rot'])

    def print_results(self):
        print("=== Radial compressor ===")
        print(f"  m_dot = {self.m_dot:.4g} kg/s, N = {self.inputs['N_rot']:.0f} rpm")
        exit_station = self.exit_station()
        print(f"  P_ex (static, diffuser exit) = {self.states[exit_station]['P']/1e5:.4f} bar, "
              f"total {self.states['0' + exit_station]['P']/1e5:.4f} bar")
        print(f"  W_dot = {self.W_dot/1e3:.2f} kW, eta_ts = {self.eta_is:.4f}, eta_tt = {self.eta_is_tt:.4f}")
