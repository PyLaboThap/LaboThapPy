# -*- coding: utf-8 -*-
"""
Radial inflow turbine: mean-line design WITH geometry generation (2026-12-22, Basile: "on garde
celui de Aqel relativement simple [...] et a cote, on fait une version avec une generation de
geometrie, qui calcule aussi la volute et quantifie ses pertes").

RadialTurbineGeometryDesign is a subclass of RadialTurbineMeanLineDesign
(mean_line_radial_turbine_loss_model_design.py: the Aqel 2023 model, isentropic volute,
no geometry). It adds:
  - rotor meridional channel (Bezier patch of Casey & Robinson GT2008-50561), after the design;
  - rotor camberline (blade angle and wrap angle on that channel), after the design;
  - volute (2026-12-22, Basile: "faisons avec Ks fixe"), computed at each design pass, i.e.
    inside the PSO: free vortex volute with circular sections and a fixed total pressure loss
    coefficient Ks (see volute_total_pressure_loss). To be replaced by the quasi-1D
    boundary-layer model of Hoque et al. (J. Eng. Gas Turbines Power 146(1) 011019, 2024;
    S.J. Hoque PhD thesis, IISc 2024) once available (not open access on 2026-12-22).
Planned next: profiled stator vanes (T29: theta_n = 0 in the mean-line model).
"""

# Mean-line model of Aqel 2023 (parent class)
from labothappy.sizing.turbomachinery.turbine.radial import (
    radial_ML_design as aqel_model)
RadialTurbineMeanLineDesign = aqel_model.RadialTurbineMeanLineDesign
# Bezier meridional channel of the rotor (Casey & Robinson GT2008-50561 patch)
from labothappy.correlations.turbomachinery import bezier_blade_construction_Aungier as bezier_CR

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import warnings


class RadialTurbineGeometryDesign(RadialTurbineMeanLineDesign):
    """Mean-line design (Aqel model) + rotor channel, rotor camberline and volute (module
    docstring)."""

    # ---------------- Volute (2026-12-22) ------------------------------------------------------

    def volute_total_pressure_loss(self):
        """
        Total pressure loss of the volute [Pa], between the turbine inlet (total state 1) and the
        stator inlet (total state 2). Called by designStator at each pass (inside the PSO).

        2026-12-22 (Basile: "faisons avec Ks fixe"; Hoque 2023 model not open access):
        - Geometry: free vortex volute, r*v_theta = K = r2*vu2 (stator inlet, station 2), constant
          density rho_i in the volute (justified for sCO2 by the CFD of Zhu et al. 2021, IOP Conf.
          Ser. Mater. Sci. Eng. 1081:012009, eq. 7-8), circular sections whose inner radius is the
          stator inlet radius r2 (Schulz et al., GPPS-TC-2026-0022, eq. 1 and 3, ri = r1).
          Mass through the section at azimuth theta (tongue at 0, inlet at 2 pi), eq. 1:
            mdot theta/(2 pi) = rho_i K Int dA/r = rho_i K 2 pi (r_c - sqrt(r_c^2 - R^2)),
            r_c = r2 + R  =>  R(theta) = q + sqrt(2 r2 q),  q = mdot theta/(4 pi^2 rho_i K)
          (exact integration for a circle) = Schulz eq. 3, R = theta Q/(4 pi^2 r1 V_theta1)
          + sqrt(theta Q/(2 pi^2 V_theta1)), with Q = mdot/rho_i, K = r1 V_theta1.
        - Loss: Ks = (pt_in - pt_out)/(pt_in - p_in) (Bian et al. 2021, Machines 9:218, eq. 8),
          inlet = section at theta = 2 pi, mean velocity V_i = mdot/(rho_i pi R_i^2), static
          state (h01 - V_i^2/2, s01). Ks = params['volute_Ks'], default 0.1741 = CFD value of
          the original (not optimised) sCO2 volute of Bian et al. 2021, Table 6 (optimised:
          0.1162). Ks = 0 gives the isentropic volute of the Aqel model.
        - Coupling: the stator inlet (r2, alpha2, v2) is known only at the end of designStator,
          so the loss of a pass uses the stator inlet of the PREVIOUS stator pass of the same
          design point (fixed point loop of _design_system_one_pass); 0 at the first pass
          (reset by design_system). At convergence the change is checked by volute_check().
        Results: self.volute (dict).
        """
        Ks = self.params.get('volute_Ks', 0.1741)
        st = getattr(self, '_volute_stator_inlet', None)
        if Ks == 0 or st is None:
            return 0.0
        self.volute = self._volute_from_stator_inlet(st, Ks)
        return self.volute['DP0']

    def _volute_from_stator_inlet(self, st, Ks):
        """Free vortex volute + Ks loss for the stator inlet st = dict(r2, b2, alpha2, v2)
        (see volute_total_pressure_loss)."""
        mdot = self.inputs['mdot']
        h01, s01 = self.total_states['H'][0], self.total_states['S'][0]
        p01 = self.total_states['P'][0]
        K = st['r2']*st['v2']*np.sin(st['alpha2'])     # r*v_theta [m2/s], alpha from radial
        if not (np.isfinite(K) and K > 0):
            raise ValueError("volute: no swirl at the stator inlet (r2*vu2 <= 0)")
        rho = self.total_states['D'][0]
        for _ in range(50):                             # constant density rho_i in the volute
            q = mdot*2*np.pi/(4*np.pi**2*rho*K)         # at theta = 2 pi (inlet section)
            R_i = q + np.sqrt(2*st['r2']*q)
            V_i = mdot/(rho*np.pi*R_i**2)
            self.AS.update(CP.HmassSmass_INPUTS, h01 - V_i**2/2, s01)
            rho_new = self.AS.rhomass()
            if abs(rho_new - rho) <= 1e-12*rho_new:
                rho = rho_new
                break
            rho = rho_new
        else:
            raise ValueError("volute: inlet density not converged")
        p_i = self.AS.p()
        return {'Ks': Ks, 'K': K, 'rho': rho, 'r2': st['r2'], 'R_inlet': R_i,
                'r_c_inlet': st['r2'] + R_i, 'A_inlet': np.pi*R_i**2, 'V_inlet': V_i,
                'p_inlet': p_i, 'DP0': Ks*(p01 - p_i)}

    def volute_section_radius(self, theta):
        """Radius R(theta) [m] of the circular volute section at azimuth theta [rad] (tongue 0,
        inlet 2 pi), free vortex at the density of the final design (see
        volute_total_pressure_loss)."""
        v = self.volute
        q = self.inputs['mdot']*np.asarray(theta)/(4*np.pi**2*v['rho']*v['K'])
        return q + np.sqrt(2*v['r2']*q)

    def volute_check(self):
        """Relative change of the volute loss recomputed with the final stator inlet [-]
        (lagged coupling, see volute_total_pressure_loss). Stored in self.volute['lag_rel']."""
        Ks = self.params.get('volute_Ks', 0.1741)
        if Ks == 0:
            return 0.0
        used = self.losses['DP0_S_volute']
        new = self._volute_from_stator_inlet(self._volute_stator_inlet, Ks)['DP0']
        self.volute['lag_rel'] = abs(new - used)/new
        return self.volute['lag_rel']

    def design_system(self, x):
        """Mean-line design of the point x, volute coupling reset first (no memory of the
        previous point: same result whatever the order of the PSO particles)."""
        self._volute_stator_inlet = None
        self.volute = {}
        return super().design_system(x)

    def designStator(self):
        """Volute loss first (self.losses['DP0_S_volute'] [Pa], read by the mean-line
        designStator), then the stator of the mean-line model; its inlet is kept for the
        volute of the next pass."""
        self.losses['DP0_S_volute'] = self.volute_total_pressure_loss()
        super().designStator()
        self._volute_stator_inlet = {'r2': self.params['r2'], 'b2': self.params['b2'],
                                     'alpha2': self.Vel_Tri_S['alpha2'],
                                     'v2': self.Vel_Tri_S['v2']}

    def export_params_dict(self):
        """Export of the mean-line model + the volute (2026-12-24): inlet area A_volute [m2] and loss coefficient
        volute_Ks [-], read by the off-design model RadialTurbineMeanLine (0, 0 when Ks = 0: no volute loss)."""
        params = super().export_params_dict()
        volute = getattr(self, 'volute', None) or {}
        params['A_volute'] = volute.get('A_inlet', 0)
        params['volute_Ks'] = volute.get('Ks', 0)
        return params

    # ---------------- Design: geometry of the final design --------------------------------------

    def design_point(self, psi, phi, xhi, r5_r4_ratio, r5h_r5t_ratio):
        """One design without optimisation (see the mean-line model), then rotor channel and camberline."""
        eta = super().design_point(psi, phi, xhi, r5_r4_ratio, r5h_r5t_ratio)
        self.volute_check()
        self.rotor_meridional_channel()
        self.rotor_camberline()
        return eta

    # def design(self, n_particles=10, max_iter=50, verbose=True):
    #     """Mean-line PSO design (serial), then rotor channel and camberline of the final
    #     design."""
    #     best_pos = super().design(n_particles=n_particles, max_iter=max_iter, verbose=verbose)
    #     self.volute_check()
    #     self.rotor_meridional_channel()
    #     self.rotor_camberline()
    #     return best_pos

    def design(self, n_jobs=-1, backend="loky", chunksize="auto", n_particles=20,
                        max_iter=50, verbose=True):
        """Mean-line PSO design (parallel), then rotor channel and camberline of the final
        design."""
        best_pos = super().design(n_jobs=n_jobs, backend=backend, chunksize=chunksize,
                                           n_particles=n_particles, max_iter=max_iter,
                                           verbose=verbose)
        self.volute_check()
        self.rotor_meridional_channel()
        self.rotor_camberline()
        return best_pos

    # ---------------- Rotor meridional channel (2026-12-17 z) --------------------------------------------

    def rotor_meridional_channel(self, sf=None, n_points=200):
        """
        2026-12-17 z (Basile: link the mean line to Bezier curves): meridional channel of the rotor, stations
        4 -> 5, built AFTER the design from the mean-line geometry (not used in the PSO, no effect on eta).
        One Casey & Robinson patch (correlations/turbomachinery/bezier_blade_construction_Aungier.py: hub
        Bezier of degree 4, shroud of degree 3 raised to 4), z axial from the hub at the rotor inlet:
          hub    (0, r4)  -> (Lz, r5h),  shroud (b4, r4) -> (Lz, r5t)
        tangents radial inward at 4 (-pi/2 from +z) and axial at 5 (0). Shape factor sf (arm length / patch
        chord): argument, else params['channel_sf'], default 0.3. sf is a free choice (no source); on the CO2
        example, sf = 0.3 gives a mean-line length = L_H of the passage loss (Deng et al. 2018 eq. 6, ratio
        0.99), sf = 0.5 1.08; sf = 0.7 gave invalid channels (hub at z < 0, shroud below r5t).
        Shroud inlet arm (2026-12-23): limited to the radial drop available, sf <= (r4 - r5t)/L, L = distance
        between the shroud corners. Above it the arm ends below r5t and the shroud dips under r5t, then rises
        (r5t/r4 close to 1). Value used in self.channel['sf_shroud_in'] (= sf when the limit is not active).
        Checks (self.channel_ok, reasons in self.channel_issues, warning if not ok):
          - hub and shroud: z non-decreasing (no point behind the inlet) and r non-increasing along the curve;
          - hub and shroud do not cross (shroud - hub on the same side of the mean line all along).
        Reported, not checked (no limit source): minimum radii of curvature, area A(t) = pi (r_h + r_s) w(t)
        on the straight quasi-orthogonals.
        Results in self.channel (dict): 'hub', 'shroud', 'mean' (n, 2) arrays (z, r) [m]; 'ctrl_hub',
        'ctrl_shroud'; 'L_hub', 'L_shroud', 'L_mean' [m]; 'R_min_hub', 'R_min_shroud' [m]; 'area' (n,) [m2];
        'sf'; 'sf_shroud_in'; 'ok'; 'issues'.
        """
        if sf is None:
            sf = self.params.get('channel_sf', 0.3)
        r4, b4, r5h, r5t, Lz = (self.params[k] for k in ('r4', 'b4', 'r5h', 'r5t', 'Lz'))

        # 2026-12-23: shroud inlet arm not longer than the radial drop r4 - r5t (exact monotony limit)
        sf_shroud_in = min(sf, max(r4 - r5t, 0.0)/np.hypot(Lz - b4, r4 - r5t))

        patch = bezier_CR.make_patch("rotor",
            LE_hub=bezier_CR.make_corner(0.0, r4), LE_shroud=bezier_CR.make_corner(b4, r4),
            TE_hub=bezier_CR.make_corner(Lz, r5h), TE_shroud=bezier_CR.make_corner(Lz, r5t),
            tan_LE_hub=-np.pi/2, tan_LE_shroud=-np.pi/2, tan_TE_hub=0.0, tan_TE_shroud=0.0,
            sf_hub=(sf, 0.5, sf), sf_shroud=(sf_shroud_in, sf))
        hub, shroud = bezier_CR.discretise_patch(patch, n_points)
        mean = 0.5*(hub + shroud)

        def length(c):
            return float(np.sum(np.hypot(*np.diff(c, axis=0).T)))

        def min_radius(c):
            d1 = np.gradient(c, axis=0)
            d2 = np.gradient(d1, axis=0)
            k = np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])/np.hypot(*d1.T)**3
            return float(1/np.max(k[2:-2]))

        width = np.hypot(*(shroud - hub).T)
        area = np.pi*(hub[:, 1] + shroud[:, 1])*width

        tol = 1e-9*max(r4, Lz)
        issues = []
        for name, c in (("hub", hub), ("shroud", shroud)):
            if np.any(np.diff(c[:, 0]) < -tol):
                issues.append(f"{name}: z decreases (curve goes back towards the inlet)")
            if np.any(np.diff(c[:, 1]) > tol):
                issues.append(f"{name}: r increases (curve not monotone)")
        # hub and shroud do not cross: (shroud - hub) stays on the same side of the mean line as at the
        # inlet ((b4, 0), mean direction (0, -1)) and outlet ((0, b5), direction (1, 0)): cross product > 0
        tm = np.gradient(mean, axis=0)
        side = tm[:, 0]*(shroud - hub)[:, 1] - tm[:, 1]*(shroud - hub)[:, 0]
        if np.any(side <= 0):
            issues.append("hub and shroud cross (zero or negative passage width)")

        self.channel = {'hub': hub, 'shroud': shroud, 'mean': mean,
                        'ctrl_hub': patch['ctrl_hub'], 'ctrl_shroud': patch['ctrl_shroud'],
                        'L_hub': length(hub), 'L_shroud': length(shroud), 'L_mean': length(mean),
                        'R_min_hub': min_radius(hub), 'R_min_shroud': min_radius(shroud),
                        'area': area, 'sf': sf, 'sf_shroud_in': sf_shroud_in, 'ok': not issues, 'issues': issues}
        self.channel_ok = not issues
        self.channel_issues = issues
        if issues:
            # note: this module ignores the warnings (warnings.filterwarnings("ignore") at the top):
            # self.channel_ok / self.channel_issues are the result to read
            warnings.warn("rotor_meridional_channel (sf = %g): " % sf + "; ".join(issues))
        return self.channel

    def plot_rotor_meridional_channel(self, ax=None, show_ctrl=True):
        """2026-12-17 z: plot of self.channel (rotor_meridional_channel) in the (z, r) plane [mm]."""
        if not hasattr(self, 'channel'):
            self.rotor_meridional_channel()
        ch = self.channel
        if ax is None:
            fig, ax = plt.subplots(figsize=(6, 6))
        ax.plot(ch['hub'][:, 0]*1e3, ch['hub'][:, 1]*1e3, "k-", lw=2, label="hub")
        ax.plot(ch['shroud'][:, 0]*1e3, ch['shroud'][:, 1]*1e3, "b-", lw=2, label="shroud")
        ax.plot(ch['mean'][:, 0]*1e3, ch['mean'][:, 1]*1e3, "g--", lw=1, label="mean line")
        if show_ctrl:
            for c, col in ((ch['ctrl_hub'], "k"), (ch['ctrl_shroud'], "b")):
                ax.plot(c[:, 0]*1e3, c[:, 1]*1e3, "o:", color=col, ms=4, lw=0.6, alpha=0.5)
        ax.axhline(0, color="0.7", lw=0.6, ls=":")
        ax.set_xlabel("z [mm]")
        ax.set_ylabel("r [mm]")
        ax.set_title(f"Rotor meridional channel (sf = {ch['sf']:g}, L_mean = {ch['L_mean']*1e3:.1f} mm)")
        ax.set_aspect("equal")
        ax.grid(ls=":", alpha=0.5)
        ax.legend(fontsize=8)
        return ax

    # ---------------- Rotor camberline (2026-12-17 aa) ----------------------------------------------------

    def rotor_camberline(self, c1=None, c2=None, n_points=200):
        """
        2026-12-17 aa (Basile: rotor camberlines with Bezier curves): blade angle and wrap angle of the rotor on
        the meridional channel of rotor_meridional_channel (built first if missing). After the design only (no
        effect on eta). Method of Caldino Herrera et al. (GT2019): Bezier law of the relative angle beta(m),
        wrap angle theta from it, radial fibered blades. Sign convention of the code: beta from the meridional
        direction, beta = arctan(wu/vm) (beta5 < 0).
          1. Shroud blade angle, cubic Bezier in s = m/L_shroud (Bernstein form):
               beta_s(s) = sum_k B_k^3(s) beta_k, beta_0 = 0 (radial blade at 4), beta_3 = beta_5t,
               beta_1 = c1 beta_5t, beta_2 = c2 beta_5t.
             beta_5t = arctan(r5t tan(beta5)/r5): exit flow angle at the shroud (no swirl, uniform vm, as the
             blockage of designRotor), blade = flow angle (no deviation model).
             c1, c2: shape factors, arguments or params 'camber_c1' / 'camber_c2', defaults 0 and 1 (zero slope at
             both ends: radial first segment, constant angle at the exit). FREE choice: no source gives them.
          2. Wrap angle along the shroud: dtheta/dm = tan(beta)/r (tan(beta) = r dtheta/dm; Noughabi & Sammak
             2018 eq. 28 with beta from the tangential direction, cot).
          3. Radial fibered blades: theta depends on z only; the hub takes theta(z) of the shroud (theta = 0 for
             z < b4, ahead of the shroud leading edge) and its blade angle follows, tan(beta_h) = r_h dtheta/dm_h.
             At the axial exit this gives tan(beta_5h)/tan(beta_5t) = r5h/r5t, the no-swirl flow condition.
          4. Exit throat at the mean radius o5 = s5 Cm5/W5 = s5 cos(beta5), s5 = 2 pi r5/Z (Noughabi & Sammak 2018
             eq. 13), and t5/o5 (blade thickness t5t of designRotor in the throat).
        Results in self.camber (dict): 's' (n,), 'beta_shroud', 'beta_hub' (n,) [rad], 'theta_shroud',
        'theta_hub' (n,) [rad], 'z_shroud', 'z_hub' (n,) [m], 'wrap_shroud', 'wrap_hub' [rad] (|theta| at 5),
        'L_blade_shroud', 'L_blade_hub' [m] (3D camberline lengths), 'beta_5t', 'beta_5h' [rad] (blade, exit),
        'beta_hub_max' [rad] (largest |beta| on the hub), 'o5' [m], 't5_o5' [-], 'c1', 'c2'.
        """
        if c1 is None:
            c1 = self.params.get('camber_c1', 0.0)
        if c2 is None:
            c2 = self.params.get('camber_c2', 1.0)
        if not hasattr(self, 'channel'):
            self.rotor_meridional_channel(n_points=n_points)
        ch = self.channel
        hub, shroud = ch['hub'], ch['shroud']

        def arc(c):
            return np.concatenate(([0.0], np.cumsum(np.hypot(*np.diff(c, axis=0).T))))

        def cumtrapz(y, x):
            return np.concatenate(([0.0], np.cumsum(0.5*(y[1:] + y[:-1])*np.diff(x))))

        # 1. shroud blade angle
        r5 = self.params['r5']
        beta5 = self.Vel_Tri_R['beta5']
        beta_5t = np.arctan(self.params['r5t']*np.tan(beta5)/r5)
        m_s = arc(shroud)
        s = m_s/m_s[-1]
        bk = (0.0, c1*beta_5t, c2*beta_5t, beta_5t)
        beta_s = ((1 - s)**3*bk[0] + 3*s*(1 - s)**2*bk[1] + 3*s**2*(1 - s)*bk[2] + s**3*bk[3])

        # 2. wrap angle along the shroud
        theta_s = cumtrapz(np.tan(beta_s)/shroud[:, 1], m_s)

        # 3. radial fibered blades: hub theta(z) = shroud theta(z)
        theta_h = np.interp(hub[:, 0], shroud[:, 0], theta_s, left=0.0)
        m_h = arc(hub)
        beta_h = np.arctan(hub[:, 1]*np.gradient(theta_h, m_h))

        # 3D camberline lengths: ds^2 = dm^2 + (r dtheta)^2
        def length3d(c, th):
            return float(np.sum(np.hypot(np.hypot(*np.diff(c, axis=0).T), 0.5*(c[1:, 1] + c[:-1, 1])*np.diff(th))))

        # 4. exit throat at the mean radius
        s5 = 2*np.pi*r5/self.n_blades_R
        o5 = s5*self.Vel_Tri_R['vm5']/self.Vel_Tri_R['w5']

        self.camber = {'s': s, 'beta_shroud': beta_s, 'beta_hub': beta_h,
                       'theta_shroud': theta_s, 'theta_hub': theta_h,
                       'z_shroud': shroud[:, 0], 'z_hub': hub[:, 0],
                       'wrap_shroud': float(abs(theta_s[-1])), 'wrap_hub': float(abs(theta_h[-1])),
                       'L_blade_shroud': length3d(shroud, theta_s), 'L_blade_hub': length3d(hub, theta_h),
                       'beta_5t': float(beta_5t), 'beta_5h': float(beta_h[-1]),
                       'beta_hub_max': float(np.max(np.abs(beta_h))),
                       'o5': float(o5), 't5_o5': float(self.params['t5t']/o5), 'c1': c1, 'c2': c2}
        return self.camber

    def plot_rotor_camberline(self, axs=None):
        """2026-12-17 aa: blade angle beta(m/L) and wrap angle theta(z) of self.camber (rotor_camberline)."""
        if not hasattr(self, 'camber'):
            self.rotor_camberline()
        cb = self.camber
        if axs is None:
            fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
        axs[0].plot(cb['s'], np.degrees(cb['beta_shroud']), "b-", label="shroud")
        m_h = np.concatenate(([0.0], np.cumsum(np.hypot(*np.diff(self.channel['hub'], axis=0).T))))
        axs[0].plot(m_h/m_h[-1], np.degrees(cb['beta_hub']), "k-", label="hub (radial fibres)")
        axs[0].set_xlabel("m / L [-]")
        axs[0].set_ylabel("blade angle beta [deg]")
        axs[0].set_title(f"Blade angle (c1 = {cb['c1']:g}, c2 = {cb['c2']:g})")
        axs[1].plot(cb['z_shroud']*1e3, np.degrees(cb['theta_shroud']), "b-", label="shroud")
        axs[1].plot(cb['z_hub']*1e3, np.degrees(cb['theta_hub']), "k--", label="hub")
        axs[1].set_xlabel("z [mm]")
        axs[1].set_ylabel("wrap angle theta [deg]")
        axs[1].set_title(f"Wrap angle (total {np.degrees(cb['wrap_shroud']):.1f} deg)")
        for ax in axs:
            ax.grid(ls=":", alpha=0.5)
            ax.legend(fontsize=8)
        return axs

    # ---------------- Axial view (2026-12-23) ---------------------------------------------------------------

    def axial_view_geometry(self):
        """
        2026-12-23 (Basile: view of the turbine along its axis): outlines of the final design in the plane
        normal to the axis, seen from the rotor OUTLET (z towards the reader), rotation counterclockwise.
        No new sizing: only the dimensions of the design.
          - stator: straight chord at gamma_S, thickness t2 / tmaxS at 0.4 c / t3 (as stator_vane_geometry);
          - rotor: channel and wrap angle of rotor_meridional_channel and rotor_camberline; tip thickness from
            t4 to t5t, linear along the shroud (simplification);
          - volute: circular sections of inner radius r2, volute_section_radius. Its straight inlet duct (length
            and inner wall) is only illustrative; the scroll is drawn up to the duct. None if volute_Ks = 0.
        Angular positions between volute, stator and rotor: arbitrary.
        Returns a dict of (n, 2) arrays (x, y) [m]: 'vanes' and 'blades', 'tips' (lists, one per blade),
        'scroll', 'duct_out', 'duct_in' (or None).
        """
        if not hasattr(self, 'camber'):
            self.rotor_camberline()
        p, ch, cb = self.params, self.channel, self.camber

        def polar(r, theta):
            return np.column_stack((r*np.cos(theta), r*np.sin(theta)))

        def copies(xy, n):
            out = []
            for a in 2*np.pi*np.arange(n)/n:
                c, s = np.cos(a), np.sin(a)
                out.append(xy @ np.array([[c, s], [-s, c]]))
            return out

        # Stator vane: trailing edge at (r3, 0), leading edge upstream (theta < 0: swirl > 0)
        c, g = p['chord_S'], p['gamma_S']
        along, normal = np.array([np.cos(g), -np.sin(g)]), np.array([np.sin(g), np.cos(g)])
        d = np.array([0.0, 0.6, 1.0])*c                                   # from the trailing edge
        half = 0.5*np.array([p['t3'], p['tmaxS'], p['t2']])
        axis = np.array([p['r3'], 0.0]) + d[:, None]*along
        vane = np.vstack((axis + half[:, None]*normal, (axis - half[:, None]*normal)[::-1]))

        # Rotor blade: surface between shroud and hub, and its tip (shroud edge with the thickness)
        r_s, r_h = ch['shroud'][:, 1], ch['hub'][:, 1]
        blade = np.vstack((polar(r_s, cb['theta_shroud']), polar(r_h, cb['theta_hub'])[::-1]))
        t = p['t4'] + (p['t5t'] - p['t4'])*cb['s']
        dth = 0.5*t/np.cos(cb['beta_shroud'])/r_s                         # tangential half thickness
        tip = np.vstack((polar(r_s, cb['theta_shroud'] + dth), polar(r_s, cb['theta_shroud'] - dth)[::-1]))

        out = {'vanes': copies(vane, int(round(self.n_blades_S))),
               'blades': copies(blade, int(round(self.n_blades_R))),
               'tips': copies(tip, int(round(self.n_blades_R))),
               'scroll': None, 'duct_out': None, 'duct_in': None}

        if getattr(self, 'volute', None):
            # The section decreases in the flow direction: azimuth a from the inlet = 2 pi - theta
            r2, R_i = p['r2'], self.volute['R_inlet']
            a = np.linspace(0.0, 2*np.pi, 2001)
            scroll = polar(r2 + 2*self.volute_section_radius(2*np.pi - a), a)
            in_duct = (a > 1.5*np.pi) & (scroll[:, 0] >= r2)              # last part, reached by the duct
            end = np.argmax(in_duct) if in_duct.any() else len(a) - 1
            y_tongue = scroll[end, 1]
            y_in = min(y_tongue, 0.0) - 2*R_i
            out['scroll'] = scroll[:end + 1]
            out['duct_out'] = np.array([[r2 + 2*R_i, y_in], [r2 + 2*R_i, 0.0]])
            out['duct_in'] = np.array([[r2, y_in], [r2, y_tongue]])
        return out

    def plot_axial_view(self, ax=None):
        """2026-12-23: view of the turbine along its axis, from the rotor outlet [mm] (axial_view_geometry)."""
        g = self.axial_view_geometry()
        p = self.params
        if ax is None:
            fig, ax = plt.subplots(figsize=(8, 8))
        mm = 1e3
        a = np.linspace(0, 2*np.pi, 361)

        ax.fill(p['r4']*mm*np.cos(a), p['r4']*mm*np.sin(a), facecolor="0.95", edgecolor="none")   # hub surface
        for key, face, edge, lw in (('blades', "#cfe0f5", "none", 0), ('tips', "#1f5fa8", "#1f5fa8", 0.5),
                                    ('vanes', "0.45", "0.2", 0.5)):
            for xy in g[key]:
                ax.fill(xy[:, 0]*mm, xy[:, 1]*mm, facecolor=face, edgecolor=edge, lw=lw)
        for xy in g['blades']:                                            # trailing edges, r5t to r5h
            te = xy[len(xy)//2 - 1:len(xy)//2 + 1]
            ax.plot(te[:, 0]*mm, te[:, 1]*mm, color="#1f5fa8", lw=1.5)

        for r in (p['r4'], p['r5t']):
            ax.plot(r*mm*np.cos(a), r*mm*np.sin(a), color="#1f5fa8", lw=0.7, ls=":")
        ax.fill(p['r5h']*mm*np.cos(a), p['r5h']*mm*np.sin(a), facecolor="0.88", edgecolor="0.3", lw=0.8)

        if g['scroll'] is not None:
            for key in ('scroll', 'duct_out', 'duct_in'):
                ax.plot(g[key][:, 0]*mm, g[key][:, 1]*mm, "k-", lw=1.8)
            x, y = g['duct_out'][0, 0] - self.volute['R_inlet'], g['duct_out'][0, 1]
            ax.annotate("", xy=(x*mm, (y + 1.3*self.volute['R_inlet'])*mm), xytext=(x*mm, y*mm),
                        arrowprops=dict(arrowstyle="-|>", color="k", lw=1.5))

        # Direction of rotation, on the hub
        r = 0.6*p['r5h']*mm
        b = np.radians(np.linspace(-60, 200, 60))
        ax.plot(r*np.cos(b), r*np.sin(b), color="0.3", lw=1.3)
        ax.annotate("", xy=(r*np.cos(b[-1] + 0.2), r*np.sin(b[-1] + 0.2)), xytext=(r*np.cos(b[-1]), r*np.sin(b[-1])),
                    arrowprops=dict(arrowstyle="-|>", color="0.3", lw=1.3))

        ax.plot([], [], "s", color="0.45", label=f"stator, {len(g['vanes'])} vanes (r2 = {p['r2']*mm:.0f}, r3 = {p['r3']*mm:.0f} mm)")
        ax.plot([], [], "s", color="#1f5fa8", label=f"rotor, {len(g['blades'])} blades (r4 = {p['r4']*mm:.0f}, r5t = {p['r5t']*mm:.0f} mm)")
        if g['scroll'] is not None:
            ax.plot([], [], "k-", lw=1.8, label=f"volute (inlet diameter {2*self.volute['R_inlet']*mm:.0f} mm)")
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm]")
        ax.set_title("Axial view, from the rotor outlet")
        ax.set_aspect("equal")
        ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, frameon=False)
        return ax

if __name__ == "__main__":
    
    # Same CO2 example as the mean-line model
    Turb = RadialTurbineGeometryDesign('CO2')

    Turb.set_inputs(
        mdot = 100, # kg/s
        W_dot = 4.69*1e6, # W
        p0_su = 140*1e5, # Pa
        T0_su = 273.15 + 121, # K
        p_ex = 39.8*1e5, # Pa
        )

    Turb.set_parameters(
        # 2026-12-23: design ranges of Aqel 2023 (PhD thesis, Brunel), Table 6.5. Were psi 0.5-1.5, phi 0.3-0.6,
        # xhi 0.3-0.6, r5h/r5t 0.3-0.4, no limit on r5t/r4
        psi_bounds = [0.85, 1.0], # [-] : Dh0/u4^2
        phi_bounds = [0.2, 0.3], # [-] : vm5/u4
        xhi_bounds = [1.0, 1.5], # [-] : vm5/vm4
        r5_r4_bounds = [0.3, 0.7], # [-] : r5/r4 ratio
        r5h_r5t_bounds = [0.4, 0.7], # [-] : hub_tip ratio at the exit
        r5t_r4_max = 0.7, # [-] : largest rotor outlet tip radius / inlet radius (optional)

        S_b4_ratio = 1.05, # flow path length / blade height: 1 to 2, 1.05 max for CO2
        t_TE_c_S_max = 0.02, # [-]
        t_TE_S = 5*1e-4, # [m]
        cl_a = 0.4*1e-3, # [m] : Axial clearance
        cl_r = 0.4*1e-3, # [m] : Radial clearance

        damping = 0.5, # [-]
        r5t_guess = 0.15, # [m]
        r4_guess = 0.22, # [m]
        channel_sf = 0.3, # [-] : shape factor of the rotor channel (free choice, no source)
        volute_Ks = 0.1741, # [-] : volute loss coefficient (Bian et al. 2021, original volute)
        )

    Turb.design(max_iter=50, n_jobs=-1)

    Turb.plot_rotor_meridional_channel()
    Turb.plot_rotor_camberline()
    Turb.plot_axial_view()
    plt.show()
