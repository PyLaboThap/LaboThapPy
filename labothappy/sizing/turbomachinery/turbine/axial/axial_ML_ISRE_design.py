"""
Axial turbine design: 1D mean line + isentropic simple radial equilibrium (ISRE) + blade sections (2026-12-17 o;
file and class renamed from SRE to ISRE and examples of the 1D model added, 2026-12-17 p; de-swirl stator by
Lieblein's rules of NASA SP-36 when outside NACA RM L51G31, 2026-12-17 q; de-swirl inlet angle and diffusion
factor checked in the design passes, 2026-12-17 r).

Basile: "Reecris le code d'equilibre radial alors, en reprenant le code 1D, et en y ajoutant simplement
l'equilibre radial ISRE avec le calcul des geometries".

- Performance: the 1D mean-line model with Aungier losses (axial_ML_design,
  class AxialTurbineMeanLineDesign), inherited unchanged: same inputs, parameters, design variables, loss model,
  Dh0 loop on p_ex, PSO (design, design_parallel) and outputs.
- Spanwise flow: isentropic simple radial equilibrium (ISRE: h0 and s uniform along the span, NASA SP-290 vol. 1,
  1972, ch. 3, eq. 3-26 and 3-29: d(vm^2)/dr = -2 (vu / r) d(r vu)/dr), with the swirl law of the repeating stage of
  the mean line, R(r) = 1 - a / u and psi(r) u^2 = psi u_m^2 (same constants a, b as Perrotti 2013, Lund thesis
  "Two dimensional design of axial compressor - LUAX-C", app. B2; the former disc model 'turbine C',
  mean_line_ISRE_axial_turbine_loss_model_design, was removed on 2026-12-17 s):
      stator outlet (= rotor inlet):  vu = a + b / r
      rotor outlet (= stator inlet):  vu = a - b / r       a = u_m (1 - R), b = psi u_m r_m / 2
      de-swirl stator outlet:         vu = 0
      vm^2(r) = vm_m^2 - 2 [a^2 ln(r / r_m) + sign a b (1 / r_m - 1 / r)]   (sign +1 stator outlet, -1 rotor outlet)
  Closed form: no fixed point and no loss model per radius. With h0 and s uniform the losses are the mean-line
  ones on every radius ("in preliminary design calculations it is often adequate to specify a mean-line value of
  loss and to assume that the entropy generated is the same on each stream-tube", Casey & Robinson 2008, p. 5).
  The mean-line triangle is recovered at r = r_m.
- Feasibility on the span, in every design pass (cheap, analytic): a design is rejected (objective 10000, reason in
  self.sre_reject) when
    * vm^2 <= 0 at a radius of a row (the vortex law gives no meridional flow there);
    * the rotor reaction at the hub R(r_hub) = 1 - a / u_hub is below params['R_hub_min'] (default 0: a negative
      reaction means a relative flow decelerating through the rotor at the hub);
    * a row Mach number on the span is above params['M_max'] (default 0.9, the limit of the mean line): stator
      v / a, rotor w / a, inlet and outlet; the speed of sound is the mean-line static value of the station
      (the radial variation of a is not computed in the PSO);
    * de-swirl stator (unless params['deswirl_method'] = 'rm_l51g31'): an inlet angle |alpha| below 5 deg at a
      radius (Lieblein's Fig. 161, NASA SP-36, not readable below 5 deg: no section can be set there), or a
      diffusion factor above params['deswirl_D_max'] (default 0.7, Basile 2026-12-17). Diffusion factor of SP-36
      eq. 54, D = (1 - V2/V1) + |delta_V_theta| / (2 sigma V1), with the spanwise velocities of the row and
      sigma(r) = chord N_B / (2 pi r); SP-36 p. 211: D above about 0.62 indicates boundary-layer separation in the
      cascade data, so a design between params['deswirl_D_warn'] (default 0.62) and deswirl_D_max is kept and
      compute_spanwise warns.
  The radii checked are params['n_span'] (default 5) points from hub to tip, both included.
- After the design (compute_spanwise): static states on the span from h = h0 - v^2 / 2 and s of the mean line
  (HEOS), Mach numbers, and the mass flow of the vortex law int(rho vm 2 pi r dr) / mdot of every row outlet (the
  blade height is the mean-line one, A = mdot / (rho_m vm_m) = 2 pi r_m h: the ratio shows the error of this
  height for the spanwise flow; it is reported, not corrected).
- Blade sections (compute_blade_geometry): Bezier curves (Agromayor et al. 2021; default since 2026-12-23) or
  Pritchard (ASME 85-GT-219), params['blade_profile'], for the stators and rotors, NACA 65 for the de-swirl stator (design point of RM L51G31, or Lieblein's reference point of
  NASA SP-36 when the inlet angle is outside RM L51G31), stacked in 3D.
"""

import warnings

import numpy as np
import CoolProp.CoolProp as CP
from scipy.optimize import brentq
import matplotlib.pyplot as plt

from labothappy.sizing.turbomachinery.turbine.axial.axial_ML_design import (
    AxialTurbineMeanLineDesign as AxialTurbineMeanLine1D)
from labothappy.correlations.turbomachinery.blade_geometry import (bezier_row, pritchard_section_chord,
    pritchard_section_chord_tmax, mirror, edge_radius_from_blockage, naca65_design, naca65_cascade_section,
    lieblein_design, stack_sections)


class AxialTurbineISREDesign(AxialTurbineMeanLine1D):
    """1D mean-line axial turbine (Aungier losses) + isentropic simple radial equilibrium + blade sections."""

    # ---------------- spanwise velocity triangles ----------------------------------------------------------------

    def spanwise_triangle(self, r, station):
        """
        Velocity triangle at the radii r [m] of a station, from the swirl law of the module docstring.
        station: 'S_out' (stator outlet = rotor inlet), 'R_out' (rotor outlet = stator inlet, also the inlet of the
        first stator, as in the mean line), 'D_out' (de-swirl stator outlet), 'IN' (first stator
        inlet, 2026-12-22: 'R_out' if params['alpha_in'] is None, else constant flow angle
        alpha_in on the span: vu = vm tan(alpha_in), ISRE vm dvm/dr = -(vu/r) d(r vu)/dr
        -> vm = vm_m (r / r_m)^(-sin^2 alpha_in)).
        Returns a dict of arrays: r, u, vu, vm2 (vm^2, may be <= 0), vm (nan where vm2 <= 0), wu, v, w,
        alpha = atan(vu / vm), beta = atan(wu / vm) [rad] (signs of the mean line).
        """
        r = np.atleast_1d(np.asarray(r, dtype=float))
        u_m = self.Vel_Tri['u']
        vm_m = self.Vel_Tri['vm']
        a = u_m*(1 - self.R)
        b = self.psi*u_m*self.r_m/2
        if station == 'IN':
            if self.params.get('alpha_in', None) is None:
                station = 'R_out'
        if station == 'IN':
            k = np.tan(np.radians(self.params['alpha_in']))
            vm2 = vm_m**2*(r/self.r_m)**(-2*k**2/(1 + k**2))
            vu = k*np.sqrt(vm2)
        elif station == 'D_out':
            vu = np.zeros_like(r)
            vm2 = np.full_like(r, vm_m**2)
        else:
            sign = 1.0 if station == 'S_out' else -1.0
            if station not in ('S_out', 'R_out'):
                raise ValueError(f"unknown station {station}")
            vu = a + sign*b/r
            vm2 = vm_m**2 - 2*(a**2*np.log(r/self.r_m) + sign*a*b*(1/self.r_m - 1/r))
        vm = np.where(vm2 > 0, np.sqrt(np.abs(vm2)), np.nan)
        u = self.omega_rads*r
        wu = vu - u
        return dict(r=r, u=u, vu=vu, vm2=vm2, vm=vm, wu=wu, v=np.sqrt(vu**2 + vm**2), w=np.sqrt(wu**2 + vm**2),
                    alpha=np.arctan(vu/vm), beta=np.arctan(wu/vm))

    def spanwise_rows(self, n_span=None):
        """
        Rows of the design with their radii (n_span points hub to tip, both included; hub and tip from the mean
        radius and the row blade height) and inlet / outlet triangles.
        Station positions of the mean-line states (stage.static_states): stator 1 -> 2, rotor 2 -> 3, de-swirl 1 -> 2.
        """
        n = int(n_span or self.params.get('n_span', 5))
        rows = []
        for k, stage in enumerate(self.stages[:-1]):
            # 2026-12-22: first stator inlet 'IN' (params['alpha_in'], 'R_out' by default)
            st_in_S = 'IN' if k == 0 else 'R_out'
            for row, h, st_in, st_out, pos in (('S', stage.h_blade_S, st_in_S, 'S_out', (1, 2)),
                                               ('R', stage.h_blade_R, 'S_out', 'R_out', (2, 3))):
                r = np.linspace(self.r_m - h/2, self.r_m + h/2, n)
                rows.append(dict(stage=k, row=row, stage_obj=stage, r=r, pos=pos,
                                 inlet=self.spanwise_triangle(r, st_in), outlet=self.spanwise_triangle(r, st_out)))
        stage = self.stages[-1]
        r = np.linspace(self.r_m - stage.h_blade_S/2, self.r_m + stage.h_blade_S/2, n)
        rows.append(dict(stage=len(self.stages) - 1, row='D', stage_obj=stage, r=r, pos=(1, 2),
                         inlet=self.spanwise_triangle(r, 'R_out'), outlet=self.spanwise_triangle(r, 'D_out')))
        return rows

    def check_spanwise(self, n_span=None):
        """
        Feasibility of the spanwise flow (module docstring). Returns None if feasible, else the reason (str).
        Sets self.sre_M_max (largest row Mach number on the span), self.sre_R_hub (smallest rotor hub reaction),
        self.sre_deswirl_alpha_min [deg] and self.sre_deswirl_D_max (de-swirl stator, see deswirl_diffusion).
        """
        M_lim = self.params.get('M_max', 0.9)
        R_hub_min = self.params.get('R_hub_min', 0.0)
        self.sre_M_max, self.sre_R_hub = 0.0, np.inf
        self.sre_deswirl_alpha_min, self.sre_deswirl_D_max = np.nan, np.nan
        reason = None
        for row in self.spanwise_rows(n_span):
            name = f"{row['row']} stage {row['stage'] + 1}"
            for side in ('inlet', 'outlet'):
                if np.any(row[side]['vm2'] <= 0):
                    return f"vm^2 <= 0 at the {side} of {name}"
            st = row['stage_obj']
            a_in, a_out = st.get_static_prop('A', row['pos'][0]), st.get_static_prop('A', row['pos'][1])
            key = 'w' if row['row'] == 'R' else 'v'
            M = max(np.max(row['inlet'][key])/a_in, np.max(row['outlet'][key])/a_out)
            if M > self.sre_M_max:
                self.sre_M_max = float(M)
            if M > M_lim and reason is None:
                reason = f"Mach {M:.3f} > M_max {M_lim} on the span of {name}"
            if row['row'] == 'R':
                R_hub = 1 - self.Vel_Tri['u']*(1 - self.R)/(self.omega_rads*row['r'][0])
                self.sre_R_hub = min(self.sre_R_hub, R_hub)
                if R_hub < R_hub_min and reason is None:
                    reason = f"hub reaction {R_hub:.3f} < R_hub_min {R_hub_min} ({name})"
            if row['row'] == 'D' and self.params.get('deswirl_method', 'auto') != 'rm_l51g31':
                alpha1, D = self.deswirl_diffusion(row)
                self.sre_deswirl_alpha_min, self.sre_deswirl_D_max = float(np.min(alpha1)), float(np.max(D))
                D_max = self.params.get('deswirl_D_max', 0.7)
                if self.sre_deswirl_alpha_min < 5.0 and reason is None:
                    reason = (f"de-swirl inlet angle {self.sre_deswirl_alpha_min:.2f} deg < 5 deg "
                              f"(Lieblein, NASA SP-36 Fig. 161)")
                if self.sre_deswirl_D_max > D_max and reason is None:
                    reason = f"de-swirl diffusion factor {self.sre_deswirl_D_max:.3f} > deswirl_D_max {D_max}"
        return reason

    def deswirl_diffusion(self, row):
        """
        De-swirl stator row of spanwise_rows: inlet angle |alpha1| [deg] and diffusion factor of NASA SP-36 eq. 54,
        D = (1 - V2/V1) + |vu1 - vu2| / (2 sigma V1), on its radii (spanwise velocities, sigma(r) = chord N_B /
        (2 pi r), N_B the rounded blade count as in compute_blade_geometry).
        """
        st = row['stage_obj']
        I, O = row['inlet'], row['outlet']
        sigma = st.chord_S*int(round(st.n_blade_S))/(2*np.pi*row['r'])
        D = 1 - O['v']/I['v'] + np.abs(I['vu'] - O['vu'])/(2*sigma*I['v'])
        return np.degrees(np.abs(I['alpha'])), D

    def design_system_one_pass(self, x):
        """Mean-line pass (inherited), then the spanwise feasibility check (check_spanwise)."""
        obj = super().design_system_one_pass(x)
        self.sre_reject = None
        if obj < 10000:
            try:
                self.sre_reject = self.check_spanwise()
            except Exception as e:   # geometry of a failed pass (missing heights, ...)
                self.sre_reject = f"{type(e).__name__}: {e}"
            if self.sre_reject is not None:
                self.obj = 10000
                return self.obj
        return obj

    # ---------------- spanwise states (after the design) -----------------------------------------------------------

    def compute_spanwise(self, n_span=None):
        """
        Spanwise flow of the final design (call after design() or design_system(x)); results in self.spanwise
        (list of rows). For each row, inlet and outlet: triangle arrays and static states on the span from
        h = h0 - v^2 / 2 (h0 = h_m + v_m^2 / 2 of the mean line, uniform) and s = s_m (uniform), HEOS: p, T, rho, a,
        Mach (stator v / a, rotor w / a); reaction of the rotors R(r) = 1 - a / u; outlet mass-flow ratio
        int(rho vm 2 pi r dr) / mdot (trapezoidal).
        """
        if not hasattr(self, 'AS_sre'):
            self.AS_sre = CP.AbstractState('HEOS', self.fluid)
        AS = self.AS_sre
        rows = self.spanwise_rows(n_span)
        for row in rows:
            st = row['stage_obj']
            for side, pos in (('inlet', row['pos'][0]), ('outlet', row['pos'][1])):
                T = row[side]
                v_m = np.interp(self.r_m, T['r'], T['v'])
                h0 = st.get_static_prop('H', pos) + v_m**2/2
                s = st.get_static_prop('S', pos)
                for key in ('h', 'p', 'T', 'rho', 'a'):
                    T[key] = np.full_like(T['r'], np.nan)
                for i in range(len(T['r'])):
                    T['h'][i] = h0 - T['v'][i]**2/2
                    AS.update(CP.HmassSmass_INPUTS, T['h'][i], s)
                    T['p'][i], T['T'][i], T['rho'][i] = AS.p(), AS.T(), AS.rhomass()
                    T['a'][i] = AS.speed_sound()
                T['M'] = (T['w'] if row['row'] == 'R' else T['v'])/T['a']
            out = row['outlet']
            row['mdot_ratio'] = np.trapz(out['rho']*out['vm']*2*np.pi*out['r'], out['r'])/self.inputs['mdot']
            if row['row'] == 'R':
                row['reaction'] = 1 - self.Vel_Tri['u']*(1 - self.R)/(self.omega_rads*row['r'])
            if row['row'] == 'D':
                row['alpha_in_deg'], row['D'] = self.deswirl_diffusion(row)
                D_warn = self.params.get('deswirl_D_warn', 0.62)
                if np.max(row['D']) > D_warn:
                    warnings.warn(f"de-swirl stator: diffusion factor {np.max(row['D']):.3f} > {D_warn} "
                                  f"(NASA SP-36 p. 211: separation in the cascade data above about 0.62)",
                                  stacklevel=2)
        self.spanwise = rows
        return rows

    # ---------------- blade sections -------------------------------------------------------------------------------

    def _bezier_sections(self, name, radii, N_B, chord, t_max_c, ang_in, ang_out, M_out, t_TE, n_points,
                         start=None):
        """
        2026-12-23 (Basile: "des courbes de bezier plutot que Pritchard"): Bezier sections of a
        stator / rotor on its radii (blade_geometry/bezier.py, Agromayor et al. 2021).
        Imposed: chord, t_max / chord (stress check), throat o = s sin(beta_g) of the 1D model
        (gauging_angle_salah with s/e = params['s_e_ratio']), metal angles (inlet: flow angle;
        outlet: o = s cos(beta_out) - 2 R_TE as for Pritchard), R_LE, R_TE. Solved: stagger and
        thickness scale. The unguided turning zeta is a result (entry 'zeta', zeta_rule 'result').
        Shape constant on the span, params['blade_bezier_shape'] (value, or dict S / R):
          'fit' (default): fitted for the smoothest curvature, starting from the shape 'start' (same
          row of the previous stage, given by compute_blade_geometry);
          'fixed': SHAPE_FIXED of bezier.py, no fit (about 5 times faster, curvature slightly less smooth);
          6 or 10 numbers: imposed shape.
        Returns one (section or None, dict of the entry values, error or None) per radius.
        """
        p = self.params

        def get(key, default=None):
            v = p.get(key, default)
            return v[name] if isinstance(v, dict) else v
        rows, values = [], []
        for r, a_in, a_out, M in zip(radii, ang_in, ang_out, M_out):
            s = 2*np.pi*r/N_B
            bg = self.gauging_angle_salah(a_out, M, s, self.suction_back_radius(s, name), name)
            o = s*abs(np.sin(bg))
            cos_metal = (o + t_TE)/s   # o = s cos(beta_out) - 2 R_TE
            if not 0 < cos_metal < 1:
                values.append((None, f"metal exit angle undefined: (o + t_TE) / s = {cos_metal:.3f}"))
                continue
            b_out = np.sign(a_out)*np.degrees(np.arccos(cos_metal))
            b_in = np.degrees(a_in)
            mirrored = bool(b_in < b_out)
            bi, bo = (-b_in, -b_out) if mirrored else (b_in, b_out)
            if 'blade_LE_blockage' in p:
                R_LE = edge_radius_from_blockage(get('blade_LE_blockage'), r, N_B, bi)
            else:
                R_LE = get('blade_LE_tmax', 0.4)*t_max_c*chord
            rows.append(dict(chord=chord, t_max_c=t_max_c, pitch=s, throat=o, beta_in=bi,
                             beta_out=bo, R_LE=R_LE, R_TE=t_TE/2))
            values.append((dict(throat=o, beta_out=b_out, deviation=np.degrees(a_out) - b_out,
                                mirrored=mirrored, R_LE=R_LE, zeta_rule='result'), None))
        built = []
        if rows:
            shape = get('blade_bezier_shape', 'fit')
            if isinstance(shape, str) and shape == 'fit':
                shape = None
            built = bezier_row(rows, shape=shape, n_points=4*n_points + 1, start=start)[0]
        built = iter(built)
        out = []
        for entry, error in values:
            sec = next(built) if error is None else None
            if isinstance(sec, Exception):
                sec, error = None, f"ValueError: {sec}"
            if sec is not None:
                entry['zeta'] = sec['zeta']
            out.append((sec, entry or {}, error))
        return out

    def _section_o_zeta(self, name, r, N_B, chord, t_max_c, a_in, a_out, M_out, t_TE, n_points):
        """
        2026-12-22 (Basile: "garde la 1"): Pritchard section of a stator / rotor at radius r,
        throat o and unguided turning zeta solved together from
          (1) the Ainley-Mathieson outlet angle as Salah 2023 eq. 3.32-3.35 (gauging_angle_salah),
              its 4 s/e term from the profile: s/e = zeta / cos(beta_g) (beta_g from tangential).
              Derived 2026-12-22: e = arc of the uncovered turning (Dahlquist 2009), length
              ~ s sin|beta_throat|; checked on Pritchard arcs within 3 % (Claude Logs/tmp/
              pritchard_zeta_2026-12-22);
          (2) Pritchard 85-GT-219 p. 4: "the unguided turning can be determined by requiring the
              suction surface second derivative to be continuous at the throat" (cubic 3 -> 2
              versus arc 2 -> 1 at point 2).
        zeta: first sign change of (2) on 1-45 deg (1 deg steps), then brentq. Chord and
        t_max / chord imposed (params['blade_match_t_max'], default True).
        params['blade_unguided_turning'] given: zeta imposed, s/e = params['s_e_ratio'] (1D model).
        No solution of (1) + (2): s/e = params['s_e_ratio'], zeta = s/e cos(beta_g) (same
        relation), entry 'zeta_rule' = 'fallback s_e_ratio'.
        Returns the section (not mirrored) and a dict of the entry values.
        """
        p = self.params

        def get(key, default=None):
            v = p.get(key, default)
            return v[name] if isinstance(v, dict) else v
        s = 2*np.pi*r/N_B
        wedge = get('blade_wedge_in', 20.0)
        t_max = t_max_c*chord
        e_1D = self.suction_back_radius(s, name)

        def throat_of(zeta_deg):
            bg = self.gauging_angle_salah(a_out, M_out, s, e_1D, name)
            if zeta_deg is not None:
                for _ in range(100):   # e = s cos(beta_g) / zeta: fixed point on beta_g
                    e = s*np.cos(bg)/np.radians(zeta_deg)
                    bg_new = self.gauging_angle_salah(a_out, M_out, s, e, name)
                    done = abs(bg_new - bg) < 1e-12
                    bg = bg_new
                    if done:
                        break
            return s*abs(np.sin(bg)), bg

        def build(zeta_deg, zeta_for_throat):
            o, bg = throat_of(zeta_for_throat)
            cos_metal = (o + t_TE)/s   # Pritchard: o = s cos(beta_out) - 2 R_TE
            if not 0 < cos_metal < 1:
                raise ValueError(f"metal exit angle undefined: (o + t_TE) / s = {cos_metal:.3f}")
            b_out = np.sign(a_out)*np.degrees(np.arccos(cos_metal))
            b_in = np.degrees(a_in)
            mirrored = b_in < b_out
            bi, bo = (-b_in, -b_out) if mirrored else (b_in, b_out)
            if 'blade_LE_blockage' in p:
                R_LE = edge_radius_from_blockage(get('blade_LE_blockage'), r, N_B, bi)
            else:
                R_LE = get('blade_LE_tmax', 0.4)*t_max
            kw = dict(throat=o, zeta=zeta_deg, n_points=n_points)
            if p.get('blade_match_t_max', True):
                sec = pritchard_section_chord_tmax(chord, t_max_c, r, N_B, bi, wedge, bo, R_LE,
                                                   t_TE/2, **kw)
            else:
                sec = pritchard_section_chord(chord, r, N_B, bi, wedge, bo, R_LE, t_TE/2, **kw)
            return sec, dict(throat=o, beta_out=b_out, deviation=np.degrees(a_out) - b_out,
                             mirrored=mirrored, R_LE=R_LE, wedge_in=wedge, zeta=zeta_deg,
                             s_e=s/sec['points']['r0'])

        def jump(zeta_deg):
            sec = build(zeta_deg, zeta_deg)[0]
            pt, a = sec['points'], sec['cubic_ss']
            return 2*a[2] + 6*a[3]*pt['x2'] + pt['r0']**2/(pt['y2'] - pt['y0'])**3

        zeta_in = get('blade_unguided_turning')
        if zeta_in is not None:
            sec, out = build(zeta_in, None)
            out['zeta_rule'] = 'imposed'
            return sec, out
        prev = None
        for z in np.arange(1.0, 45.01, 1.0):
            try:
                v = jump(z)
            except ValueError:
                prev = None
                continue
            if prev is not None and prev[1]*v <= 0:
                zs = brentq(jump, prev[0], z, xtol=1e-6)
                sec, out = build(zs, zs)
                out['zeta_rule'] = 'throat correlation + curvature continuity'
                return sec, out
            prev = (z, v)
        o, bg = throat_of(None)
        s_e = s/e_1D
        sec, out = build(np.degrees(s_e*np.cos(bg)), None)
        out['zeta_rule'] = 'fallback s_e_ratio'
        return sec, out

    def compute_blade_geometry(self, n_points=40, stack="centroid", n_span=None):
        """
        Blade sections of the final design on the radii of compute_spanwise (called here); results in
        self.blade_geometry = {'stages': [{'S', 'R', 'S_3D', 'R_3D'}], 'deswirl', 'deswirl_3D'}.

        Stators and rotors, params['blade_profile'] (2026-12-23):
          'bezier' (default): Bezier curves, see _bezier_sections; the throat, metal angles, chord, t_max and
          R_LE = params['blade_LE_tmax'] * t_max (default 0.4) are defined as below, but the unguided turning is a
          result: blade_unguided_turning, blade_wedge_in and blade_match_t_max are not used;
          'pritchard': eleven-parameter airfoil of Pritchard (ASME 85-GT-219, 1985) on the cylinder of radius r:
          - N_B: blade count of the row (mean line, rounded); pitch s = 2 pi r / N_B; chord: mean-line chord of the
            row (constant along the span);
          - inlet blade angle = inlet flow angle at r (zero incidence): stator alpha, rotor beta (relative);
          - throat o = s sin(beta_g), beta_g from gauging_angle_salah (Ainley-Mathieson, Salah
            2023 eq. 3.32-3.35) with the outlet flow angle, Mach number and pitch at r; its 4 s/e
            term and the unguided turning zeta solved together (2026-12-22, Basile: "garde la 1",
            _section_o_zeta), unless params['blade_unguided_turning'] is given (zeta imposed,
            s/e = params['s_e_ratio']);
          - exit blade (metal) angle from Pritchard's throat rule o = s cos(beta_out) - 2 R_TE (Fig. 18), R_TE = t_TE / 2
            with t_TE of the mean line (stage.t_TE_S / t_TE_R), sign of the outlet flow angle;
          - t_max / chord = t_blade / chord of the stress check of the row (params['blade_match_t_max'], default True;
            False: Pritchard's default tangential chord);
          - a row turning from a negative to a positive angle (stators of the mean line) is built with the opposite
            angles and mirrored (y -> -y);
          - leading edge (scalar or dict {'S': .., 'R': ..}), 2026-12-22: no value in Pritchard 1985
            and none found elsewhere: design choices, documented, not derived. blade_wedge_in [deg]
            (default 20); R_LE = params['blade_LE_tmax'] * t_max (default 0.4), or params
            ['blade_LE_blockage'] [%] (eq. 25) if given. Tests 2026-12-22 (Claude Logs/tmp/
            pritchard_zeta_2026-12-22): wedge 20 and R_LE = 0.4 t_max built all 80 sections of two
            TCO2 designs (t_max/c 0.10 and 0.21), s/e 0.26-0.54 (Dahlquist 2009, 10 Siemens blades:
            0.30-0.61); a blockage in % of the pitch could not suit both thicknesses. A circle +
            cubics LE is never curvature-continuous (suction curvature <= 0.39 of the circle's) and
            the pressure surface often has an inflection (one warning per call): the sections are a
            starting geometry, not optimised.
        De-swirl stator: NACA 65-(C_l0) section of thickness ratio params['deswirl_t_c'] (default 0.10), inlet
        angle at r -> 0, solidity chord / s(r), set by params['deswirl_method']:
          - 'rm_l51g31': design point of NACA RM L51G31 Fig. 111 (camber C_l0 and angle of attack); measured data
            only: |alpha1| in [30, 70] deg, sigma in [0.5, 1.5], turning up to the tested cambers;
          - 'lieblein': reference (minimum-loss) point of Lieblein's rules, NASA SP-36 ch. VI (lieblein_design:
            equivalent circular-arc camber from eq. 274, incidence eqs. 261-262, deviation eqs. 268-271, stagger
            eq. 272); charts for beta1 in [5, 70] deg and sigma in [0.4, 2.0], extrapolated by Lieblein outside the
            RM L51G31 range (flag 'extrapolated_by_Lieblein' of the section);
          - 'auto' (default): 'rm_l51g31' if every section of the row is inside its data, else 'lieblein' for the
            whole row (one rule for the row: the two references differ, minimum-loss versus design incidence, and
            mixing them would make a step in the setting along the span).
        A section outside the data of the method is not built and the reason is stored.
        Sections of a row are stacked on their centroid ('centroid', 'le' or 'te') in 3D (X axial, Y, Z; m).
        """
        p = self.params
        get = lambda key, row, default=None: (p.get(key, default)[row] if isinstance(p.get(key, default), dict)
                                              else p.get(key, default))
        profile = p.get('blade_profile', 'bezier')
        if profile not in ('bezier', 'pritchard'):
            raise ValueError(f"params['blade_profile'] = {profile!r}: 'bezier' or 'pritchard'")
        if profile == 'bezier':
            unused = [k for k in ('blade_unguided_turning', 'blade_wedge_in', 'blade_match_t_max') if k in p]
            if unused:
                warnings.warn(f"compute_blade_geometry: {', '.join(unused)} not used by blade_profile = 'bezier' "
                              "(only by 'pritchard')", stacklevel=2)
        rows = self.compute_spanwise(n_span)
        geo = {'stages': [dict() for _ in self.stages[:-1]], 'deswirl': None}
        n_infl = 0
        last_shape = {}   # 2026-12-23: Bezier shape of the last stator / rotor, start of the next fit

        for row in rows:
            st, name = row['stage_obj'], row['row']
            I, O = row['inlet'], row['outlet']
            sections = []
            if name == 'D':
                N_B = int(round(st.n_blade_S))
                t_c = p.get('deswirl_t_c', 0.10)
                method = p.get('deswirl_method', 'auto')
                if method not in ('auto', 'rm_l51g31', 'lieblein'):
                    raise ValueError(f"params['deswirl_method'] = {method!r}: 'auto', 'rm_l51g31' or 'lieblein'")
                cases = []
                for i, r in enumerate(row['r']):
                    s_i = 2*np.pi*r/N_B
                    cases.append((r, st.chord_S/s_i, np.degrees(I['alpha'][i]), np.degrees(O['alpha'][i])))

                def design(rule, sigma_i, b1, b2):
                    if rule == 'rm_l51g31':
                        d = naca65_design(b1, b2, sigma_i)
                        return dict(Cl0=d['Cl0'], alpha=d['alpha_d'], stagger=d['stagger'])
                    d = lieblein_design(b1, b2, sigma_i, t_c=t_c)
                    return {k: d[k] for k in ('Cl0', 'alpha', 'stagger', 'phi', 'i', 'delta', 'kappa1', 'kappa2',
                                              'extrapolated_by_Lieblein')}
                if method == 'auto':
                    method = 'rm_l51g31'
                    for r, sigma_i, b1, b2 in cases:
                        try:
                            naca65_design(b1, b2, sigma_i)
                        except ValueError:
                            method = 'lieblein'
                            break
                for i, (r, sigma_i, b1, b2) in enumerate(cases):
                    # D: SP-36 eq. 54 with the spanwise velocities (deswirl_diffusion, as the design check)
                    entry = dict(r=r, N_B=N_B, chord=st.chord_S, sigma=sigma_i, beta_in=b1, beta_out=b2, t_c=t_c,
                                 method=method, D=float(row['D'][i]), section=None, error=None)
                    try:
                        entry.update(design(method, sigma_i, b1, b2))
                        entry['section'] = naca65_cascade_section(entry['Cl0'], entry['stagger'], st.chord_S,
                                                                  t_c=t_c, n=2*n_points)
                    except Exception as e:
                        entry['error'] = f"{type(e).__name__}: {e}"
                    sections.append(entry)
                geo['deswirl'] = sections
                geo['deswirl_method'] = method
                continue

            if name == 'S':
                N_B, chord, t_TE = int(round(st.n_blade_S)), st.chord_S, st.t_TE_S
                t_max_c = st.t_blade_S/st.chord_S
                ang_in, ang_out, M_out = I['alpha'], O['alpha'], O['M']
            else:
                N_B, chord, t_TE = int(round(st.n_blade_R)), st.chord_R, st.t_TE_R
                t_max_c = st.t_blade_R/st.chord_R
                ang_in, ang_out, M_out = I['beta'], O['beta'], O['M']
            if profile == 'bezier':
                bezier = self._bezier_sections(name, row['r'], N_B, chord, t_max_c, ang_in, ang_out, M_out,
                                               t_TE, n_points, start=last_shape.get(name))
                for sec, _, _ in bezier:
                    if sec is not None and len(sec['shape']) == 6:
                        last_shape[name] = sec['shape']
            for i, r in enumerate(row['r']):
                s_i = 2*np.pi*r/N_B
                a_in, a_out = ang_in[i], ang_out[i]
                entry = dict(r=r, N_B=N_B, chord=chord, R_TE=t_TE/2, beta_in=np.degrees(a_in),
                             beta_out_flow=np.degrees(a_out), M_out=M_out[i],
                             t_max_c_stress=t_max_c, section=None, error=None)
                if profile == 'bezier':
                    sec, entry_geo, entry['error'] = bezier[i]
                    entry.update(entry_geo)
                    if sec is not None:
                        entry['section'] = mirror(sec) if entry['mirrored'] else sec
                        n_infl += sec['ps_inflection'] or sec['ss_inflection']
                    sections.append(entry)
                    continue
                try:
                    sec, entry_geo = self._section_o_zeta(name, r, N_B, chord, t_max_c, a_in, a_out,
                                                          M_out[i], t_TE, n_points)
                    entry.update(entry_geo)
                    entry['section'] = mirror(sec) if entry['mirrored'] else sec
                    if sec['ps_inflection']:
                        n_infl += 1
                except Exception as e:
                    entry['error'] = f"{type(e).__name__}: {e}"
                sections.append(entry)
            geo['stages'][row['stage']][name] = sections

        if n_infl and profile == 'bezier':
            warnings.warn(f"compute_blade_geometry: {n_infl} Bezier sections with an inflection of the suction "
                          "side or more than one concave zone on the pressure side")
        elif n_infl:   # 2026-12-22: Pritchard's PS inflection check (listing), one warning per call
            warnings.warn(f"compute_blade_geometry: {n_infl} blade sections with a "
                          "pressure-surface inflection (circle + cubics LE; starting "
                          "geometry, not optimised)")

        def stack_row(entries):
            ok = [e for e in entries if e['section'] is not None]
            return stack_sections([e['section'] for e in ok], [e['r'] for e in ok], stack) if ok else []
        for g in geo['stages']:
            g['S_3D'] = stack_row(g['S'])
            g['R_3D'] = stack_row(g['R'])
        geo['deswirl_3D'] = stack_row(geo['deswirl'])
        self.blade_geometry = geo
        return geo

    # ---------------- plots ----------------------------------------------------------------------------------------

    def plot_spanwise(self, stage_index=0, fontsize=12):
        """Spanwise angles, meridional velocity and Mach numbers of a stage (after compute_spanwise)."""
        rows = [r for r in getattr(self, 'spanwise', None) or self.compute_spanwise() if r['stage'] == stage_index]
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        for row in rows:
            name = f"{row['row']}{row['stage'] + 1}"
            key = 'beta' if row['row'] == 'R' else 'alpha'
            for side, ls in (('inlet', '--'), ('outlet', '-')):
                T = row[side]
                axes[0].plot(np.degrees(T[key]), T['r']*1e3, ls, label=f"{name} {side}")
                axes[1].plot(T['vm'], T['r']*1e3, ls, label=f"{name} {side}")
                if 'M' in T:
                    axes[2].plot(T['M'], T['r']*1e3, ls, label=f"{name} {side}")
        for ax, xl in zip(axes, ("flow angle [deg] (stator alpha, rotor beta)", "vm [m/s]", "Mach [-]")):
            ax.set_xlabel(xl, fontsize=fontsize)
            ax.set_ylabel("r [mm]", fontsize=fontsize)
            ax.grid(True)
            ax.legend(fontsize=fontsize - 3)
        plt.tight_layout()
        plt.show()
        return fig

    def plot_blade_sections(self, stage_index=0, fontsize=12):
        """Sections of the stator and rotor of a stage and of the de-swirl stator on their cylinders (x axial,
        y tangential), hub to tip, after compute_blade_geometry."""
        geo = getattr(self, 'blade_geometry', None)
        if geo is None:
            raise RuntimeError("call compute_blade_geometry() first")
        rows = [('Stator ' + str(stage_index + 1), geo['stages'][stage_index]['S']),
                ('Rotor ' + str(stage_index + 1), geo['stages'][stage_index]['R']),
                ('De-swirl stator', geo['deswirl'])]
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        for ax, (title, entries) in zip(axes, rows):
            for k, e in enumerate(entries):
                if e['section'] is None:
                    continue
                for side in ('ss', 'ps'):
                    x, y = e['section'][side]
                    ax.plot(np.asarray(x)*1e3, np.asarray(y)*1e3, lw=1,
                            color=plt.cm.viridis(k/max(len(entries) - 1, 1)),
                            label=f"r = {e['r']*1e3:.1f} mm" if side == 'ss' else None)
            if any(e['section'] is not None for e in entries):
                ax.legend(fontsize=fontsize - 3)
            ax.set_title(title + f" ({sum(e['section'] is not None for e in entries)}/{len(entries)} sections)",
                         fontsize=fontsize)
            ax.set_xlabel("x [mm]", fontsize=fontsize)
            ax.set_ylabel("r theta [mm]", fontsize=fontsize)
            ax.axis('equal')
            ax.grid(True)
        plt.tight_layout()
        plt.show()
        return fig


if __name__ == "__main__":

    # Examples of the 1D model (axial_ML_design.py), same inputs and
    # parameters, + the parameters of the radial equilibrium and of the blade sections (below)
    case_study = "Salah_Case"   # 'TCO2_ORC' or 'Salah_Case' (Cuerva, Zorlu removed 2026-12-22)

    if case_study not in ('TCO2_ORC', 'Salah_Case'):
        raise ValueError(f"unknown case_study {case_study}")

    if case_study == 'TCO2_ORC':

        Turb = AxialTurbineISREDesign('CO2')

        Turb.set_inputs(
            mdot = 318.437021666738, # kg/s
            W_dot = 15*1e6, # W : first guess, the work is iterated on p_ex
            p0_su = 15309670.5, # Pa
            T0_su = 406.4, # K
            p_ex = 5220928, # Pa
            )

        Turb.set_parameters(
            Zweifel = 0.8, # [-]
            AR_min = 0.8, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.6, # [-]
            Re_bounds = [1*1e6,8*1e6], # [-]
            psi_bounds = [0.5,2.5], # [-]
            phi_bounds = [0.4,1], # [-]
            R_bounds = [0.45,0.55], # [-]
            M_1st_bounds = [0.4, 0.5], # [-]
            r_m_bounds = [0.1, 0.6], # [m]
            damping = 0.2, # [-]
            p_rel_tol = 0.01, # [-]
            delta_tip = 0.4*1e-3, # [m] : tip clearance
            N_lw = 0, # [-] : Number of lashing wires
            D_lw = 0, # [m] : Diameter of lashing wires
            e_blade = 0.002*1e-3, # [m] : blade roughness
            t_TE_o = 0.05, # [-] : trailing edge to throat opening ratio
            t_TE_min = 5*1e-4, # [m]
            )

    elif case_study == 'Salah_Case':

        Turb = AxialTurbineISREDesign('CO2')

        Turb.set_inputs(
            mdot = 655.18, # kg/s
            W_dot = 100*1e6, # W : first guess, the work is iterated on p_ex
            p0_su = 250*1e5, # Pa
            T0_su = 923, # K
            p_ex = 100*1e5, # Pa
            )
        
        Turb.set_parameters(
            Zweifel = 0.8, # [-]
            AR_min = 0.8, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.5, # [-]
            Re_bounds = [1*1e6,1e7], # [-]
            psi_bounds = [1,2.5], # [-]
            phi_bounds = [0.4,1], # [-]
            R_bounds = [0.45,0.55], # [-]
            r_m_bounds = [0.15, 0.6], # [m]
            M_1st_bounds = [0.4,0.7], # [-]
            damping = 0.2, # [-]
            delta_tip = 0.4*1e-3, # [m] : tip clearance
            N_lw = 0, # [-] : Number of lashing wires
            D_lw = 0, # [m] : Diameter of lashing wires
            e_blade = 0.002*1e-3, # [m] : blade roughness
            t_TE_o = 0.05, # [-] : trailing edge to throat opening ratio
            t_TE_min = 5*1e-4, # [m]
            )

    # Radial equilibrium and blade sections (all cases)
    Turb.set_parameters(
        n_span = 10, # [-] : radii from hub to tip (feasibility check and blade sections)
        R_hub_min = 0.0, # [-] : smallest rotor hub reaction
        # Blade sections, 2026-12-23: 'bezier' (stagger solved for the throat, unguided turning = result)
        # or 'pritchard' (then also blade_wedge_in = 20.0 deg, inlet HALF wedge). LE radius = design
        # choice (no source value)
        blade_profile = 'bezier',
        blade_bezier_shape = 'fit', # 'fit' (default), 'fixed' (faster) or 6 / 10 numbers
        blade_LE_tmax = 0.4, # [-] : R_LE / t_max
        # De-swirl stator: 'auto' = RM L51G31 if inside its data, else Lieblein (NASA SP-36) for the whole row
        deswirl_method = 'auto',
        deswirl_D_max = 0.7, # [-] : rejection above (warning above deswirl_D_warn = 0.62, NASA SP-36 p. 211)
        )

    Turb.design()

    print(f"eta_is : {Turb.eta_is}")
    print(f"smallest rotor hub reaction : {Turb.sre_R_hub:.3f}, largest Mach on the span : {Turb.sre_M_max:.3f}")

    Turb.compute_blade_geometry()
    for row in Turb.spanwise:
        print(f"{row['row']} stage {row['stage'] + 1}: outlet mass flow of the vortex law / mdot = {row['mdot_ratio']:.4f}")
        
    dsw = Turb.blade_geometry['deswirl']
    print(f"de-swirl stator ({Turb.blade_geometry['deswirl_method']}): "
          f"{sum(e['section'] is not None for e in dsw)}/{len(dsw)} sections, inlet angle "
          f"{min(e['beta_in'] for e in dsw):.1f} to {max(e['beta_in'] for e in dsw):.1f} deg")

    Turb.plot_geometry()
    Turb.plot_n_blade()
    Turb.plot_spanwise(0)
    Turb.plot_blade_sections(0)
