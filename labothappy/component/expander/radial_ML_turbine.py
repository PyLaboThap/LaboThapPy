# -*- coding: utf-8 -*-
"""
Created on Thu Aug 21 13:31:47 2025

@author: Basile
"""

from labothappy.component.base_component import BaseComponent
from labothappy.component.expander.axial_ML_turbine import InletStateMap
from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.work_connector import WorkConnector
from labothappy.correlations.turbomachinery.loss_models.radial_turbine_losses import nozzle_losses, rotor_losses

from joblib import Parallel, delayed
from scipy.optimize import brentq

import CoolProp.CoolProp as CP
import numpy as np
import pandas as pd

#%%

class TurbineChokedError(ValueError):
    """Blade row ('stator' / 'rotor') that cannot pass the mass flow. cause: 'sonic', or 'two-phase' when the outlet of
    the row reaches the two-phase region (no speed of sound: limit of the model, not a real choking)."""

    def __init__(self, row, m_dot, cause):
        self.row, self.m_dot, self.cause = row, m_dot, cause
        super().__init__(f"{row}: {cause} limit, cannot pass {m_dot:.4g} kg/s")

#%%

class RadialTurbineMeanLine(BaseComponent): 
    """
    Off-design mean line of a radial turbine, solved row by row or read on a map.
    Stations: 1 volute inlet, 2 stator inlet, 3 stator outlet, 4 rotor inlet, 5 rotor outlet.
    P_su, T_su: TOTAL inlet state. P_ex: STATIC outlet pressure. N_rot in rpm.

    Parameters (same names as AxialTurbineMeanLine):
      mode       : 'M_N' m_dot and N_rot given, P_ex computed (default)
                   'P_N' P_ex and N_rot given, m_dot computed
                   'P_M' P_ex and m_dot given, N_rot computed (map only)
      solve_type : 'map' = read on the map (see generate_map, load_map), else the rows are solved
      choking    : 'limit' (default) a choked turbine passes its largest mass flow: m_dot is reduced to it (M_N), or the
                   expansion from the choking pressure down to P_ex gives no work (P_N)
                   'error' TurbineChokedError
      A_volute [m2], volute_Ks [-] : inlet area and loss coefficient of the volute (optional: no loss without them)

    Results: W_dot, eta_is (total-to-static), eta_is_tt, P_ex_calc, h_ex, and the connectors ex and W.
    When limited: flow_limit ('sonic' / 'two-phase', else ''), choked, choked_row, m_dot_requested (M_N), P_ex_choke.
    map_outside: variables outside the range of the map.
    """

    def __init__(self, fluid):
        
        super().__init__()
        self.fluid = fluid

        self.su = MassConnector(fluid)
        self.ex = MassConnector(fluid)
        self.W  = WorkConnector()

        # Tables: 100 times faster than HEOS. They give a (wrong) speed of sound in two-phase: see sound_speed
        self.AS = CP.AbstractState('BICUBIC&HEOS', fluid)

        self.map_interpolator = None
        self._reset_choking()

        self.total_states = {pos: {key: np.nan for key in ('H', 'S', 'P', 'D', 'A', 'V')} for pos in range(1, 5 + 1)}
        self.static_states = {pos: {key: np.nan for key in ('H', 'S', 'P', 'D', 'A', 'V')} for pos in range(1, 5 + 1)}
        
        self.losses = {}
        self.Vel_Tri_S = {}
        self.Vel_Tri_R = {}

    #%% Inputs and parameters

    def get_required_inputs(self):
        return ['P_su', 'T_su', 'fluid'] + {'M_N': ['m_dot', 'N_rot'], 'P_N': ['P_ex', 'N_rot'],
                                            'P_M': ['m_dot', 'P_ex']}[self._mode()]

    def get_required_parameters(self):
        if self.params.get('solve_type') == 'map':
            return []
        return ['n_blades_S', 'xhi2', 'r2', 'b2', 'o_S', 'pitch_S', 'r_th', 'chord_S', 'r3', 'b3',               # stator
                'n_blades_R', 'r4', 'b4', 't4', 'r5', 'r5h', 'r5t', 't5h', 't5t', 'xhi5', 'b5',                  # rotor
                'Lz', 'cl_a', 'cl_r']

    def _mode(self):
        mode = self.params.get('mode', 'M_N')
        if mode not in ('M_N', 'P_N', 'P_M'):
            raise ValueError(f"mode must be 'M_N', 'P_N' or 'P_M'; got {mode!r}")
        return mode

    def _reset_choking(self):
        self.choked, self.choked_row, self.flow_limit = False, '', ''
        self.m_dot_requested = self.P_ex_choke = np.nan
        self.map_outside = []

    def _set_choking(self, row, cause, P_ex_choke):
        if self.params.get('choking', 'limit') == 'error':
            raise TurbineChokedError(row, self.inputs['m_dot'], cause)
        self.flow_limit, self.choked, self.choked_row = cause, cause == 'sonic', row
        self.P_ex_choke = P_ex_choke

    #%% Fluid states

    def update_AS(self, CP_INPUTS, input_1, input_2):
        """AS.update, with (h, s) added to the tables: Newton on ln(p) along the isentrope (dh = dp/rho)."""
        if CP_INPUTS != CP.HmassSmass_INPUTS:
            self.AS.update(CP_INPUTS, input_1, input_2)
            return
        
        h, s, p = input_1, input_2, self._p_guess
        for _ in range(20):
            self.AS.update(CP.PSmass_INPUTS, p, s)
            step = self.AS.rhomass()*(h - self.AS.hmass())/p
            if abs(step) < 1e-9:
                break
            p *= np.exp(min(max(step, -1), 1))
        if not abs(step) < 2e-3:           # in between: small jump of h in the tables at the saturation line, accepted
            raise ValueError(f"no state found at h = {h:.6g} J/kg, s = {s:.6g} J/kg/K")
        self._p_guess = p

    def sound_speed(self):
        if self.AS.phase() == CP.iphase_twophase:
            raise ValueError("two-phase: speed of sound not defined")
        return self.AS.speed_sound()

    def _write_state(self, target_dict, position):
        d = target_dict[position]
        d['H'] = self.AS.hmass()
        d['S'] = self.AS.smass()
        d['P'] = self.AS.p()
        d['D'] = self.AS.rhomass()
        try:
            d['A'] = self.sound_speed()
        except Exception:
            d['A'] = -1.0
        d['V'] = self.AS.viscosity()

    def update_total_AS(self, CP_INPUTS, input_1, input_2, position):
        self.update_AS(CP_INPUTS, input_1, input_2)
        self._write_state(self.total_states, position)

    def update_static_AS(self, CP_INPUTS, input_1, input_2, position):
        self.update_AS(CP_INPUTS, input_1, input_2)
        self._write_state(self.static_states, position)
    
    #%% Solving Functions

    def sonic_velocity(self, update, row):
        """Velocity [m/s] of the sonic state of an expansion: update(v) sets AS at the velocity v. The first two-phase
        state also ends the search. Returns the velocity and the cause. AS is left there."""
        try:
            update(0)
            a0 = self.sound_speed()
        except ValueError:                  # two-phase before any acceleration, or loss larger than the possible expansion
            raise TurbineChokedError(row, self.inputs['m_dot'], 'two-phase')
        
        def error(v):
            try:
                update(v)
                return v - self.sound_speed()
            except ValueError:              # two-phase: speed of sound not defined, already past M = 1
                return v
            
        v_crit = max(brentq(error, 0, a0, xtol=1e-6) - 2e-6, 0)      # just below the limit: the state exists
        cause  = 'two-phase' if error(v_crit + 1e-5) > 0.01*v_crit else 'sonic'
        update(v_crit)
        return v_crit, cause

    def solve_loss(self, loss, row):
        """Solves Dh = loss(Dh) [J/kg] with the secant method from Dh = 0. The loss grows faster and faster with Dh: the
        solution is reached from below, and there is none when the row cannot pass the mass flow with its losses."""
        Dh_old, f_old = 0, loss(0)
        Dh = f_old
        for _ in range(50):
            f     = loss(Dh) - Dh
            slope = (f - f_old)/(Dh - Dh_old)
            if slope >= 0:
                break
            if abs(f/slope) < 1e-7*Dh:
                return Dh
            Dh_old, f_old = Dh, f
            Dh = Dh - f/slope
        raise TurbineChokedError(row, self.inputs['m_dot'], 'sonic')

    def volute_loss(self):
        """Total pressure loss of the volute [Pa]: Ks (p01 - p_i), p_i = static pressure in the fixed inlet section."""
        
        if self.params.get('A_volute', 0) == 0 or self.params.get('volute_Ks', 0) == 0:
            return 0 
        else:
            h01, s01, p01 = (self.total_states[1][k] for k in ('H', 'S', 'P'))
            G = self.inputs['m_dot']/self.params['A_volute']      # [kg/s/m2]
        
            def error(V):
                self.update_AS(CP.HmassSmass_INPUTS, h01 - V**2/2, s01)
                return self.AS.rhomass()*V - G
        
            self.update_AS(CP.HmassSmass_INPUTS, h01, s01)
            V = brentq(error, 0, 2*G/self.AS.rhomass())
            self.update_AS(CP.HmassSmass_INPUTS, h01 - V**2/2, s01)
            return self.params['volute_Ks']*(p01 - self.AS.p())
        
    def solve_stator(self):
        
        p = self.params
        m = self.inputs['m_dot']
        
        self.n_blades_S = n_S = p['n_blades_S']
        A_th     = n_S*p['o_S']*p['b3']
        alpha_th = np.arccos(p['o_S']/p['pitch_S'])
        
        # Flow areas without blade blockage, as Aqel 2023 (PhD thesis, Brunel) eq. 5.69 (inlet) and 5.54 (outlet) and the
        # sizing model (2026-12-24; was b (2 pi r - n_S t/cos(angle)): about 16 % blockage at the outlet, P_ex +2 to 4 %
        # and W -1 to 3 % against the sizing at its design point). Blockage only in the rotor, as Aqel.
        self.A2 = A2 = 2*np.pi*p['r2']*p['b2']
        self.A3 = A3 = 2*np.pi*p['r3']*p['b3']

        """
        1 -> 2 : Volute
        """
        
        rho1 = self.static_states[1]['D']
        
        "Total State"
        self.losses['DP0_S_volute'] = DP0_volute = self.volute_loss()
        p02 = self.total_states[1]['P'] - DP0_volute
        h02 = self.total_states[1]["H"]

        self.update_total_AS(CP.HmassP_INPUTS, h02, p02, 2)
        
        s02 = self.total_states[2]["S"]
        rho02 = self.total_states[2]["D"]

        "Static State"
        A_volute = p.get('A_volute', 0)
        if A_volute == 0:
            alpha2 = p['xhi2']
        else:                                   # free vortex in the volute, r vu = K
            R_volute = np.sqrt(A_volute/np.pi)
            rc  = p['r2'] + R_volute
            K   = m/(2*np.pi*rho1*(rc - np.sqrt(rc**2 - R_volute**2)))

        def rho2_system(rho2):
            self.Vel_Tri_S['vm2'] = vm2 = m/(A2*rho2)
            
            if A_volute == 0:
                self.Vel_Tri_S['vu2'] = vu2 = vm2*np.tan(alpha2)
            else:
                self.Vel_Tri_S['vu2'] = vu2 = K/p['r2']
            
            self.Vel_Tri_S['v2'] = np.sqrt(vu2**2 + vm2**2)

            self.update_AS(CP.HmassSmass_INPUTS, h02 - (vm2**2 + vu2**2)/2, s02)
            return self.AS.rhomass() - rho2
        
        # Solve for rho2
        brentq(rho2_system, 0.5*rho02, rho02)
        h2 = h02 - self.Vel_Tri_S['v2']**2 / 2
        
        self.update_static_AS(CP.HmassSmass_INPUTS, h2, s02, 2)
        self.Vel_Tri_S['alpha2'] = np.arctan2(self.Vel_Tri_S['vu2'], self.Vel_Tri_S['vm2'])

        """
        2 -> 3 : Stator Blade
        """
        
        def system_stator(Dh): # Mass balance
            h03 = h02    
            h03_is = h03 - Dh
            
            # Find p03 with loss definition and isentropic definition
            self.update_AS(CP.HmassSmass_INPUTS, h03_is, s02)
            p03 = self.AS.p()
            
            # s3
            self.update_total_AS(CP.HmassP_INPUTS, h03, p03, 3)
            s3 = self.total_states[3]['S']
            
            "Find critical velocity for choking assessment"
            def update_throat(v):
                self.update_AS(CP.HmassSmass_INPUTS, h02 - v**2/2, s3)
                
            v_crit, cause = self.sonic_velocity(update_throat, 'stator')
            
            if m > self.AS.rhomass()*A_th*v_crit:
                raise TurbineChokedError('stator', m, cause)

            "Find throat velocity"
            def find_v_th(v_th):
                update_throat(v_th)
                return m - self.AS.rhomass()*A_th*v_th
            
            v_th = brentq(find_v_th, 0, v_crit, xtol=1e-6)

            "Stator Static Outlet"       
            
            def find_rho3(rho3):
                self.Vel_Tri_S['vm3'] = vm3 = m/(A3*rho3)
                self.Vel_Tri_S['v3'] = v3 = np.sqrt(vm3**2 + vu3**2)
                self.update_AS(CP.HmassSmass_INPUTS, h03 - v3**2/2, s3)
                return rho3 - self.AS.rhomass()
            
            vu_th = v_th*np.sin(alpha_th)
            self.Vel_Tri_S['vu3'] = vu3 = vu_th*p['r_th']/p['r3'] # Angular momentum conservation
            
            self.update_AS(CP.HmassSmass_INPUTS, h03-vu3**2 / 2, s3) # Limit case where vm3 = 0
            rho3_max = self.AS.rhomass()
            
            rho3 = brentq(find_rho3, 0.5*rho3_max, rho3_max, xtol=1e-6)
            h3 = h03-self.Vel_Tri_S['v3']**2 / 2
            self.update_static_AS(CP.HmassSmass_INPUTS, h3, s3, 3)
            
            self.Vel_Tri_S['alpha3'] = alpha3 = np.arctan2(self.Vel_Tri_S['vu3'], self.Vel_Tri_S['vm3'])

            "Recompute Losses"          
            mu3 = self.static_states[3]['V']
            self.Re_3 = Re_3 = rho3*self.Vel_Tri_S['v3']*p['b3']/mu3 # Reynolds number
            self.losses['Dh_nozzle'] = Dh_new = nozzle_losses(self.Vel_Tri_S['v3'], Re_3, alpha3, p['pitch_S'], p['chord_S'], p['b3'])

            return Dh_new
        
        self.solve_loss(system_stator, 'stator')
    
    def solve_rotor(self):
        """
        3 -> 4 : Gap between stator and rotor
        """
        p = self.params
        m = self.inputs['m_dot']
        self.n_blades_R = n_R = p['n_blades_R']

        # Adiabatic and loss-free gap: total state conserved
        self.total_states[4] = self.total_states[3].copy()
        h04, s4 = self.total_states[4]['H'], self.total_states[4]['S']
    
        "Angular momentum conservation"
        self.Vel_Tri_R['vu4'] = vu4 = self.Vel_Tri_S['vu3']*p['r3']/p['r4']
    
        # Inlet flow area, with blade blockage (same definition as designRotor)
        A4 = p['b4']*(2*np.pi*p['r4'] - n_R*p['t4'])
    
        def find_rho4(rho4):
            "Mass conservation"
            self.Vel_Tri_R['vm4'] = vm4 = m/(rho4*A4)
    
            "Energy conservation"
            self.Vel_Tri_R['v4'] = v4 = np.sqrt(vu4**2 + vm4**2)
            self.update_static_AS(CP.HmassSmass_INPUTS, h04 - v4**2/2, s4, 4)
    
            return self.static_states[4]['D']
    
        # Fixed point iteration on rho4
        rho4 = self.static_states[3]['D']
        for _ in range(100):
            rho4_new = find_rho4(rho4)
            converged = abs(rho4_new - rho4) < 1e-6*rho4_new
            rho4 = rho4_new
            if converged:
                break
        else:
            raise RuntimeError("rotor inlet: rho4 not converged")
    
        vm4, v4 = self.Vel_Tri_R['vm4'], self.Vel_Tri_R['v4']
        self.Vel_Tri_R['alpha4'] = alpha4 = np.arctan2(vu4, vm4)
    
        omega = self.inputs['N_rot']*2*np.pi/60  # rad/s
        self.Vel_Tri_R['u4'] = u4 = omega*p['r4']
    
        self.Vel_Tri_R['wu4'] = wu4 = vu4 - u4
        self.Vel_Tri_R['w4'] = w4 = np.sqrt(wu4**2 + vm4**2)
        self.Vel_Tri_R['beta4'] = beta4 = np.arctan2(wu4, vm4)
    
        self.M4 = v4/self.static_states[4]['A']
        self.M4_rel = w4/self.static_states[4]['A']
    
        """
        4 -> 5 : Rotor Blade
        """
        r5, r5h, r5t = p['r5'], p['r5h'], p['r5t']
        beta5 = p['xhi5']  # flow follows the blade (no deviation), < 0
        self.Vel_Tri_R['u5'] = u5 = omega*r5
    
        # Outlet flow area, with blade blockage (same definition as designRotor)
        beta_5h = np.arctan(r5h*np.tan(beta5)/r5)
        beta_5t = np.arctan(r5t*np.tan(beta5)/r5)
        teh = p['t5h']/np.cos(beta_5h)
        tet = p['t5t']/np.cos(beta_5t)
        self.A5 = A5 = np.pi*(r5t**2 - r5h**2) - n_R*(r5t - r5h)*(teh + tet)/2
    
        # Rothalpy conservation: h5 + w5**2/2 = I + u5**2/2
        I = self.static_states[4]['H'] + w4**2/2 - u4**2/2
        h05_rel = I + u5**2/2
    
        def update_outlet(w5, Dh):
            "Set self.AS to static state 5, return h5, p5"
            h5 = h05_rel - w5**2/2
            self.update_AS(CP.HmassSmass_INPUTS, h5 - Dh, s4)  # isentropic state, same p5
            p5 = self.AS.p()
            self.update_AS(CP.HmassP_INPUTS, h5, p5)
            return h5, p5
    
        def mass_flow(w5, Dh):
            update_outlet(w5, Dh)
            return self.AS.rhomass()*A5*w5*np.cos(beta5)
    
        def system_rotor(Dh):
            "Mass conservation for a given loss, subsonic solution"
            w_crit, cause = self.sonic_velocity(lambda w: update_outlet(w, Dh), 'rotor')
    
            if m > mass_flow(w_crit, Dh):
                raise TurbineChokedError('rotor', m, cause)
    
            self.Vel_Tri_R['w5'] = w5 = brentq(lambda w: m - mass_flow(w, Dh), 0, w_crit, xtol=1e-6)
            self.Vel_Tri_R['vm5'] = vm5 = w5*np.cos(beta5)
    
            "Recompute Losses"
            update_outlet(w5, Dh)
            gamma5 = self.AS.cpmass()/self.AS.cvmass()
            self.M5_rel = M5_rel = w5/self.AS.speed_sound()
    
            self.rotor_losses = rotor_losses(alpha4, beta4, beta5, p['b4'], p['b5'], p['cl_a'], p['cl_r'],
                                             gamma5, p['Lz'], M5_rel, n_R, p['r4'], r5, r5h, r5t, p['t5t'],
                                             u4, vm4, vm5, w4, w5)
            return self.rotor_losses['Dh_tot']
    
        Dh = self.solve_loss(system_rotor, 'rotor')
        w5, vm5 = self.Vel_Tri_R['w5'], self.Vel_Tri_R['vm5']
        h5, p5 = update_outlet(w5, Dh)
    
        # Outlet velocity triangle
        self.Vel_Tri_R['beta5'] = beta5
        self.Vel_Tri_R['wu5'] = wu5 = w5*np.sin(beta5)
        self.Vel_Tri_R['vu5'] = vu5 = wu5 + u5
        self.Vel_Tri_R['v5'] = v5 = np.sqrt(vu5**2 + vm5**2)
        self.Vel_Tri_R['alpha5'] = np.arctan2(vu5, vm5)
    
        # Outlet states
        self.update_static_AS(CP.HmassP_INPUTS, h5, p5, 5)
        h05 = h5 + v5**2/2
        self.update_total_AS(CP.HmassSmass_INPUTS, h05, self.static_states[5]['S'], 5)
        self.M5 = v5/self.static_states[5]['A']
    
        self.eta_blade_rotor = (h04 - h5)/(h04 - (h5 - Dh))
    
    #%% Solving use

    def solve_rows(self, m_dot):
        """All the rows at m_dot [kg/s]. Returns the outlet static pressure [Pa]."""
        self.inputs['m_dot'] = m_dot
        self._p_guess = self.su.p
        
        self.update_total_AS(CP.HmassP_INPUTS, self.su.h, self.su.p, 1)
        self.static_states[1] = self.total_states[1].copy()      # velocity neglected at the volute inlet
        
        self.solve_stator()
        self.solve_rotor()
        return self.static_states[5]['P']

    def solve_mass_flow(self, P_ex):
        """
        Mass flow [kg/s] that gives P_ex [Pa] (P_ex decreases with the mass flow), or the largest mass flow of the turbine
        when P_ex is below the choking pressure (P_ex = 0: always). The rows are left solved at this mass flow.
        Returns the TurbineChokedError when limited, else None.
        """
        # Bisection between lo (outlet pressure above P_ex) and hi (choked, or below P_ex)
        self.AS.update(CP.HmassP_INPUTS, self.su.h, self.su.p)
        m_sonic = self.AS.rhomass()*self.sound_speed()*self.params['n_blades_S']*self.params['o_S']*self.params['b3']
        lo, hi  = 0, m_sonic
        choked, hi_solved = None, False
        while hi - lo > 1e-6*hi and hi > 0.01*m_sonic:
            m = (lo + hi)/2
            try:
                above = self.solve_rows(m) > P_ex
            except TurbineChokedError as error:
                hi, choked = m, error
                continue
            if above:
                lo = m
            else:
                hi, hi_solved = m, True
            if lo > 0 and hi_solved:                              # both ends solved: faster search
                self.solve_rows(brentq(lambda x: self.solve_rows(x)/P_ex - 1, lo, hi, rtol=1e-8))
                return None
        if lo == 0:
            raise ValueError(f"no mass flow gives P_ex = {P_ex/1e5:.2f} bar at {self.inputs['N_rot']:.0f} rpm")
        self.solve_rows(lo)
        return choked

    def solve(self):
        
        self.solved = False
        self._reset_choking()
        
        if not (self.check_calculable() and self.check_parametrized()):
            return
        
        if self.params.get('solve_type') == 'map':
            self.solve_from_map()
            return
        
        mode, P_ex, limit = self._mode(), None, None
        if mode == 'P_M':
            raise ValueError("mode 'P_M' (N_rot computed) needs a map: solve_type = 'map'")
        
        elif mode == 'P_N':
            P_ex  = self.inputs['P_ex']
            limit = self.solve_mass_flow(P_ex)
            
        else:
            m_dot = self.inputs['m_dot']
            try:
                self.solve_rows(m_dot)
            except TurbineChokedError:
                if self.params.get('choking', 'limit') == 'error':
                    raise
                limit = self.solve_mass_flow(0)
                self.m_dot_requested = m_dot
        
        p5, p05 = self.static_states[5]['P'], self.total_states[5]['P']
        if limit is not None:
            self._set_choking(limit.row, limit.cause, p5)
            if mode == 'P_N':
                p05 = None                                        # expansion without work after the rotor
        if mode == 'M_N':
            P_ex = p5
        
        self.set_results(self.inputs['m_dot'], self.total_states[5]['H'], P_ex, p05)

    def set_results(self, m_dot, h_ex, P_ex, p0_ex=None):
        """Performance and connectors. h_ex: TOTAL outlet enthalpy [J/kg] (the exit kinetic energy is not work), P_ex: static
        outlet pressure [Pa], p0_ex: total one [Pa], for eta_is_tt."""
        def Dh_is(p):
            self.AS.update(CP.PSmass_INPUTS, p, self.su.s)
            return self.su.h - self.AS.hmass()
        
        self.inputs['m_dot'] = m_dot
        self.h_ex, self.P_ex_calc = h_ex, P_ex
        self.Dh0       = self.su.h - h_ex
        self.W_dot     = m_dot*self.Dh0
        self.eta_is    = self.Dh0/Dh_is(P_ex)
        self.eta_is_tt = self.Dh0/Dh_is(p0_ex) if p0_ex else np.nan
        
        self.update_connectors()
        self.solved = True

    def update_connectors(self):
        
        self.su.set_m_dot(self.inputs['m_dot'])
        
        self.ex.reset()
        self.ex.set_fluid(self.su.fluid)
        self.ex.set_p(self.P_ex_calc)
        self.ex.set_h(self.h_ex)
        self.ex.set_m_dot(self.inputs['m_dot'])
        
        self.W.set_W_dot(self.W_dot)
        self.W.set_N_rot(self.inputs['N_rot'])

    #%% Performance map

    def generate_map(self, N_grid, P_su_levels=None, T_su_levels=None, n_points=15, m_min=0.3, n_jobs=-1):
        """
        Map of the turbine, loaded in the component and returned (DataFrame). One speed line per speed of N_grid [rpm] and
        inlet state (P_su_levels [Pa] x T_su_levels [K], default: present inlet state): n_points mass flows from m_min
        times the largest one to the largest one, closer to each other near choking.
        To save it: df.to_parquet(path), then load_map(path).
        """
        P_su_levels = [self.su.p] if P_su_levels is None else P_su_levels
        T_su_levels = [self.su.T] if T_su_levels is None else T_su_levels
        
        lines = Parallel(n_jobs=n_jobs)(delayed(_map_line)(self.fluid, self.params, P, T, N, n_points, m_min)
                                        for P in P_su_levels for T in T_su_levels for N in N_grid)
        df = pd.DataFrame([point for line in lines for point in line])
        self.load_map(df)
        return df

    def load_map(self, df):
        """df: DataFrame of generate_map, or path of its parquet file."""
        if not isinstance(df, pd.DataFrame):
            df = pd.read_parquet(df)
        self.map_interpolator = InletStateMap(df)

    def solve_from_map(self):
        """Same results as solve, read on the map: m_dot and eta_is at (P_su, T_su, N_rot, x), x = 1 - P_ex/P_su."""
        Map, P, T, mode = self.map_interpolator, self.su.p, self.su.T, self._mode()
        if Map is None:
            raise ValueError("no map: call generate_map or load_map first")
        
        # Inlet state outside the map: nearest level, mass flow scaled with rho*a of the inlet
        self.map_outside = Map.outside(P, T)
        scale = 1
        if self.map_outside:
            self.AS.update(CP.PT_INPUTS, P, T)
            scale = self.AS.rhomass()*self.sound_speed()
            self.AS.update(CP.PT_INPUTS, np.clip(P, Map.P[0], Map.P[-1]), np.clip(T, Map.T[0], Map.T[-1]))
            scale = scale/(self.AS.rhomass()*self.sound_speed())
            
        def flow(N, x):
            return scale*float(Map.read(P, T, N, x)[0])
        
        # Speed
        if mode == 'P_M':
            m, x   = self.inputs['m_dot'], 1 - self.inputs['P_ex']/P
            speeds = np.linspace(*Map.N_range(P, T), 15)
            errors = np.array([flow(N, x) - m for N in speeds])
            k      = np.nonzero(errors[:-1]*errors[1:] <= 0)[0]
            if len(k) == 0:
                raise ValueError(f"no speed of the map passes {m:.4g} kg/s at P_ex = {self.inputs['P_ex']/1e5:.2f} bar "
                                 f"({m + errors.min():.4g} to {m + errors.max():.4g} kg/s)")
            self.inputs['N_rot'] = brentq(lambda N: flow(N, x) - m, speeds[k[0]], speeds[k[0] + 1])
        N = self.inputs['N_rot']
        self.map_outside = Map.outside(P, T, N)
        
        # Expansion x, between the smallest mass flow of the map and choking
        x_min, x_max = Map.limits(P, T, N)
        if mode == 'M_N':
            m = self.inputs['m_dot']
            limited, below = m > flow(N, x_max)*(1 + 1e-9), m < flow(N, x_min)
            if limited:
                x = x_max
            elif below:
                x = x_min
            else:
                x = brentq(lambda x: flow(N, x) - m, x_min, x_max, xtol=1e-10)
        else:
            x = 1 - self.inputs['P_ex']/P
            limited, below = x > x_max, x < x_min
        if below:
            self.map_outside.append('m_dot' if mode == 'M_N' else 'P_ex')
        if limited:
            self._set_choking(*Map.limit(P, T, N), (1 - x_max)*P)
            if mode == 'M_N':
                self.m_dot_requested, m = m, flow(N, x_max)
        if mode == 'P_N':
            m = flow(N, x)
        
        # Work: none below the choking pressure
        x_work = min(x, x_max)
        eta    = float(Map.read(P, T, N, x_work)[1])
        self.AS.update(CP.PSmass_INPUTS, (1 - x_work)*P, self.su.s)
        self.set_results(m, self.su.h - eta*(self.su.h - self.AS.hmass()), (1 - x)*P)


def _map_line(fluid, params, P_su, T_su, N_rot, n_points, m_min):
    """One speed line of the map: list of points (dict), empty when the largest mass flow is not found."""
    turb = RadialTurbineMeanLine(fluid)
    turb.set_parameters(**{**params, 'mode': 'M_N', 'solve_type': 'rows', 'choking': 'limit'})
    turb.set_inputs(P_su=P_su, T_su=T_su, N_rot=N_rot)
    try:
        limit = turb.solve_mass_flow(0)
    except ValueError:
        return []
    m_max, points = turb.inputs['m_dot'], []
    
    for t in np.linspace(0, 1, n_points):
        turb.set_inputs(m_dot=m_max*(1 - (1 - m_min)*(1 - t)**2))
        try:
            turb.solve()
        except ValueError:
            continue
        if turb.W_dot <= 0 or turb.eta_is < 0.3:                  # far from the turbine operation, not used (as the axial map)
            continue
        points.append(dict(P_su=P_su, T_su=T_su, N_rot=N_rot, m_dot=turb.inputs['m_dot'], P_ex_calc=turb.P_ex_calc,
                           W_dot=turb.W_dot, eta_is=turb.eta_is, eta_is_tt=turb.eta_is_tt, converged=True,
                           choke_point=bool(t == 1), choked_row=limit.row if t == 1 else '',
                           flow_limit=limit.cause if t == 1 else ''))
    return points

#%%

if __name__ == "__main__":
    Turb_OD = RadialTurbineMeanLine('CO2')
    
    Turb_OD.set_inputs(
        m_dot = 100, # kg/s
        P_su = 140*1e5, # Pa
        T_su = 273.15 + 121, # K
        P_ex = 39.8*1e5, # Pa
        N_rot = 12596.37, # RPM
        )
    
    Turb_OD.set_parameters(
        A_volute = 0, # m2 : optional, for volute losses
        volute_Ks = 0, # Optional for volute losses
        
        # Stator Params
        n_blades_S = 19,
        xhi2 = 0.9948, # rad
        r2 = 0.2111, # m
        b2 = 0.0123, # m
        t2 = 0.0012, # m
        
        o_S = 0.011, # m
        pitch_S = 0.0588, # m
        r_th = 0.1848, # m : stator throat radius
        chord_S = 0.1147, # m
        
        r3 = 0.1779, # m 
        b3 = 0.0123, # m
        t3 = 0.0025, # m

        # Rotor Params
        n_blades_R = 16,
        r4 = 0.1752, # m
        b4 = 0.0123, # m
        t4 = 0.007, # m
        xhi4 = -0.2051, # rad
        
        r5 = 0.1034, # m
        r5h = 0.0829, # m
        r5t = 0.1204, # m
        t5h = 0.0035, # m
        t5t = 0.0018, # m
        xhi5 = -1.2023, # rad
        b5 = 0.0375, # m
        
        Lz = 0.0563, # m
        cl_a = 0.0004, # m
        cl_r = 0.0004, # m
        )
        
    def print_results(case):
        print(f"{case:18s}: m_dot = {Turb_OD.ex.m_dot:.2f} kg/s, N_rot = {Turb_OD.W.N_rot:.0f} rpm, "
              f"P_ex = {Turb_OD.ex.p/1e5:.2f} bar, W_dot = {Turb_OD.W_dot/1e6:.3f} MW, eta_is = {Turb_OD.eta_is:.4f} "
              f"{Turb_OD.flow_limit}")
    
    # m_dot and N_rot given
    Turb_OD.solve()
    print_results("Rows, M_N")
    
    # P_ex and N_rot given
    Turb_OD.set_parameters(mode = 'P_N')
    Turb_OD.set_inputs(P_ex = 39.8*1e5)
    Turb_OD.solve()
    print_results("Rows, P_N")
    
    # Map at several inlet states
    map_generation = True # about 10 s
    if map_generation:
        df_map = Turb_OD.generate_map(
            N_grid = np.linspace(0.6, 1.2, 9)*12596.37, # RPM
            P_su_levels = np.linspace(0.8, 1.2, 5)*140*1e5, # Pa
            T_su_levels = 273.15 + np.linspace(0.8, 1.2, 5)*121, # K
            )
        
        Turb_OD.set_parameters(solve_type = 'map')
        Turb_OD.solve()
        print_results("Map, P_N")


