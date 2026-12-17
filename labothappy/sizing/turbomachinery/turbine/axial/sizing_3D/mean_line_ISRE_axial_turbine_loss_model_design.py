#!/usr/bin/python3

# --- loading libraries 

from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.turbomachinery.aungier_axial_turbine import aungier_loss_model
# 2026-12-17n: blade sections (Pritchard 85-GT-219 for the turbine rows, NACA 65 / RM L51G31 for the de-swirl stator)
from labothappy.correlations.turbomachinery.blade_geometry import (pritchard_section_chord,
    pritchard_section_chord_tmax, mirror,
    edge_radius_from_blockage, naca65_design, naca65_cascade_section, stack_sections)

from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize, differential_evolution, least_squares, root
from scipy.optimize import brentq
import pyswarms as ps

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import warnings
warnings.filterwarnings("ignore")
import contextlib, io   # 2026-12-17l: silent particles during the PSO

# AbstractStates shared by all stage objects, one pair per fluid (speed-up 2026-12-15)
shared_AS_C = {}

class AxialTurbineMeanLineDesign(object):

    def __init__(self, fluid):
        # Inputs
        self.inputs = {}
        
        # Params
        self.params = {}

        # Abstract State 
        self.fluid = fluid
        self.AS = CP.AbstractState('HEOS', fluid)
        
        # Blade Dictionnary
        self.stages = []

        # Velocity Triangle Data
        self.Vel_Tri = {}
        self.Vel_Tri_Last_Stage = {}
        
        # Blade Row Efficiency
        self.eta_blade_row = None

    def reset(self):

        self.AS = CP.AbstractState('HEOS', self.fluid)
        
        # Blade Dictionnary
        self.stages = []
        
        # Velocity Triangle Data
        self.Vel_Tri = {}
        self.Vel_Tri_Last_Stage = {}
        
        # Blade Row Efficiency
        self.eta_blade_row = None
        
        return
    # ---------------- Stage Sub Class ----------------------------------------------------------------------
    
    class stage(object):
        
        def __init__(self, fluid, n_disc):
            # Define your column and index layout
            cols = ['H', 'S', 'P', 'D', 'A', 'V']
            index = [1, 2, 3]
            
            # Initialize all DataFrames with dtype=object to store arrays
            self.total_states = pd.DataFrame(columns=cols, index=index, dtype=object)
            self.static_states = pd.DataFrame(columns=cols, index=index, dtype=object)
            self.total_states_disc = pd.DataFrame(np.empty((len(index), len(cols)), dtype=object), index=index, columns=cols)
            self.static_states_disc = pd.DataFrame(np.empty((len(index), len(cols)), dtype=object), index=index, columns=cols)
            
            self.Y_vec_S_disc = [None]*n_disc
            self.Y_vec_R_disc = [None]*n_disc
            
            # Fill each cell with the correct array
            for row in self.total_states_disc.index:
                for col in self.total_states_disc.columns:
                    if n_disc == 1:
                        self.total_states_disc.at[row, col] = [0] 
                        self.static_states_disc.at[row, col] = [0] 
                    else:
                        self.total_states_disc.at[row, col] = np.zeros(n_disc) 
                        self.static_states_disc.at[row, col] = np.zeros(n_disc)  
            
            # Fluid states (speed-up 2026-12-15): tables BICUBIC&HEOS shared by all stage objects
            # for (h, p) and (p, s) inputs (~3 us instead of ~160 us with HEOS); HEOS for the other
            # inputs, the first (h, s) state and as fallback. See update_state.
            if fluid not in shared_AS_C:
                shared_AS_C[fluid] = (CP.AbstractState('HEOS', fluid),
                                      CP.AbstractState('BICUBIC&HEOS', fluid))
            self.AS_heos = shared_AS_C[fluid][0]
            self.AS_tab = shared_AS_C[fluid][1]
            self.AS = self.AS_heos
            self.p_last = None   # pressure of the last computed state [Pa] (Newton first guess)
            
            self.eta_is_R = None
            self.eta_is_S = None
            
            self.A_flow_S = None
            self.A_flow_R = None
            
            self.h_blade_S = None
            self.h_blade_R = None
            
            self.chord_S = None
            self.chord_R = None

            self.disc_chord_S = np.zeros([n_disc])
            self.disc_chord_R = np.zeros([n_disc])
            
            self.AR = None
            
            self.disc_Vel_Tri_S = {}
            self.disc_Vel_Tri_R = {}
            
            Vel_Tri_args = ['u', 'psi', 'phi', 'R', 'r', 'vu1', 'vm1', 'v1', 'wu1', 'w1', 'vu2', 'vm', 'v2', 'wu2', 'w2', 'alpha1', 'alpha2', 'beta1', 'beta2']
            
            for arg in Vel_Tri_args:
                self.disc_Vel_Tri_S[arg] = np.zeros(n_disc)
                self.disc_Vel_Tri_R[arg] = np.zeros(n_disc)

        def update_state(self, CP_INPUTS, a, b):
            """
            Compute the fluid state from the inputs (a, b) and leave it in self.AS (2026-12-15).
            (h, s) inputs: Newton on the pressure with (p, s) table inputs, since dh = dp / rho at
            constant entropy; (h, p), (p, s): tables; other inputs or any error: HEOS (exact).
            """
            # 2026-12-16: never give CoolProp a pressure <= 0 (or NaN). A failed HEOS flash with
            # p <= 0 leaves the HEOS AbstractState unable to solve some valid (h, s) and (p, s)
            # states afterwards (CoolProp; CO2 at 120-150 bar, measured in
            # tmp/numerics_2026-12-16/hs_shared_state3.py). This AbstractState is shared by all the
            # stages of the process: valid designs of the next particles failed ('Error in stages')
            # and test_stage_hs_states_match_heos failed after other tests.
            if CP_INPUTS == CP.HmassP_INPUTS:
                p_input = b
            elif CP_INPUTS == CP.PSmass_INPUTS or CP_INPUTS == CP.PT_INPUTS:
                p_input = a
            else:
                p_input = 1.0   # inputs without pressure
            if not p_input > 0:
                raise ValueError(f"pressure <= 0 or NaN given to the fluid state: {p_input}")
            try:
                if CP_INPUTS == CP.HmassSmass_INPUTS and self.p_last is not None:
                    h_target = a
                    s = b
                    p = self.p_last
                    converged = False
                    for k in range(20):
                        self.AS_tab.update(CP.PSmass_INPUTS, p, s)
                        dh = h_target - self.AS_tab.hmass()
                        if abs(dh) < 1e-3:   # [J/kg]
                            converged = True
                            break
                        p = p + self.AS_tab.rhomass()*dh
                        if not p > 0:
                            # 2026-12-16: Newton step to p <= 0: exact HEOS (h, s) state instead
                            raise ValueError("Newton on (p, s): pressure <= 0")
                    if not converged:
                        raise ValueError("Newton on (p, s) not converged")
                    self.AS = self.AS_tab
                elif CP_INPUTS == CP.HmassP_INPUTS or CP_INPUTS == CP.PSmass_INPUTS:
                    self.AS_tab.update(CP_INPUTS, a, b)
                    self.AS = self.AS_tab
                else:
                    self.AS_heos.update(CP_INPUTS, a, b)
                    self.AS = self.AS_heos
            except Exception:
                self.AS_heos.update(CP_INPUTS, a, b)
                self.AS = self.AS_heos
            self.p_last = self.AS.p()
            return

        def update_total_AS(self, CP_INPUTS, input_1, input_2, position):
            self.update_state(CP_INPUTS, input_1, input_2)
            
            self.total_states['H'][position] = self.AS.hmass()            
            self.total_states['S'][position] = self.AS.smass()            
            self.total_states['P'][position] = self.AS.p()            
            self.total_states['D'][position] = self.AS.rhomass()       
            
            try:
                self.total_states['A'][position] = self.AS.speed_sound()            
            except Exception:
                self.total_states['A'][position] = -1            
                
            self.total_states['V'][position] = self.AS.viscosity()            
            
            return
        
        def update_static_AS(self, CP_INPUTS, input_1, input_2, position):
            self.update_state(CP_INPUTS, input_1, input_2)
            
            self.static_states['H'][position] = self.AS.hmass()            
            self.static_states['S'][position] = self.AS.smass()            
            self.static_states['P'][position] = self.AS.p()            
            self.static_states['D'][position] = self.AS.rhomass()            

            try:
                self.static_states['A'][position] = self.AS.speed_sound()            
            except Exception:
                self.static_states['A'][position] = -1
    
            self.static_states['V'][position] = self.AS.viscosity()            

            return

        def update_total_AS_disc(self, CP_INPUTS, input_1, input_2, position, i):
            self.update_state(CP_INPUTS, input_1, input_2)
            
            self.total_states_disc['H'][position][i] = self.AS.hmass()            
            self.total_states_disc['S'][position][i] = self.AS.smass()            
            self.total_states_disc['P'][position][i] = self.AS.p()            
            self.total_states_disc['D'][position][i] = self.AS.rhomass()       
            
            try:
                self.total_states_disc['A'][position][i] = self.AS.speed_sound()            
            except Exception:
                self.total_states_disc['A'][position][i] = -1            
                
            self.total_states_disc['V'][position][i] = self.AS.viscosity()            
            
            return
        
        def update_static_AS_disc(self, CP_INPUTS, input_1, input_2, position, i):
            self.update_state(CP_INPUTS, input_1, input_2)
                        
            self.static_states_disc['H'][position][i] = self.AS.hmass()    
            self.static_states_disc['S'][position][i] = self.AS.smass()    
            self.static_states_disc['P'][position][i] = self.AS.p()            
            self.static_states_disc['D'][position][i] = self.AS.rhomass()            

            try:
                self.static_states_disc['A'][position][i] = self.AS.speed_sound()            
            except Exception:
                self.static_states_disc['A'][position][i] = -1
    
            self.static_states_disc['V'][position][i] = self.AS.viscosity()            

            return
    # ---------------- Data Handling ----------------------------------------------------------------------
    
    def set_inputs(self, **parameters):
        for key, value in parameters.items():
            self.inputs[key] = value
            
    def set_parameters(self, **parameters):
            for key, value in parameters.items():
                self.params[key] = value
    
    # ---------------- Result Plot Methods ----------------------------------------------------------------

    def plot_geometry(self, fontsize = 16, ticksize = 12):
        
        r_m_line = np.ones(len(self.r_tip))*self.r_m
        
        x = np.linspace(0,len(self.r_tip)-1, len(self.r_tip))
        
        labels = []
        i = 1
        
        while len(labels) < len(x):
            labels.append("S" + str(i))
            labels.append("R" + str(i))
            i += 1
        
        plt.figure()
        plt.plot(self.r_tip)
        plt.plot(self.r_hub)
        plt.plot(r_m_line)
                
        plt.axis([-0.5, len(self.r_tip)-0.5, 0, max(self.r_tip)*1.2])
        plt.legend(["$r_{tip}$", "$r_{hub}$", "$r_{m}$"])
        plt.xticks(ticks=x, labels=labels, size=ticksize)
        plt.grid()
        plt.ylabel("Length or radius [m]", fontsize= fontsize)
        plt.show()

    def plot_n_blade(self, fontsize = 16, ticksize = 12):
        n_blade_plot = np.array(self.n_blade)

        x = np.linspace(0,len(n_blade_plot)-1, len(n_blade_plot))
        
        labels = []
        i = 1
        
        while len(labels) < len(x):
            labels.append("S" + str(i))
            labels.append("R" + str(i))
            i += 1     

        plt.figure()
        plt.plot(x[::2], n_blade_plot[::2], 'o', label="Stator Blades")  # even indices
        plt.plot(x[1::2], n_blade_plot[1::2], 'o', label="Rotor Blades")  # odd indices
        plt.axis([-0.5, len(self.r_tip)-0.5, 0, max(n_blade_plot.flatten())*1.2])
        plt.xticks(ticks=x, labels=labels, size=ticksize)
        plt.legend()
        plt.grid()
        plt.ylabel("Blade number [-]", fontsize= fontsize)
        plt.show()

    def plot_radius_verif(self, fontsize = 16, ticksize = 12):
        
        x = np.linspace(0,len(self.r_ratio2)-1, len(self.r_ratio2))
        
        labels = []
        i = 1
        
        while len(labels) < len(x):
            labels.append("S" + str(i))
            labels.append("R" + str(i))
            i += 1
            
        plt.figure()
        plt.plot(self.r_ratio2)
        plt.axis([-0.5, len(self.r_ratio2)-0.5, 0, max(self.r_ratio2)*1.2])
        plt.xticks(ticks=x, labels=labels, size=ticksize)
        plt.grid()
        plt.ylabel("$\\left[ r_{ext}/r_{hub} \\right]^2$ [-]", fontsize= fontsize)
        plt.show()

        plt.figure()
        plt.plot(self.r_hub_tip)
        plt.axis([-0.5, len(self.r_hub_tip)-0.5, 0, 1])
        plt.xticks(ticks=x, labels=labels, size=ticksize)
        plt.grid()
        plt.ylabel("$\\left[ r_{hub}/r_{tip} \\right]$ [-]", fontsize= fontsize)
        plt.show()

    def plot_Mollier(self, fontsize = 16, ticksize = 12):
        # Thermo Prop
        x = np.linspace(0,len(self.r_tip)-1, len(self.r_tip))
        
        labels = []
        i = 1
        
        while len(labels) < len(x):
            labels.append("S" + str(i))
            labels.append("R" + str(i))
            i += 1
        
        x2 = np.linspace(0,len(self.r_tip), len(self.r_tip)+1)
        labels2 = ['0'] + labels
        
        p = [self.stages[0].static_states['P'][1]]
        s = [self.stages[0].static_states['S'][1]]
        h = [self.stages[0].static_states['H'][1]]
        
        for i in range(self.nStages):
            p.append(self.stages[i].static_states['P'][2])
            p.append(self.stages[i].static_states['P'][3])
        
            s.append(self.stages[i].static_states['S'][2])
            s.append(self.stages[i].static_states['S'][3])
            
            h.append(self.stages[i].static_states['H'][2])
            h.append(self.stages[i].static_states['H'][3])
        
        plt.figure()
        plt.plot(np.array(p)*1e-3)
        plt.axis([-0.5, len(self.r_tip)+0.5, 0, max(np.array(p)*1e-3)*1.2])
        plt.xticks(ticks=x2, labels=labels2, size=ticksize)
        plt.grid()
        plt.ylabel("Oulet Pressure [kPa]", fontsize= fontsize)
        plt.show()
        
        plt.figure()
        plt.plot(s, h)
        plt.plot([s[0], s[0]], [h[0], h[-1]])
        
        # Define entropy range (in J/(kg·K))
        entropy_range = np.linspace(s[0], s[-1], 100)  # Adjust range for your fluid
        
        for P in p:
            enthalpy = [PropsSI('H', 'S', s, 'P', P, self.fluid) for s in entropy_range]  # Enthalpy in kJ/kg
            entropy = entropy_range  # Entropy in kJ/(kg·K)
            plt.plot(entropy, enthalpy, color = 'grey', alpha=0.3, label=f'P = {P/1e5} bar')
        
        plt.ylabel("$Enthalpy$ [J/kg]", fontsize= fontsize)
        plt.xlabel("$Entropy$ [J/(kg x K)]", fontsize= fontsize)
        plt.legend(["real", "isentropic"])
        plt.show()

    # ---------------- Speed Profile ------------------------------------------------------------------------

    def compute_speed_profile(self, stage, blade_row_type):
        """
        Disc values of u, psi, R and phi = vm / u at the outlet of a stator ('S'), rotor ('R') or de-swirl
        stator ('D', vu = 0) row.
        T51 (2026-12-17h): simple radial equilibrium with h0 and s radially constant (NASA SP-290 vol. 1, 1972,
        ch. 3 'Velocity diagrams', eq. 3-26 and 3-29): d(vm^2)/dr = -2 (vu/r) d(r vu)/dr. The swirl law of the
        repeating stage, R(r) = 1 - a/u and psi(r) u^2 = psi u_m^2, gives vu = a + b/r at the stator outlet and
        vu = a - b/r at the rotor outlet (a = u_m (1 - R_m), b = psi u_m r_m / 2), hence, anchored at the mean
        radius (vm(r_m) = phi u_m):
            vm^2(r) = vm_m^2 - 2 [a^2 ln(r / r_m) + sign a b (1/r_m - 1/r)],  sign = +1 (S), -1 (R).
        Was: the stator law for both rows, disc 0 given the hub value, (1 - R) of disc 0 used as the hub value.
        De-swirl stator ('D', 2026-12-17i (c)): vu = 0, so a = b = 0 in this law (vm uniform if h0, s uniform).
        Non-isentropic radial equilibrium (2026-12-17i (d)): with the radial gradients of total enthalpy and
        entropy kept (NACA Report 955, Wu & Wolfenstein 1950, eq. 14b with Vr = 0:
        dh0/dr = T ds/dr + vm dvm/dr + (vu/r) d(r vu)/dr), the law above gets + 2 [F(r) - F(r_m)],
        F = integral of (dh0 - T ds) along r, from stage.RE_F_<row> (set_RE_term, outlet states of the row;
        T ds = dh - dp/rho). params['radial_equilibrium'] = 'isentropic' drops it (default 'full').
        """
        u_m = self.Vel_Tri['u']
        a = u_m*(1-self.R)
        b = self.psi*u_m*self.r_m/2
        vm_m = self.phi*u_m

        if blade_row_type == 'R':
            V, h, sign = stage.disc_Vel_Tri_R, stage.h_blade_R, -1.0
        elif blade_row_type == 'D':
            V, h, sign = stage.disc_Vel_Tri_S, stage.h_blade_S, 0.0
            a = 0.0
        else:
            V, h, sign = stage.disc_Vel_Tri_S, stage.h_blade_S, 1.0

        # (d) non-isentropic term 2 [F(r_i) - F(r_m)] (zero until set_RE_term has run for this row)
        F = getattr(stage, 'RE_F_' + blade_row_type, None)
        if F is None or self.params.get('radial_equilibrium', 'full') == 'isentropic':
            F = np.zeros(self.params['n_disc'])

        r_h = self.r_m - h/2
        for i in range(self.params['n_disc']):
            V['r'][i] = r = r_h + (i+1/2)*h/self.params['n_disc']
            V['u'][i] = u = r*u_m/self.r_m
            V['psi'][i] = self.psi*u_m**2/u**2
            V['R'][i] = 1-a/u
            vm_squared = vm_m**2 - 2*(a**2*np.log(r/self.r_m) + sign*a*b*(1/self.r_m - 1/r)) + 2*F[i]
            # T53 (2026-12-15): vm^2 <= 0 means the vortex law gives no meridional flow there
            if vm_squared <= 0:
                raise ValueError("ISRE: meridional velocity <= 0 on disc " + str(i)
                                 + " (" + blade_row_type + " row): vortex law infeasible for this design")
            V['phi'][i] = np.sqrt(vm_squared)/u

        return

    def set_RE_term(self, stage, blade_row_type, pos):
        """
        2026-12-17i (d): F(r_i) - F(r_m), F = integral of (dh0 - T ds) along r at the row outlet, from the
        outlet states of the discs computed at the PREVIOUS fixed-point iteration of the row (stored static
        states at position pos and outlet velocities vu2, vm of the disc triangles; consistent states, unlike
        the guesses x): h0 = h + (vu^2 + vm^2)/2, T ds = dh - dp/rho between neighbouring discs (Gibbs),
        trapezoidal; F(r_m) interpolated linearly. Before the first iteration (no states yet): F = 0
        (isentropic law). Must be called BEFORE the discs are updated with the guesses x.
        Stored in stage.RE_F_<row> for compute_speed_profile.
        """
        V = stage.disc_Vel_Tri_R if blade_row_type == 'R' else stage.disc_Vel_Tri_S
        h = np.asarray(stage.static_states_disc['H'][pos], dtype=float)
        p = np.asarray(stage.static_states_disc['P'][pos], dtype=float)
        rho = np.asarray(stage.static_states_disc['D'][pos], dtype=float)
        vu = np.asarray(V['vu2'], dtype=float)
        vm = np.asarray(V['vm'], dtype=float)
        r = np.asarray(V['r'], dtype=float)
        if not (np.all(np.isfinite(h)) and np.all(p > 0) and np.all(rho > 0) and np.all(vm > 0)
                and np.all(np.diff(r) > 0)):
            setattr(stage, 'RE_F_' + blade_row_type, None)
            return
        h0 = h + (vu**2 + vm**2)/2
        dF = np.diff(h0) - (np.diff(h) - np.diff(p)/((rho[1:] + rho[:-1])/2))
        F = np.concatenate(([0.0], np.cumsum(dF)))
        setattr(stage, 'RE_F_' + blade_row_type, F - np.interp(self.r_m, r, F))
        return

    def _disc_radii(self, h):
        r_h = self.r_m - h/2
        return np.array([r_h + (i+1/2)*h/self.params['n_disc'] for i in range(self.params['n_disc'])])

    def computeStageVelTriangle(self, stage_index, blade_row_type):
        
        if blade_row_type == 'R':
            
            for i in range(self.params['n_disc']):
            
                Vel_Tri = self.stages[stage_index].disc_Vel_Tri_R
                
                u = Vel_Tri['u'][i]
                R = Vel_Tri['R'][i]
                psi = Vel_Tri['psi'][i]
                phi = Vel_Tri['phi'][i]
        
                # Inlet Absolute velocities 
                Vel_Tri['vu1'][i] = self.stages[stage_index].disc_Vel_Tri_S['vu2'][i]
                Vel_Tri['vm1'][i] = self.stages[stage_index].disc_Vel_Tri_S['vm'][i]   # T51 (2026-12-17h): inlet
                Vel_Tri['v1'][i]  = self.stages[stage_index].disc_Vel_Tri_S['v2'][i]

                # Inlet Relative velocities 
                Vel_Tri['wu1'][i] = self.stages[stage_index].disc_Vel_Tri_S['wu2'][i]
                Vel_Tri['w1'][i]  = self.stages[stage_index].disc_Vel_Tri_S['w2'][i]
        
                # Outlet Absolute velocities 
                Vel_Tri['vu2'][i] = vu2 = u*(2*(1-R) - psi)/2
                Vel_Tri['vm'][i]  = vm  = u*phi
                Vel_Tri['v2'][i]  = np.sqrt(vu2**2+vm**2)
    
                # Outlet Relative velocities 
                Vel_Tri['wu2'][i] = wu2 = vu2 - u
                Vel_Tri['w2'][i]  = np.sqrt(wu2**2+vm**2)
    
                # Angles in radians
                Vel_Tri['alpha1'][i] = self.stages[stage_index].disc_Vel_Tri_S['alpha2'][i]
                Vel_Tri['alpha2'][i] = np.arctan(vu2/vm)
        
                Vel_Tri['beta1'][i] = self.stages[stage_index].disc_Vel_Tri_S['beta2'][i]
                Vel_Tri['beta2'][i] = np.arctan(wu2/vm)
        
        else:
            
            for i in range(self.params['n_disc']):
          
                Vel_Tri = self.stages[stage_index].disc_Vel_Tri_S
                
                u = Vel_Tri['u'][i]
                R = Vel_Tri['R'][i]
                psi = Vel_Tri['psi'][i]
                phi = Vel_Tri['phi'][i]
        
                if stage_index == 0: # First Stage

                    # Inlet Absolute velocities 
                    Vel_Tri['vu1'][i] = self.Vel_Tri['vu1']
                    Vel_Tri['vm1'][i] = self.Vel_Tri['vm']   # T51 (2026-12-17h): inlet
                    Vel_Tri['v1'][i]  = self.Vel_Tri['v1']
    
                    # Inlet Relative velocities 
                    Vel_Tri['wu1'][i] = self.Vel_Tri['wu1']
                    Vel_Tri['w1'][i]  = self.Vel_Tri['w1']
                
                else:
                    
                    # Inlet Absolute velocities 
                    Vel_Tri['vu1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['vu2'][i]
                    Vel_Tri['vm1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['vm'][i]   # T51 (2026-12-17h): inlet
                    Vel_Tri['v1'][i]  = self.stages[stage_index-1].disc_Vel_Tri_R['v2'][i]
    
                    # Inlet Relative velocities 
                    Vel_Tri['wu1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['wu2'][i]
                    Vel_Tri['w1'][i]  = self.stages[stage_index-1].disc_Vel_Tri_R['w2'][i]
                
                # Outlet Absolute velocities 
                # T51 (2026-12-17h): outlet vm from the stator law (compute_speed_profile 'S'); was the inlet vm
                Vel_Tri['vm'][i]  = vm = u*phi
                Vel_Tri['vu2'][i] = vu2 = u*(2*(1-R) + psi)/2
                Vel_Tri['v2'][i]  = np.sqrt(vu2**2+vm**2)
    
                # Outlet Relative velocities 
                Vel_Tri['wu2'][i] = wu2 = vu2 - u
                Vel_Tri['w2'][i]  = np.sqrt(wu2**2+vm**2)
    
                # Angles in radians
                if stage_index == 0:   
                    Vel_Tri['alpha1'][i] = self.Vel_Tri['alpha1']
                    Vel_Tri['alpha2'][i] = np.arctan(vu2/vm)
            
                    Vel_Tri['beta1'][i] = self.Vel_Tri['beta1']
                    Vel_Tri['beta2'][i] = np.arctan(wu2/vm)                
                else:
                    Vel_Tri['alpha1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['alpha2'][i]
                    Vel_Tri['alpha2'][i] = np.arctan(vu2/vm)
            
                    Vel_Tri['beta1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['beta2'][i]
                    Vel_Tri['beta2'][i] = np.arctan(wu2/vm)
            
        return 

#%% Mechanical Design

    def compute_stator_t_max(self, stage, vel_tri=None):
        """
        Stator blade thickness from the steady gas-bending stress at the blade root.

        vel_tri: velocity triangle of the blade row (dict with vu1, vu2, alpha1, alpha2); default
        self.Vel_Tri (repeating stage). T55 (2026-12-16): the last (de-swirl) stator passes
        self.Vel_Tri_Last_Stage (it used the repeating-stage triangle: wrong force and camber).

        T19 + T54 (2026-12-15). Method (Saravanamuttoo z-correlation, as before):
          - tangential force per blade:  F_u = mdot * |vu2 - vu1| / N_blade              [N]
            (T54: signed velocities -> difference; was vm * (tan a1 + tan a2) = vu1 + vu2)
          - bending moment at the root, force applied at mid-height:  M = F_u * h / 2   [N.m]
          - section modulus of the profile:  z = c^3 * (10 t / c)^n / B                [m^3]
            (B, n: existing table versus camber angle, source of the fit unknown)
          - allowable stress:  sigma_allow = sigma_yield / safety_factor                [Pa]
            (T19: the safety factor now DIVIDES the yield stress)
          - thickness t such that M / z = sigma_allow.
        Only the steady stress is checked (no vibration / fatigue).

        Parameters read in self.params (default value if not given):
            sigma_yield   : 0.2 % yield stress of the blade material [Pa] (450e6)
            safety_factor : safety factor on the yield stress [-] (2.0)
        Default material: martensitic stainless steel X20Cr13 (1.4021) +QT700, minimum Rp0.2
        460 MPa at 100 C and 445 MPa at 150 C (EN 10088-3:2014): 450 MPa ~ 120 C.
        Lower sigma_yield for hotter turbines (330 MPa at 400 C for the same steel).
        """
        # --- geometry and flow of the blade row ---
        c = stage.chord_S
        h = stage.h_blade_S
        Nbl = stage.n_blade_S
        mdot = self.inputs['mdot']
        if vel_tri is None:
            vel_tri = self.Vel_Tri
        vu1 = vel_tri['vu1']
        vu2 = vel_tri['vu2']

        # --- allowable stress [Pa] ---
        sigma_yield = self.params.get('sigma_yield', 450e6)
        safety_factor = self.params.get('safety_factor', 2.0)
        sigma_allow = sigma_yield / safety_factor

        # --- camber angle [deg] for the B, n interpolation ---
        xhi = abs(180.0 * (vel_tri["alpha1"] - vel_tri["alpha2"]) / np.pi)

        # ----- interpolate B and n ONCE -----
        B_values  = np.array([951.083, 904.889, 829.035, 753.251, 665.223, 568.022, 461.654, 359.362, 273.379])
        n_values  = np.array([1.694,   1.605,   1.520,   1.436,   1.347,   1.268,   1.179,   1.094,   1.000])
        xhi_grid  = np.array([40, 50, 60, 70, 80, 90, 100, 110, 120])

        # clamp to table range to avoid extrapolation surprises
        xhi_clamped = np.clip(xhi, xhi_grid.min(), xhi_grid.max())
        B = np.interp(xhi_clamped, xhi_grid, B_values)
        n = np.interp(xhi_clamped, xhi_grid, n_values)

        # --- bending moment at the blade root [N.m] ---
        F_u = mdot * abs(vu2 - vu1) / Nbl
        M_bending = F_u * h / 2.0

        # --- thickness giving M / z = sigma_allow, with z = c^3 (10 t / c)^n / B ---
        # t = ((M * B * c^(n-3)) / (10^n * sigma_allow))^(1/n)
        t = ((M_bending * B * (c**(n - 3.0))) / ((10.0**n) * sigma_allow))**(1.0/n)

        # bounds on the thickness to chord ratio
        t_min = 0.1*c
        t_max = 0.35*c
        if t > t_max:
            raise ValueError("t_req is too high")

        t = float(np.clip(t, t_min, t_max))

        # populate stage + bending stress obtained with the final thickness [Pa]
        stage.t_blade_S = t
        z = (c**3) * (10.0 * t / c)**n / B
        stage.sigma_bmax_S = M_bending / z
        return

    def compute_rotor_t_max(self, stage):
        """
        Rotor blade thickness from the steady gas-bending stress at the blade root, with the
        centrifugal stress taken into account.

        T19 + T54 (2026-12-15). Method (Saravanamuttoo z-correlation for bending, as before):
          - tangential force per blade:  F_u = mdot * |wu2 - wu3| / N_blade              [N]
            (T54: signed velocities -> difference; was vm * (tan b2 + tan b3) = wu2 + wu3)
          - bending moment at the root, force applied at mid-height:  M = F_u * h / 2   [N.m]
          - section modulus of the profile:  z = c^3 * (10 t / c)^n / B                [m^3]
            (B, n: existing table versus camber angle, source of the fit unknown)
          - centrifugal stress at the root of a blade of constant section, times a taper factor:
                sigma_ct = K_taper * rho_blade * omega^2 * (r_tip^2 - r_hub^2) / 2
                         = K_taper * rho_blade * omega^2 * r_m * h                      [Pa]
            (r_tip = r_m + h/2, r_hub = r_m - h/2; K_taper = 1: constant section, conservative)
          - allowable stress:  sigma_allow = sigma_yield / safety_factor                [Pa]
            (T19: the safety factor now DIVIDES the yield stress)
          - thickness t such that sigma_ct + M / z = sigma_allow.
        Only the steady stresses are checked (no vibration / fatigue).

        Parameters read in self.params (default value if not given):
            sigma_yield   : 0.2 % yield stress of the blade material [Pa] (450e6)
            safety_factor : safety factor on the yield stress [-] (2.0)
            rho_blade     : density of the blade material [kg/m^3] (7700)
            K_taper       : taper factor of the centrifugal stress [-] (1.0)
        Default material: martensitic stainless steel X20Cr13 (1.4021) +QT700, minimum Rp0.2
        460 MPa at 100 C and 445 MPa at 150 C (EN 10088-3:2014): 450 MPa ~ 120 C; density
        7700 kg/m^3. Lower sigma_yield for hotter turbines (330 MPa at 400 C for the same steel).
        """
        # --- geometry and flow of the blade row ---
        c = stage.chord_R
        h = stage.h_blade_R
        Nbl = stage.n_blade_R
        mdot = self.inputs['mdot']
        wu2 = self.Vel_Tri['wu2']
        wu3 = self.Vel_Tri['wu3']

        # --- allowable stress [Pa] ---
        sigma_yield = self.params.get('sigma_yield', 450e6)
        safety_factor = self.params.get('safety_factor', 2.0)
        sigma_allow = sigma_yield / safety_factor

        # --- centrifugal stress at the blade root [Pa] ---
        rho_blade = self.params.get('rho_blade', 7700.0)
        K_taper = self.params.get('K_taper', 1.0)
        sigma_ct = K_taper * rho_blade * self.omega_rads**2 * self.r_m * h

        # stress left for the gas bending [Pa]
        sigma_bending_allow = sigma_allow - sigma_ct
        if sigma_bending_allow <= 0:
            raise ValueError("centrifugal stress higher than the allowable stress (rotor blade)")

        # --- camber angle [deg] for the B, n interpolation ---
        beta2 = self.Vel_Tri['beta2']   # radians
        beta3 = self.Vel_Tri['beta3']   # radians
        xhi_deg = abs(np.degrees(beta2 - beta3))

        # --- interpolate B, n once (clamped to table) ---
        B_values = np.array([951.083, 904.889, 829.035, 753.251, 665.223, 568.022, 461.654, 359.362, 273.379])
        n_values = np.array([  1.694,   1.605,   1.520,   1.436,   1.347,   1.268,   1.179,   1.094,   1.000])
        xhi_grid = np.array([40, 50, 60, 70, 80, 90, 100, 110, 120], dtype=float)

        xhi_clamped = float(np.clip(xhi_deg, xhi_grid[0], xhi_grid[-1]))
        B = np.interp(xhi_clamped, xhi_grid, B_values)
        n = np.interp(xhi_clamped, xhi_grid, n_values)

        # --- bending moment at the blade root [N.m] ---
        F_u = mdot * abs(wu2 - wu3) / Nbl
        M_bending = F_u * h / 2.0

        # --- thickness giving M / z = sigma_bending_allow, with z = c^3 (10 t / c)^n / B ---
        # t = ((M * B * c^(n-3)) / (10^n * sigma_bending_allow))^(1/n)
        t = ((M_bending * B * (c**(n - 3.0))) / ((10.0**n) * sigma_bending_allow))**(1.0 / n)

        # bounds on the thickness to chord ratio
        t_min = 0.1*c
        t_max = 0.35*c
        if t > t_max:
            raise ValueError("t_req is too high")

        t = float(np.clip(t, t_min, t_max))

        # write back + stresses obtained with the final thickness [Pa]
        stage.t_blade_R = t
        z = (c**3) * (10.0 * t / c)**n / B
        stage.sigma_bmax_R = M_bending / z
        stage.sigma_ct_R = sigma_ct
        return

#%% Blade Row solving

    def stator_blade_row_system(self, x):    
        # print(x)
        stage_index = self.curr_stage_index
                
        stage = self.stages[stage_index]
        
        # 1) Guess outlet state
        n = int((len(x) - 2) / 2)
        h_static_out_mean = x[0]*1e5
        p_static_out_mean = x[1]*1e5
        h_static_out = x[2:2 + n]*1e5
        p_static_out = x[2 + n:]*1e5      
                
        v = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['vu2']**2)
        w = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['wu2']**2)
        stage.M_S = max(v,w)/stage.static_states['A'][2]
        
        pout_calc = []
        hout = []

        # 2) Solve Mean Line Blade system        
        # 2.1) Compute total inlet state
        hin = stage.static_states['H'][1]

        h0in = hin + (self.Vel_Tri['vu1']**2 + self.Vel_Tri['vm']**2)/2 

        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.static_states['S'][1], 1)
        
        # 2.2) Compute A_flow and h_blade based on r_m guess

        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out_mean, p_static_out_mean, 2)

        stage.A_flow_S = self.inputs['mdot']/(stage.static_states['D'][2]*self.Vel_Tri['vm'])
        # T50 (2026-12-15): annulus area A = 2 pi r_m h (was 4 pi r_m: half the height,
        # the discs carried only ~50 % of mdot)
        stage.h_blade_S = stage.A_flow_S/(2*np.pi*self.r_m)

        # 2.3) Compute cord, aspect ratio, blade pitch and blade number
            
        stage.chord_S = (self.params['Re_min']*stage.static_states['V'][2])/(stage.static_states['D'][2]*self.Vel_Tri['vm'])    
        stage.AR_S = stage.h_blade_S/stage.chord_S

        stage.pitch_S = stage.chord_S/self.solidityStator
        stage.n_blade_S = 2*np.pi*self.r_m/stage.pitch_S   # continuous in the fixed point (2026-12-16l)

        self.compute_stator_t_max(stage)

        # 5) Loss model
        
        camber = self.Vel_Tri['alpha2'] - self.Vel_Tri['alpha1']
        
        R_c = self.curvature_radius(stage.chord_S, camber) # circular arc (2026-12-16l)
                
        stage.M1_S = self.Vel_Tri['v1']/stage.static_states['A'][1]
        stage.M2_S = self.Vel_Tri['v2']/stage.static_states['A'][2]
        
        beta_g = np.degrees(self.gauging_angle_salah(self.Vel_Tri['alpha2'], stage.M2_S, stage.pitch_S, R_c, 'S'))   # T45 (2026-12-16k) 
        
        stage.t_TE_S = self.params['t_TE_o']*stage.pitch_S*np.sin(np.radians(beta_g))   # t/o ratio, o of draft k (2026-12-16l)  
        
        stage.Y_vec_S = aungier_loss_model(self.Vel_Tri['alpha1'], self.Vel_Tri['alpha2'], beta_g, self.Vel_Tri['alpha1'], stage.chord_S, 
                               0, self.params['D_lw'], self.params['e_blade'], stage.h_blade_S, stage.static_states['V'][2], 
                               stage.M1_S, stage.M2_S, self.params['N_lw'], R_c, stage.static_states['D'][2], stage.pitch_S, stage.t_blade_S, stage.t_TE_S,
                               self.Vel_Tri['vm'], self.Vel_Tri['v2'],1)
                
        # stage.Y_vec_S = aungier_loss_model(self.Vel_Tri['beta1'], self.Vel_Tri['beta2'], self.Vel_Tri['beta1'], stage.chord_S, stage.delta_tip, stage.e_blade)    
        Y = stage.Y_vec_S['Y_tot']
                
        # p0_out = stage.total_states['P'][1] - (Y*(stage.total_states['P'][1] - p_static_out))
        p0_out = (stage.total_states['P'][1] + Y * p_static_out_mean)/(1+Y)
        
        # print(f"Rotor DP_loss : {DP_loss}")
        
        # Computation of static outlet pressure       
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        sout = stage.total_states['S'][2]
        
        hout_m = h0in-(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 2)
        
        pout_m = stage.static_states['P'][2]

        # Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][1])
        hout_s = self.AS.hmass()

        stage.eta_is_S = (stage.static_states['H'][1]-stage.static_states['H'][2])/(stage.static_states['H'][1]-hout_s)

        # # 2.4) Loss model 
        # # 2.4.1) Balje-Binsley
        
        # H_TE = 1.4 + 300/self.params['Re_min']**0.5 # Trailing-edge boundary layer shape factor : Aungier's Correlation for fully turbulent flow
        # t_TE = 5e-4 # m Tailing-edge blade thickness design estimate  - # !!! Limite de fabrication, voir 
        # theta = 0.036*stage.chord_S/self.params['Re_min']**0.2 # Boundary layer momentum thickness : c
        # stage.t_blade_S = self.params['t_c_ratio']*stage.chord_S 
        # lambda_2_rad = (self.Vel_Tri['beta2']+self.Vel_Tri['beta1'])/2
        
        # A = 1-(1+H_TE)*theta-t_TE/stage.t_blade_S
        # B = 1-H_TE*theta-t_TE/stage.t_blade_S
        
        # num_Yp = (np.cos(lambda_2_rad)**2 * A**2) / B**2 + (np.sin(lambda_2_rad)**2) * B**2
        # den_Yp = 1 + 2 * (np.sin(lambda_2_rad)**2) * lambda_2_rad * (B**2 - A)
        # Yp = 1- num_Yp/den_Yp

        # # 2.4.2) Secondary loss : Kacker-Okaapu
        # Z = self.solidityStator*(self.Vel_Tri['beta1']-self.Vel_Tri['beta2'])/np.cos(self.Vel_Tri['beta2']) # Loading Factor
        # Ys = abs(0.0334*1/stage.AR_S*(np.cos(self.Vel_Tri['alpha2'])/np.cos(self.Vel_Tri['beta1']))*Z)

        # # 2.5) Pressure loss 
        # DP_loss = (Yp+Ys)*(self.Vel_Tri['vm']**2 + self.Vel_Tri['vu2']**2)*stage.static_states['D'][2]/2
        # p0_out = stage.total_states['P'][1]-DP_loss

        # # 2.6) Computation of static outlet state
        # stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        # sout = stage.total_states['S'][2]               

        # hout_m = h0in-(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)/2

        # stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 2)
        
        # pout_m = stage.static_states['P'][2]

        # # 2.7) Isentropic efficiency of the blade
        # self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][1])
        # hout_s = self.AS.hmass()

        # stage.eta_is_S = (stage.static_states['H'][1]-stage.static_states['H'][2])/(stage.static_states['H'][1]-hout_s)

        # 3) Solve the ISRE system

        # 2026-12-17i (d): entropy / total-enthalpy term of the radial equilibrium (previous iteration)
        self.set_RE_term(stage, 'S', 2)

        for i in range(self.params['n_disc']):

            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 2, i)
        
            # 3.1) Speed Profile along blade
            self.compute_speed_profile(stage, 'S')
            self.computeStageVelTriangle(stage_index, 'S')
                
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][1][i]
            h0in = hin + (stage.disc_Vel_Tri_S['vu1'][i]**2 + stage.disc_Vel_Tri_S['vm1'][i]**2)/2   # T51 (h): inlet vm  
        
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][1][i], 1, i)            
            
            stage.disc_chord_S[i] = (self.params['Re_min']*stage.static_states_disc['V'][2][i])/(stage.static_states_disc['D'][2][i]*stage.disc_Vel_Tri_S['vm'][i])    
            
            # 3.3) Loss model 
                           
            camber = stage.disc_Vel_Tri_S['alpha2'][i] - stage.disc_Vel_Tri_S['alpha1'][i]
            
            R_c = self.curvature_radius(stage.disc_chord_S[i], camber) # circular arc (2026-12-16l)
                    
            M1_S = stage.disc_Vel_Tri_S['v1'][i]/stage.static_states_disc['A'][1][i]
            M2_S = stage.disc_Vel_Tri_S['v2'][i]/stage.static_states_disc['A'][2][i]
            
            beta_g = np.degrees(self.gauging_angle_salah(stage.disc_Vel_Tri_S['alpha2'][i], M2_S, stage.pitch_S, R_c, 'S'))   # T45 (2026-12-16k) 
                        
            stage.Y_vec_S_disc[i] = aungier_loss_model(stage.disc_Vel_Tri_S['alpha1'][i], stage.disc_Vel_Tri_S['alpha2'][i], beta_g, stage.disc_Vel_Tri_S['alpha1'][i], 
                                   stage.disc_chord_S[i], 0, self.params['D_lw'], self.params['e_blade'], stage.h_blade_S, stage.static_states_disc['V'][2][i], 
                                   M1_S, M2_S, self.params['N_lw'], R_c, stage.static_states_disc['D'][2][i], stage.pitch_S, stage.t_blade_S, stage.t_TE_S,
                                   stage.disc_Vel_Tri_S['vm'][i], stage.disc_Vel_Tri_S['v2'][i],1)
                    
            # stage.Y_vec_S = aungier_loss_model(self.Vel_Tri['beta1'], self.Vel_Tri['beta2'], self.Vel_Tri['beta1'], stage.chord_S, stage.delta_tip, stage.e_blade)    
            Y = stage.Y_vec_S_disc[i]['Y_tot']
                    
            # p0_out = stage.total_states['P'][1] - (Y*(stage.total_states['P'][1] - p_static_out))
            p0_out_i = (stage.total_states_disc['P'][1][i] + Y * p_static_out[i])/(1+Y)
    
            # print(f"Rotor DP_loss : {DP_loss}")
            
            
            # # 3.3.1) Balje-Binsley
            # H_TE = 1.4 + 300/self.params['Re_min']**0.5 # Trailing-edge boundary layer shape factor : Aungier's Correlation for fully turbulent flow
            # t_TE = 5e-4 # m Tailing-edge blade thickness design estimate  - # !!! Limite de fabrication, voir 
            # theta = 0.036*stage.disc_chord_S[i]/self.params['Re_min']**0.2 # Boundary layer momentum thickness : c
            # t_blade_S = self.params['t_c_ratio']*stage.disc_chord_S[i] 
            # lambda_2_rad = (stage.disc_Vel_Tri_S['beta2'][i]+stage.disc_Vel_Tri_S['beta1'][i])/2
            
            # A = 1-(1+H_TE)*theta-t_TE/t_blade_S
            # B = 1-H_TE*theta-t_TE/t_blade_S
            
            # num_Yp = (np.cos(lambda_2_rad)**2 * A**2) / B**2 + (np.sin(lambda_2_rad)**2) * B**2
            # den_Yp = 1 + 2 * (np.sin(lambda_2_rad)**2) * lambda_2_rad * (B**2 - A)
            # Yp = 1 - num_Yp/den_Yp
    
            # # 3.3.2) Secondary loss : Kacker-Okaapu
            # Z = self.solidityStator*(stage.disc_Vel_Tri_S['beta1'][i]-stage.disc_Vel_Tri_S['beta2'][i])/np.cos(stage.disc_Vel_Tri_S['beta2'][i]) # Loading Factor
            # Ys = abs(0.0334*1/stage.AR_S*(np.cos(stage.disc_Vel_Tri_S['alpha2'][i])/np.cos(stage.disc_Vel_Tri_S['beta1'][i]))*Z)
    
            # # 3.4) Pressure loss 
            # DP_loss_i = (Yp+Ys)*(stage.disc_Vel_Tri_S['vm'][i]**2 + stage.disc_Vel_Tri_S['vu2'][i]**2)*stage.static_states_disc['D'][2][i]/2
            # p0_out_i = stage.total_states_disc['P'][1][i]-DP_loss_i
            
            # 3.5) Computation of static outlet pressure
            # print("----------------------------------------")
            # print(f"h0in : {h0in}")
            # print(f"p0_out_i : {p0_out_i}")
            # print(f"DP_loss_i : {DP_loss_i}")
            
            # print(f"chord : {stage.chord_S}")
            
            # print(f"num_Yp : {num_Yp}")
            # print(f"den_Yp : {den_Yp}")
            # print(f"Yp : {Yp}")
            # print(f"Ys : {Ys}")
            # print(f"rho2 : stage.static_states_disc['D'][2][i]")
            
            stage.update_total_AS_disc(CP.HmassP_INPUTS, h0in, p0_out_i, 2, i)
            sout = stage.total_states_disc['S'][2][i]
            
            # 3.6) Outlet state
            hout_i = h0in-(stage.disc_Vel_Tri_S['vu2'][i]**2 + stage.disc_Vel_Tri_S['vm'][i]**2)/2

            hout.append(hout_i)
            stage.update_static_AS_disc(CP.HmassSmass_INPUTS, hout_i, sout, 2, i)
            
            pout_calc.append(stage.static_states_disc['P'][2][i])
        
        return np.array([hout_m] + [pout_m] + hout + pout_calc)*1e-5 # [(p_static_out - pout_calc)**2 , (h_static_out - hout)**2] # np.concatenate([(p_static_out - pout_calc)/pout_calc, 0.5*(h_static_out - hout)/hout])

    def rotor_blade_row_system(self, x):

        stage_index = self.curr_stage_index

        stage = self.stages[stage_index]

        # print(f"x: {x}")

        # 1) Guess outlet state
        n = int((len(x) - 2) / 2)
        h_static_out_mean = x[0]*1e5
        p_static_out_mean = x[1]*1e5
        h_static_out = x[2:2 + n]*1e5
        p_static_out = x[2 + n:]*1e5  
        
        v = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['vu3']**2)
        w = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['wu3']**2)
        stage.M_R = max(v,w)/stage.static_states['A'][3]
        
        pout_calc = []
        hout = []
        
        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out_mean, p_static_out_mean, 3)
        
        # 2) Solve Mean Line Blade system
        # 2.1) Compute total inlet state
        hin = stage.static_states['H'][2]
        h0in = hin + (self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)/2  
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.static_states['S'][2], 2)   
        
        # 2.2) Compute A_flow and h_blade based on r_m 
                
        stage.A_flow_R = self.inputs['mdot']/(stage.static_states['D'][3]*self.Vel_Tri['vm'])
        # T50 (2026-12-15): annulus area A = 2 pi r_m h (was 4 pi r_m: half the height,
        # the discs carried only ~50 % of mdot)
        stage.h_blade_R = stage.A_flow_R/(2*np.pi*self.r_m)
        
        # 2.3) Compute cord and aspect ratio

        stage.chord_R = (self.params['Re_min']*stage.static_states['V'][3])/(stage.static_states['D'][3]*self.Vel_Tri['vm'])            
        stage.AR_R = stage.h_blade_R/stage.chord_R
        
        stage.pitch_R = stage.chord_R/self.solidityRotor
        stage.n_blade_R = 2*np.pi*self.r_m/stage.pitch_R   # continuous in the fixed point (2026-12-16l)
        
        self.compute_rotor_t_max(stage)
        
        # 5) Loss model
        
        # T15 (2026-12-15): rotor camber from the RELATIVE flow angles (was alpha3 - alpha2)
        camber = self.Vel_Tri['beta3'] - self.Vel_Tri['beta2']
        
        R_c = self.curvature_radius(stage.chord_R, camber) # circular arc (2026-12-16l)
                
        stage.M2_R = self.Vel_Tri['w2']/stage.static_states['A'][2]
        stage.M3_R = self.Vel_Tri['w3']/stage.static_states['A'][3]
        
        # abs(): throat o = s*sin(beta_g) > 0, as o_R in the 1D model (T7, 2026-12-15)
        beta_g = np.degrees(self.gauging_angle_salah(self.Vel_Tri['beta3'], stage.M3_R, stage.pitch_R, R_c, 'R'))   # T45 (2026-12-16k)
        
        # T16 (2026-12-15): rotor outlet angle beta3 (was the stator outlet angle alpha2)
        stage.t_TE_R = self.params['t_TE_o']*stage.pitch_R*np.sin(np.radians(beta_g))   # t/o ratio, o of draft k (2026-12-16l)  
        
        stage.Y_vec_R = aungier_loss_model(-self.Vel_Tri['beta2'], -self.Vel_Tri['beta3'], beta_g, -self.Vel_Tri['beta2'], stage.chord_R, 
                               self.params['delta_tip'], self.params['D_lw'], self.params['e_blade'], stage.h_blade_R, stage.static_states['V'][3], 
                               stage.M2_R, stage.M3_R, self.params['N_lw'], R_c, stage.static_states['D'][3], stage.pitch_R, stage.t_blade_R, stage.t_TE_R,
                               self.Vel_Tri['vm'], self.Vel_Tri['w3'],1)

        Y = stage.Y_vec_R['Y_tot']
                
        p0_out = (stage.total_states['P'][2] + Y * p_static_out_mean)/(1+Y)

        # Computation of static outlet pressure
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 3)
        sout = stage.total_states['S'][3]
        
        hout_m = h0in-(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 3)
        
        pout_m = stage.static_states['P'][3]

        # Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][2])
        hout_s = self.AS.hmass()

        stage.eta_is_R = (stage.static_states['H'][2]-stage.static_states['H'][3])/(stage.static_states['H'][2]-hout_s)
        
        # # 2.4) Estimate pressure losses 
        # # 2.4.1) Balje-Binsley : Profile pressure losses         
        # H_TE = 1.4 + 300/self.params['Re_min']**0.5 # Trailing-edge boundary layer shape factor : Aungier's Correlation for fully turbulent flow
        # t_TE = 5e-4 #  Tailing-edge blade thickness design estimate 
        # theta = 0.036*stage.chord_R/self.params['Re_min']**0.2 # Boundary layer momentum thickness : Empirical equation for turbulent plate
        # stage.t_blade_R = self.params['t_c_ratio']*stage.chord_R 
        # lambda_2_rad = abs((self.Vel_Tri['beta3']+self.Vel_Tri['beta2'])/2)
        
        # A = 1-(1+H_TE)*theta-t_TE/stage.t_blade_R
        # B = 1-H_TE*theta-t_TE/stage.t_blade_R
        
        # num_Yp = (np.cos(lambda_2_rad)**2 * A**2) / B**2 + (np.sin(lambda_2_rad)**2) * B**2
        # den_Yp = 1 + 2 * (np.sin(lambda_2_rad)**2) * lambda_2_rad * (B**2 - A)
        # Yp = abs(1- num_Yp/den_Yp)

        # # 2.4.2) Kacker-Okaapu : Secondary pressure losses
        # Z = self.solidityRotor*(self.Vel_Tri['beta2']-self.Vel_Tri['beta3'])/np.cos(self.Vel_Tri['beta3']) # Loading Factor
        # Ys = abs(0.0334*1/stage.AR_R*(np.cos(self.Vel_Tri['alpha3'])/np.cos(self.Vel_Tri['beta2']))*Z)

        # # 2.5) Pressure loss 
        # DP_loss = (Yp+Ys)*(self.Vel_Tri['vm']**2 + self.Vel_Tri['wu3']**2)*stage.static_states['D'][3]/2
        # p0_out = stage.total_states['P'][2]-DP_loss
        
        # # 2.6) Computation of static outlet pressure
        # stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 3)
        # sout = stage.total_states['S'][3]
        
        # hout_m = h0in-(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)/2
        # stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 3)
        
        # pout_m = stage.static_states['P'][3]

        # # 2.7) Isentropic efficiency of the blade
        # self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][2])
        # hout_s = self.AS.hmass()

        # stage.eta_is_R = (stage.static_states['H'][2]-stage.static_states['H'][3])/(stage.static_states['H'][2]-hout_s)

        # 3) Solve the ISRE system

        # 2026-12-17i (d): entropy / total-enthalpy term of the radial equilibrium (previous iteration)
        self.set_RE_term(stage, 'R', 3)

        for i in range(self.params['n_disc']):

            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 3, i)
            
            # 3.1) Speed profiles along blade
            
            self.compute_speed_profile(stage, 'R')
            self.computeStageVelTriangle(stage_index, 'R')
                        
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][2][i]
            h0in = hin + (stage.disc_Vel_Tri_R['wu1'][i]**2 + stage.disc_Vel_Tri_R['vm1'][i]**2)/2   # T51 (h): inlet vm (was outlet)  
            
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][2][i], 2, i)   
                 
            stage.disc_chord_R[i] = (self.params['Re_min']*stage.static_states_disc['V'][3][i])/(stage.static_states_disc['D'][3][i]*stage.disc_Vel_Tri_R['vm'][i])    
                     
            # 3.3) Loss model            
            # T15 (2026-12-15): rotor camber from the RELATIVE flow angles of the disc
            camber = stage.disc_Vel_Tri_R['beta2'][i] - stage.disc_Vel_Tri_R['beta1'][i]
            
            R_c = self.curvature_radius(stage.disc_chord_R[i], camber) # circular arc (2026-12-16l)
                    
            M2_R = stage.disc_Vel_Tri_R['w1'][i]/stage.static_states_disc['A'][2][i]
            M3_R = stage.disc_Vel_Tri_R['w2'][i]/stage.static_states_disc['A'][3][i]
            
            # abs(): throat o = s*sin(beta_g) > 0, as o_R in the 1D model (T7, 2026-12-15)
            beta_g = np.degrees(self.gauging_angle_salah(stage.disc_Vel_Tri_R['beta2'][i], M3_R, stage.pitch_R, R_c, 'R'))   # T45 (2026-12-16k)
            
            # T16 (2026-12-15): rotor outlet relative angle of the disc (was the absolute alpha2)
            stage.t_TE_R = self.params['t_TE_o']*stage.pitch_R*np.sin(np.radians(beta_g))   # t/o ratio, o of draft k (2026-12-16l)  
            
            if i == self.params['n_disc'] -1:    
                stage.Y_vec_R_disc[i] = aungier_loss_model(-stage.disc_Vel_Tri_R['beta1'][i], -stage.disc_Vel_Tri_R['beta2'][i], beta_g, -stage.disc_Vel_Tri_R['beta1'][i], stage.disc_chord_R[i], 
                                       self.params['delta_tip'], self.params['D_lw'], self.params['e_blade'], stage.h_blade_R, stage.static_states_disc['V'][3][i], 
                                       M2_R, M3_R, self.params['N_lw'], R_c, stage.static_states_disc['D'][3][i], stage.pitch_R, stage.t_blade_R, stage.t_TE_R,
                                       stage.disc_Vel_Tri_R['vm'][i], stage.disc_Vel_Tri_R['w2'][i],1)

            else:
                stage.Y_vec_R_disc[i] = aungier_loss_model(-stage.disc_Vel_Tri_R['beta1'][i], -stage.disc_Vel_Tri_R['beta2'][i], beta_g, -stage.disc_Vel_Tri_R['beta1'][i], stage.disc_chord_R[i], 
                                       0, self.params['D_lw'], self.params['e_blade'], stage.h_blade_R, stage.static_states_disc['V'][3][i], 
                                       M2_R, M3_R, self.params['N_lw'], R_c, stage.static_states_disc['D'][3][i], stage.pitch_R, stage.t_blade_R, stage.t_TE_R,
                                       stage.disc_Vel_Tri_R['vm'][i], stage.disc_Vel_Tri_R['w2'][i],1)

            Y = stage.Y_vec_R_disc[i]['Y_tot']
                                
            p0_out_i = (stage.total_states_disc['P'][3][i] + Y * p_static_out[i])/(1+Y)

            # # 3.3) Estimate pressure losses 
            # # 3.3.1) Balje-Binsley : Profile pressure losses          
            # H_TE = 1.4 + 300/self.params['Re_min']**0.5 # Trailing-edge boundary layer shape factor : Aungier's Correlation for fully turbulent flow
            # t_TE = 5e-4 #  Tailing-edge blade thickness design estimate 
            # theta = 0.036*stage.disc_chord_R[i]/self.params['Re_min']**0.2 # Boundary layer momentum thickness : Empirical equation for turbulent plate
            # t_blade_R = self.params['t_c_ratio']*stage.disc_chord_R[i] 
            # lambda_2_rad = (stage.disc_Vel_Tri_R['beta2'][i]+stage.disc_Vel_Tri_R['beta1'][i])/2
            
            # A = 1-(1+H_TE)*theta-t_TE/t_blade_R
            # B = 1-H_TE*theta-t_TE/t_blade_R
            
            # num_Yp = (np.cos(lambda_2_rad)**2 * A**2) / B**2 + (np.sin(lambda_2_rad)**2) * B**2
            # den_Yp = 1 + 2 * (np.sin(lambda_2_rad)**2) * lambda_2_rad * (B**2 - A)
            # Yp = abs(1- num_Yp/den_Yp)
    
            # # 3.3.2) Kacker-Okaapu : Secondary pressure losses
            # Z = self.solidityRotor*(stage.disc_Vel_Tri_R['beta1'][i]-stage.disc_Vel_Tri_R['beta2'][i])/np.cos(stage.disc_Vel_Tri_R['beta2'][i]) # Loading Factor
            # Ys = abs(0.0334*1/stage.AR_R*(np.cos(stage.disc_Vel_Tri_R['alpha2'][i])/np.cos(stage.disc_Vel_Tri_R['beta1'][i]))*Z)
    
            # # 3.4) Pressure loss 
            # DP_loss = (Yp+Ys)*(stage.disc_Vel_Tri_R['vm'][i]**2 + stage.disc_Vel_Tri_R['wu2'][i]**2)*stage.static_states_disc['D'][3][i]/2
            # p0_out = stage.total_states_disc['P'][2][i]-DP_loss
            
            # 3.5) Computation of static outlet pressure
            
            stage.update_total_AS_disc(CP.HmassP_INPUTS, h0in, p0_out, 3, i)
            sout = stage.total_states_disc['S'][3][i]
            
            # 3.6) Outlet State
            hout.append(h0in-(stage.disc_Vel_Tri_R['wu2'][i]**2 + stage.disc_Vel_Tri_R['vm'][i]**2)/2)
            stage.update_static_AS_disc(CP.HmassSmass_INPUTS, hout[-1], sout, 3, i)
            
            pout_calc.append(stage.static_states_disc['P'][3][i])
            
        return np.array([hout_m] + [pout_m] + hout + pout_calc)*1e-5 # np.concatenate([(p_static_out - pout_calc)/pout_calc, (h_static_out - hout)/hout])

    def compute_deviation_stator(self, stage):
        """
        Deviation [rad] of a stator from its throat o_S, pitch_S, gauging angle beta_g_S [rad] and outlet
        Mach M2_S (same formula as A, 2026-12-16m; used for the de-swirl stator only in C).
        """
        delta_0S = np.arcsin((stage.o_S/stage.pitch_S)*(1+(1-stage.o_S/stage.pitch_S)*(2*stage.beta_g_S/np.pi)**2)) - stage.beta_g_S

        if stage.M2_S <= 0.5:
            stage.delta_S = delta_0S
        else:
            # T14 (2026-12-17g): blend f = 1 at M = 0.5 to f = 0 at M = 1; X <= 1 (f < 0 above M = 1)
            X = min(2*stage.M2_S-1, 1.0)
            stage.delta_S = delta_0S*(1-10*X**3 + 15*X**4 - 6*X**5)

        return

    @staticmethod
    def deswirl_stator_losses(alpha1, alpha2, sigma, AR, incidence_term=0.0):
        """
        Loss coefficients, based on the inlet dynamic head 0.5 rho1 v1^2, of the de-swirl stator: a
        decelerating (compressor-type) cascade (2026-12-16n; sources: Claude Logs
        reports/sources_compressor_loss_2026-12-16.md). sigma = c/s, AR = h/c, angles [rad] from axial.
        - D_eq: Lieblein 1959 (J. Basic Eng. 81), eq. 13-14, with the turning term |tan a1 - tan a2|
          (Lieblein's angles give Delta beta = b1 - b2 > 0; here alpha1 < 0). incidence_term = a (i - i*)^b.
        - Profile: theta/c = 0.004 (1 + 3.1 (D_eq - 1)^2 + 0.4 (D_eq - 1)^8) (consistent with Lieblein 1959:
          about 0.004 at zero diffusion, 0.02 at stall); Yp = theta/c 2 sigma / cos a2 (cos a1 / cos a2)^2
          (Lieblein & Roudebush 1956, NACA TN 3662: direct with theta/c and sigma; was divided by sigma).
        - End wall and secondary: Howell 1945 (Proc. IMechE 153): C_Da = 0.020 s/h, C_Ds = 0.018 C_L^2,
          C_L = 2 (s/c) |tan a1 - tan a2| cos a_m, omega = sigma C_D cos^2 a1 / cos^3 a_m,
          tan a_m = (tan a1 + tan a2) / 2 -> Yew = 0.020 / AR cos^2 a1 / cos^3 a_m (was 0.02 sigma / AR with
          a_m = (a1 + a2) / 2); Ys (secondary) was missing.
        Returns D_eq, Yp, Yew, Ys.
        """
        turning = abs(np.tan(alpha1) - np.tan(alpha2))
        D_eq = np.cos(alpha2)/np.cos(alpha1)*(1.12 + incidence_term + 0.61*np.cos(alpha1)**2/sigma*turning)
        theta_c = 0.004*(1 + 3.1*(D_eq - 1)**2 + 0.4*(D_eq - 1)**8)
        Yp = theta_c*2*sigma/np.cos(alpha2)*(np.cos(alpha1)/np.cos(alpha2))**2
        alpha_m = np.arctan(0.5*(np.tan(alpha1) + np.tan(alpha2)))
        K = sigma*np.cos(alpha1)**2/np.cos(alpha_m)**3   # omega = K C_D (Howell)
        Yew = 0.020/(sigma*AR)*K
        C_L = 2/sigma*turning*np.cos(alpha_m)
        Ys = 0.018*C_L**2*K
        return D_eq, Yp, Yew, Ys

    @staticmethod
    def deswirl_solidity(alpha1_list, alpha2, sigma_min, D_target, sigma_max=np.inf):
        """
        Solidity sigma = c/s of the de-swirl stator (2026-12-16n, Basile: "sigma via D_eq, D_eq < 1.7"):
        max(sigma_min, sigma giving D_eq = D_target for every inlet angle of alpha1_list), from Lieblein's
        D_eq at zero incidence solved for sigma:
            sigma = 0.61 cos^2 a1 |tan a1 - tan a2| / (D_target cos a1 / cos a2 - 1.12).
        sigma_min: solidity of the repeating stator (Zweifel). Raises ValueError when no solidity can reach
        D_target (D_target cos a1 / cos a2 <= 1.12), or when the solidity it needs exceeds sigma_max
        (2026-12-16o, Basile: cap 1.5, upper end of Lieblein's cascade data). sigma_min is not capped.
        """
        sigma = sigma_min
        for a1 in alpha1_list:
            den = D_target*np.cos(a1)/np.cos(alpha2) - 1.12
            if den <= 0:
                raise ValueError(f"de-swirl stator: D_eq <= {D_target} impossible for alpha1 = {np.degrees(a1):.1f} deg")
            sigma_D = 0.61*np.cos(a1)**2*abs(np.tan(a1) - np.tan(alpha2))/den
            if sigma_D > max(sigma_max, sigma_min):   # Zweifel solidity already enough: no rejection
                raise ValueError(f"de-swirl stator: solidity {sigma_D:.3f} > {sigma_max} needed for D_eq <= {D_target}"
                                 f" (alpha1 = {np.degrees(a1):.1f} deg)")
            sigma = max(sigma, sigma_D)
        return sigma

    @staticmethod
    def curvature_radius(chord, camber):
        """
        Blade radius of curvature [m] of a circular-arc blade of chord c and camber theta (here the flow
        turning [rad]): c = 2 R sin(theta / 2) -> R_c = c / (2 sin(|theta| / 2)); inf for theta = 0
        (2026-12-16l; was 2 sin(|theta| / 2) c, which goes to 0 for a straight blade).
        """
        sin_half = np.sin(abs(camber)/2)
        return chord/(2*sin_half) if sin_half > 0 else np.inf

    def gauging_angle_salah(self, alpha_out, M_out, pitch, R_c, row):
        """
        Gauging (throat) angle beta_g [rad] of a blade row, measured from the tangential direction:
        o = s sin(beta_g) (Aungier trailing-edge loss as written by Salah 2023, eq. 3.131) (2026-12-16k, T45,
        Basile: "utilise la definition de Salah avec sa correction"). Was the mid-passage angle
        0.5 (alpha1 + alpha2) measured from the axial direction.
        o/s from the Ainley-Mathieson outlet angle as written by Salah (2023 thesis, eq. 3.32-3.35), in
        magnitude [deg] (Salah's outlet angles are negative; both corrections increase |alpha|):
            |alpha_out| = 1.1525 acos(o/s) - 11.47 + D
            D = 4 s/e                          if M_out <= 0.5   (e: suction-surface radius of curvature,
                                                                   here R_c of the model)
            D = 4 s/e - (P(M) - P(0.5))        if 0.5 < M_out < 1 (P: eq. 3.34 stator, eq. 3.35 rotor;
                                                                   M_out >= 1: P(1))
        Salah writes D = -P(M) above M = 0.5: discontinuous at M = 0.5 (4 s/e ~ 2-6 deg vs -P(0.5) = 1.09 deg
        stator, 0.11 deg rotor), which stopped the blade-row fixed point near M = 0.5. P is shifted to start
        at 4 s/e (Basile, 2026-12-16): same Mach trend as Salah, continuous, no new coefficient.
        alpha_out [rad]: outlet flow angle (absolute for a stator, relative for a rotor);
        M_out [-]: outlet Mach number of the row; pitch, R_c [m]; row: 'S' or 'R'.
        acos(o/s) is limited to [0, 90] deg.
        """
        def P(M):
            if row == 'S':
                return (-3.9873*M**6 + 27.288*M**5 - 44.584*M**4 + 26.392*M**3 - 6.1647*M**2
                        + 0.4766*M - 1.0911)
            return (-38.416*M**6 + 200.5*M**5 - 311.75*M**4 + 190.23*M**3 - 47.82*M**2
                    + 4.0673*M - 0.145)

        a = abs(np.degrees(alpha_out))
        D = 4.0*pitch/R_c if R_c > 0 else 0.0
        if M_out > 0.5:
            D -= P(min(M_out, 1.0)) - P(0.5)
        acos_os = min(max((a - D + 11.47)/1.1525, 0.0), 90.0)
        return np.radians(90.0 - acos_os)

    def set_deswirl_disc_outlet(self, stage):
        """
        Outlet of the last (de-swirl) stator on every disc (T17, 2026-12-16i): no swirl, vu2 = 0, with
        the outlet meridional velocity V['vm'] of the disc (2026-12-17i: from the radial equilibrium, row 'D'):
        v2 = vm, wu2 = -u, alpha2 = 0. Same triangle as computeVelTriangleLastStage sets.
        """
        V = stage.disc_Vel_Tri_S
        for j in range(self.params['n_disc']):
            vm = V['vm'][j]
            V['vu2'][j] = 0.0
            V['v2'][j] = abs(vm)
            V['wu2'][j] = -V['u'][j]
            V['w2'][j] = np.sqrt(V['u'][j]**2 + vm**2)
            V['alpha2'][j] = 0.0
            V['beta2'][j] = np.arctan(V['wu2'][j]/vm)
        return

    def last_blade_row_system(self, x):
        
        stage = self.stages[-1]
        
        # 1) Guess outlet state
        n = int((len(x) - 2) / 2)
        h_static_out_mean = x[0]*1e5
        p_static_out_mean = x[1]*1e5
        h_static_out = x[2:2 + n]*1e5
        p_static_out = x[2 + n:]*1e5      
                
        # T17 (2026-12-16i): Mach of the de-swirl stator outlet with the LAST-stage triangle (vu2 = 0)
        # (was the repeating-stator outlet vu2 = u (2 (1 - R) + psi) / 2)
        VL = self.Vel_Tri_Last_Stage
        v = np.sqrt(VL['vm']**2 + VL['vu2']**2)
        w = np.sqrt(VL['vm']**2 + VL['wu2']**2)
        stage.M_S = max(v,w)/stage.static_states['A'][2]
        
        pout_calc = []
        hout = []
        
        # 2) Solve Mean Line Blade system
        # 2.1) Compute A_flow and h_blade based on r_m guess

        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out_mean, p_static_out_mean, 2)

        stage.A_flow_S = self.inputs['mdot']/(stage.static_states['D'][2]*self.Vel_Tri['vm'])
        # T50 (2026-12-15): annulus area A = 2 pi r_m h (was 4 pi r_m: half the height,
        # the discs carried only ~50 % of mdot)
        stage.h_blade_S = stage.A_flow_S/(2*np.pi*self.r_m)       
        
        # 2.2) Compute cord and aspect ratio
            
        stage.chord_S = (self.params['Re_min']*stage.static_states['V'][2])/(stage.static_states['D'][2]*self.Vel_Tri['vm'])            
        stage.AR_S = stage.h_blade_S/stage.chord_S

        # T55 (2026-12-16): blade count and stress check of the last stator, with the triangle of
        # the last stage (as in A; there was no stress check of this blade row in C)
        stage.pitch_S = stage.chord_S/stage.sigma_S
        stage.n_blade_S = 2*np.pi*self.r_m/stage.pitch_S   # continuous in the fixed point (2026-12-16l)
        self.compute_stator_t_max(stage, self.Vel_Tri_Last_Stage)
        
        # 2.3) Compute total inlet state
        hin = stage.static_states['H'][1]
        h0in = hin + (VL['vu1']**2 + VL['vm']**2)/2   # vu1 = vu3 of the last rotor
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.static_states['S'][1], 1)

        # 2.4) Estimate pressure losses 
        # 2026-12-16n: compressor-type losses of the de-swirl stator checked on the sources (see
        # deswirl_stator_losses): Lieblein D_eq and profile loss, Howell end-wall and secondary losses.
        stage.D_eq_S, Yp, Yew, Ys = self.deswirl_stator_losses(VL['alpha1'], VL['alpha2'], stage.sigma_S, stage.AR_S)
        stage.Yp_S, stage.Yew_S, stage.Ys_S = Yp, Yew, Ys
        if stage.D_eq_S > self.params.get('D_eq_max', 2.0):   # Lieblein: stall above D_eq ~ 2 (2026-12-16n)
            raise ValueError(f"de-swirl stator stall: D_eq = {stage.D_eq_S:.3f} > {self.params.get('D_eq_max', 2.0)}")

        # Pressure loss (profile + end wall + secondary)
        DP_loss = (Yp+Yew+Ys)*(self.Vel_Tri_Last_Stage['vm']**2 + self.Vel_Tri_Last_Stage['vu1']**2)*stage.static_states['D'][1]/2
        p0_out = stage.total_states['P'][1]-DP_loss

        # 2.6) Computation of static outlet state
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        sout = stage.total_states['S'][2]
        
        # T17 (2026-12-16i): outlet kinetic energy of the de-swirl stator, vu2 = 0 (was the
        # repeating-stator vu2: the row expanded instead of recovering pressure)
        hout_m = h0in-(VL['vu2']**2 + VL['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 2)
        
        pout_m = stage.static_states['P'][2]

        # 2.7) Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][1])
        hout_s = self.AS.hmass()

        stage.eta_is_S = (stage.static_states['H'][1]-stage.static_states['H'][2])/(stage.static_states['H'][1]-hout_s)

        # 3) Solve the ISRE system

        # 2026-12-17i (c), (d): outlet vm of the discs from the radial equilibrium with vu = 0 (row 'D'),
        # with the entropy / total-enthalpy term (previous iteration, set_RE_term).
        # Was: the repeating-stator law (computeStageVelTriangle), then vu2 = 0 with the inlet vm kept.
        self.set_RE_term(stage, 'D', 2)
        self.compute_speed_profile(stage, 'D')
        V = stage.disc_Vel_Tri_S
        for i in range(self.params['n_disc']):
            V['vm'][i] = V['u'][i]*V['phi'][i]
        self.set_deswirl_disc_outlet(stage)

        for i in range(self.params['n_disc']):
    
            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 2, i)
                
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][1][i]
            h0in = hin + (stage.disc_Vel_Tri_S['vu1'][i]**2 + stage.disc_Vel_Tri_S['vm1'][i]**2)/2   # T51 (h): inlet vm  
        
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][1][i], 1, i)            
                        
            # 3.3) Estimate pressure losses 
            # 2026-12-16n: compressor-type losses of the de-swirl stator checked on the sources (see
            # deswirl_stator_losses): Lieblein D_eq and profile loss, Howell end-wall and secondary losses.
            D_eq_i, Yp, Yew, Ys = self.deswirl_stator_losses(stage.disc_Vel_Tri_S['alpha1'][i], stage.disc_Vel_Tri_S['alpha2'][i],
                                                             stage.sigma_S, stage.AR_S)
            if D_eq_i > self.params.get('D_eq_max', 2.0):   # Lieblein: stall above D_eq ~ 2 (2026-12-16n)
                raise ValueError(f"de-swirl stator stall: D_eq = {D_eq_i:.3f} > {self.params.get('D_eq_max', 2.0)}")

            # Pressure loss (profile + end wall + secondary)
            DP_loss = (Yp+Yew+Ys)*(stage.disc_Vel_Tri_S['vm1'][i]**2 + stage.disc_Vel_Tri_S['vu1'][i]**2)*stage.static_states_disc['D'][1][i]/2
            p0_out = stage.total_states_disc['P'][1][i]-DP_loss
            
            # 3.5) Computation of static outlet pressure
            stage.update_total_AS_disc(CP.HmassP_INPUTS, h0in, p0_out, 2, i)
            sout = stage.total_states_disc['S'][2][i]
            
            # 3.6) Outlet state
            hout.append(h0in-(stage.disc_Vel_Tri_S['vu2'][i]**2 + stage.disc_Vel_Tri_S['vm'][i]**2)/2)
            stage.update_static_AS_disc(CP.HmassSmass_INPUTS, hout[-1], sout, 2, i)
            
            pout_calc.append(stage.static_states_disc['P'][2][i])
        
        return np.array([hout_m] + [pout_m] + hout + pout_calc)*1e-5

    # ---------------- Flow Computations ------------------------------------------------------------------

    def max_Mach(self):
        """
        Largest Mach number of the design (2026-12-16h, Basile: "Disqualifie les designs avec M > 0.9
        de maniere generale"): blade-row inlet / outlet Mach numbers of every stage, absolute for the
        stators, relative for the rotors (M1_S, M2_S, M_S, M2_R, M3_R, M_R);
        on the discs: stator outlet v2 and w2, rotor outlet w3.
        Sets self.M_max_where (name and stage of the largest value). Designs with a value above
        params['M_max'] (default 0.9) are rejected.
        """
        M, where = 0.0, None
        for k, stage in enumerate(self.stages):
            for name in ('M1_S', 'M2_S', 'M_S', 'M2_R', 'M3_R', 'M_R'):
                value = getattr(stage, name, None)
                if value is not None and np.isfinite(value) and value > M:
                    M, where = float(value), f"{name} stage {k+1}"
            # discs (spanwise triangles): stator outlet (absolute v2, relative w2 at the rotor inlet)
            # and rotor outlet (relative w2 of the rotor triangle = w3)
            for row, key, names in (('S', 2, ('v2', 'w2')), ('R', 3, ('w2',))):
                tri = getattr(stage, 'disc_Vel_Tri_' + row, None)
                try:
                    a = stage.static_states_disc['A'][key]
                    for i in range(len(a)):
                        for name in names:
                            value = tri[name][i]/a[i]
                            if np.isfinite(value) and value > M:
                                M, where = float(value), f"disc {i} {row} {name} stage {k+1}"
                except (KeyError, TypeError, IndexError):
                    pass
        self.M_max_where = where
        return M

    def first_stage_exit_Mach(self, u, h01, s_in):
        """
        Largest blade-row exit Mach number of the FIRST stage for the blade speed u [m/s]
        (2026-12-16, M_1st = Mach of the first stage, T24 revisited):
            max(v2 / a2, w3 / a3)
        v2: absolute velocity at the first stator outlet, w3: relative velocity at the first rotor
        outlet (repeating velocity triangle, ratios v2OverU, w3OverU, v3OverU). Speeds of sound at
        the static states estimated on the inlet isentrope s_in (losses neglected):
            h2 = h01 - v2^2 / 2,   h3 = h01 - psi u^2 - v3^2 / 2.
        Own HEOS AbstractState (self.AS_M1st): self.AS may be a BICUBIC table (no (h, s) input) and
        is left unchanged.
        """
        if getattr(self, 'AS_M1st', None) is None:
            self.AS_M1st = CP.AbstractState('HEOS', self.fluid)
        v2 = self.Vel_Tri['v2OverU']*u
        v3 = self.Vel_Tri['v3OverU']*u
        w3 = self.Vel_Tri['w3OverU']*u
        self.AS_M1st.update(CP.HmassSmass_INPUTS, h01 - v2**2/2, s_in)
        a2 = self.AS_M1st.speed_sound()
        self.AS_M1st.update(CP.HmassSmass_INPUTS, h01 - self.psi*u**2 - v3**2/2, s_in)
        a3 = self.AS_M1st.speed_sound()
        return max(v2/a2, w3/a3)

    def u_from_first_stage_Mach(self, M_target, h01, s_in, Dh0s):
        """
        Blade speed u [m/s] giving first_stage_exit_Mach(u) = M_target (brentq) (2026-12-16).
        Upper limit: the first stage takes the whole isentropic drop Dh0s [J/kg]
        (psi u^2 + v3^2 / 2 = Dh0s); if the Mach stays below the target there, u is this limit
        (one stage).
        """
        u_hi = np.sqrt(Dh0s/(self.psi + self.Vel_Tri['v3OverU']**2/2))
        if self.first_stage_exit_Mach(u_hi, h01, s_in) <= M_target:
            u = u_hi
        else:
            u = brentq(lambda u: self.first_stage_exit_Mach(u, h01, s_in) - M_target,
                       1e-3*u_hi, u_hi, xtol=1e-9*u_hi)
        return u

    def computeVelTriangle(self):

        # Velocities over u
        self.Vel_Tri['vu2OverU'] = (2*(1-self.R) + self.psi)/2
        self.Vel_Tri['vu3OverU'] = (2*(1-self.R) - self.psi)/2
        self.Vel_Tri['vmOverU']  = self.phi
        
        self.Vel_Tri['wu2OverU']  = self.Vel_Tri['vu2OverU'] - 1
        self.Vel_Tri['wu3OverU']  = self.Vel_Tri['vu3OverU'] - 1

        self.Vel_Tri['v2OverU']  = np.sqrt(self.Vel_Tri['vu2OverU']*self.Vel_Tri['vu2OverU']+self.Vel_Tri['vmOverU']*self.Vel_Tri['vmOverU'])
        self.Vel_Tri['w2OverU']  = np.sqrt(self.Vel_Tri['wu2OverU']*self.Vel_Tri['wu2OverU']+self.Vel_Tri['vmOverU']*self.Vel_Tri['vmOverU'])
        self.Vel_Tri['v3OverU']  = np.sqrt(self.Vel_Tri['vu3OverU']*self.Vel_Tri['vu3OverU']+self.Vel_Tri['vmOverU']*self.Vel_Tri['vmOverU'])
        self.Vel_Tri['w3OverU']  = np.sqrt(self.Vel_Tri['wu3OverU']*self.Vel_Tri['wu3OverU']+self.Vel_Tri['vmOverU']*self.Vel_Tri['vmOverU'])

        # Angles in radians
        self.Vel_Tri['alpha1'] = self.Vel_Tri['alpha3'] = np.arctan(self.Vel_Tri['vu3OverU']/self.Vel_Tri['vmOverU'])
        self.Vel_Tri['alpha2'] = np.arctan(self.Vel_Tri['vu2OverU']/self.Vel_Tri['vmOverU'])

        self.Vel_Tri['beta1'] = self.Vel_Tri['beta3'] = np.arctan(self.Vel_Tri['wu3OverU']/self.Vel_Tri['vmOverU'])
        self.Vel_Tri['beta2'] = np.arctan(self.Vel_Tri['wu2OverU']/self.Vel_Tri['vmOverU'])
        
        return 
    
    def computeVelTriangleLastStage(self):

        self.Vel_Tri_Last_Stage['u'] = self.Vel_Tri['u']
        self.Vel_Tri_Last_Stage['vu2'] = 0
        self.Vel_Tri_Last_Stage['vu1'] = self.Vel_Tri['vu3']
        self.Vel_Tri_Last_Stage['vm']  = self.Vel_Tri['vm']
        
        self.Vel_Tri_Last_Stage['wu2'] = self.Vel_Tri_Last_Stage['vu2'] - self.Vel_Tri_Last_Stage['u']
        self.Vel_Tri['v2'] = np.sqrt(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['w2'] = np.sqrt(self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)

        # Angles in radians
        self.Vel_Tri_Last_Stage['alpha1'] = self.Vel_Tri['alpha3'] 
        self.Vel_Tri_Last_Stage['alpha2'] = 0

        self.Vel_Tri_Last_Stage['beta1'] = self.Vel_Tri['beta3']
        self.Vel_Tri_Last_Stage['beta2'] = np.arctan(self.Vel_Tri['u']/self.Vel_Tri['vm'])
        
        a = self.Vel_Tri['u']*(1-self.R)
        
        for i in range(self.params['n_disc']):
      
            Vel_Tri = self.stages[-1].disc_Vel_Tri_S
            
            u = self.stages[-2].disc_Vel_Tri_R['u'][i]
            R = Vel_Tri['R'][i]
            psi = Vel_Tri['psi'][i]
            phi = Vel_Tri['phi'][i]
                
            # Inlet Absolute velocities 
            Vel_Tri['vu1'][i] = self.stages[-2].disc_Vel_Tri_R['vu2'][i]
            Vel_Tri['vm1'][i] = Vel_Tri['vm'][i] = vm = self.stages[-2].disc_Vel_Tri_R['vm'][i]   # T51: inlet vm1
            Vel_Tri['v1'][i]  = self.stages[-2].disc_Vel_Tri_R['v2'][i]

            # Inlet Relative velocities 
            Vel_Tri['wu1'][i] = self.stages[-2].disc_Vel_Tri_R['wu2'][i]
            Vel_Tri['w1'][i]  = self.stages[-2].disc_Vel_Tri_R['w2'][i]
            
            # Outlet Absolute velocities 
            Vel_Tri['vu2'][i] = vu2 = 0
            Vel_Tri['v2'][i]  = np.sqrt(vu2**2+vm**2)

            # Outlet Relative velocities 
            Vel_Tri['wu2'][i] = wu2 = vu2 - u
            Vel_Tri['w2'][i]  = np.sqrt(wu2**2+vm**2)

            Vel_Tri['alpha1'][i] = self.stages[-2].disc_Vel_Tri_R['alpha2'][i]
            Vel_Tri['alpha2'][i] = np.arctan(vu2/vm)
    
            Vel_Tri['beta1'][i] = self.stages[-2].disc_Vel_Tri_R['beta2'][i]
            Vel_Tri['beta2'][i] = np.arctan(wu2/vm)
    
        return 
    
    def computeBladeRow(self,stage_index,row_type):
        stage = self.stages[stage_index]
        
        self.curr_stage_index = stage_index

        if row_type == 'S': # Stator 
                        
            h_out_guess = stage.static_states['H'][1] - self.Dh0Stage/2
            h_out_guess_disc = np.array(stage.static_states_disc['H'][1]) - self.Dh0Stage/2
            
            self.AS.update(CP.HmassSmass_INPUTS, h_out_guess, stage.static_states['S'][1])
            pout_guess = self.AS.p()
            pout_guess_disc = np.full(len(h_out_guess_disc), pout_guess)
            
            # Initial guess vector
            x0_disc = np.concatenate(([h_out_guess], [pout_guess], h_out_guess_disc,pout_guess_disc))*1e-5
            
            res = 1
            x_in = x0_disc

            c = 0

            while res > 1e-6:

                if c > 100:
                    # 2026-12-15: raise instead of exit() (SystemExit is not caught by
                    # 'except Exception' and exit() closed Python / Spyder)
                    raise RuntimeError("blade row fixed point not converged in 100 iterations")
                    
                x_out = self.stator_blade_row_system(x_in)
                
                res_vec = abs((x_in - x_out)/x_out)
                res = sum(res_vec)
                
                x_in = (1-self.params['damping'])*x_in + self.params['damping'] * x_out 

                c += 1
            
            self.stator_blade_row_system(x_out)
            
            if stage.total_states['S'][2] < stage.total_states['S'][1]:
                print("Entropy decrease")
                # 2026-12-15: raise instead of exit() (SystemExit is not caught by
                # 'except Exception' and exit() closed Python / Spyder)
                raise RuntimeError("entropy decrease in the blade row")
            
        else: # Rotor 
                    
            h_out_guess = stage.static_states['H'][2] - self.Dh0Stage/2
            h_out_guess_disc = np.array(stage.static_states_disc['H'][2]) - self.Dh0Stage/2
            
            self.AS.update(CP.HmassSmass_INPUTS, h_out_guess, stage.static_states['S'][2])
            pout_guess = self.AS.p()
            pout_guess_disc = np.full(len(h_out_guess_disc), pout_guess)

            # Initial guess vector
            x0_disc = np.concatenate(([h_out_guess], [pout_guess], h_out_guess_disc,pout_guess_disc))*1e-5

            res = 1
            x_in = x0_disc
            
            c = 0
            
            while res > 1e-6:

                if c > 100:
                    # 2026-12-15: raise instead of exit() (SystemExit is not caught by
                    # 'except Exception' and exit() closed Python / Spyder)
                    raise RuntimeError("blade row fixed point not converged in 100 iterations")

                x_out = self.rotor_blade_row_system(x_in) 

                res_vec = abs((x_in - x_out)/x_out)
                res = sum(res_vec)
                
                x_in = (1-self.params['damping'])*x_in + self.params['damping'] * x_out 
            
                c += 1
            
            self.rotor_blade_row_system(x_out)
            
            if stage.total_states['S'][3] < stage.total_states['S'][2]:
                print("Entropy decrease")
                # 2026-12-15: raise instead of exit() (SystemExit is not caught by
                # 'except Exception' and exit() closed Python / Spyder)
                raise RuntimeError("entropy decrease in the blade row")
            
        return
            
    def computeRepeatingStages(self):
        
        for i in range(int(self.nStages)):
            if i == 0:
                self.computeBladeRow(i, 'S')
                self.computeBladeRow(i, 'R')
            else:
                self.stages[i].static_states.loc[1] = self.stages[i-1].static_states.loc[3]
                self.stages[i].static_states_disc.loc[1] = self.stages[i-1].static_states_disc.loc[3]
                
                self.computeBladeRow(i, 'S')
                self.computeBladeRow(i, 'R')
            
            self.r_tip.append(self.r_m + self.stages[i].h_blade_S/2)
            self.r_hub.append(self.r_m - self.stages[i].h_blade_S/2)
            self.r_hub_tip.append(self.r_hub[-1]/self.r_tip[-1])
            self.r_ratio2.append((self.r_tip[-1]/self.r_hub[-1])**2)
        
            self.r_tip.append(self.r_m + self.stages[i].h_blade_R/2)
            self.r_hub.append(self.r_m - self.stages[i].h_blade_R/2)
            self.r_hub_tip.append(self.r_hub[-1]/self.r_tip[-1])
            self.r_ratio2.append((self.r_tip[-1]/self.r_hub[-1])**2)
            
        return
    
    def computeLastStage(self):
        # 2026-12-16n (Basile: sigma of the de-swirl stator via D_eq, D_eq < 1.7): solidity from Lieblein's
        # D_eq at the target params['D_eq_deswirl'] (default 1.7), at least the repeating-stator solidity
        # inlet angles: mean line and discs, = outlet angles alpha2 of the last rotor (stages[-2])
        self.stages[-1].sigma_S = self.deswirl_solidity(
            [self.Vel_Tri_Last_Stage['alpha1']] + list(self.stages[-2].disc_Vel_Tri_R['alpha2']),
            self.Vel_Tri_Last_Stage['alpha2'], self.solidityStator, self.params.get('D_eq_deswirl', 1.7),
            sigma_max=self.params.get('sigma_deswirl_max', 2.0))   # cap 2026-12-16o; 2 (2026-12-17i, Basile)
        self.stages[-1].static_states.loc[1] = self.stages[-2].static_states.loc[3]
        self.stages[-1].static_states_disc.loc[1] = self.stages[-2].static_states_disc.loc[3]
                
        stage = self.stages[-1]
        
        h_out_guess = stage.static_states['H'][1] - self.Dh0Stage/2
        h_out_guess_disc = np.array(stage.static_states_disc['H'][1]) - self.Dh0Stage/2
        
        self.AS.update(CP.HmassSmass_INPUTS, h_out_guess, stage.static_states['S'][1])
        pout_guess = self.AS.p()
        pout_guess_disc = np.full(len(h_out_guess_disc), pout_guess)
        
        # Initial guess vector
        x0_disc = np.concatenate(([h_out_guess], [pout_guess], h_out_guess_disc,pout_guess_disc))*1e-5
            
        res = 1
        x_in = x0_disc

        c = 0

        while res > 1e-6:

            if c > 100:
                # 2026-12-15: raise instead of exit() (SystemExit is not caught by
                # 'except Exception' and exit() closed Python / Spyder)
                raise RuntimeError("blade row fixed point not converged in 100 iterations")

            x_out = self.last_blade_row_system(x_in) 
            
            res_vec = abs((x_in - x_out)/x_out)
            res = sum(res_vec)
            
            x_in = (1-self.params['damping'])*x_in + self.params['damping'] * x_out 
        
            c += 1

        self.last_blade_row_system(x_out)
        stage.n_blade_S = round(stage.n_blade_S)   # 2026-12-16l: rounded after convergence

        # 2026-12-16m (Basile: "Calcule ceci dans C aussi"): geometry of the de-swirl stator as in A
        # (T17 h, k, l), from the last-stage triangle: curvature radius, inlet / outlet Mach, Salah gauging
        # angle, throat, trailing-edge thickness, deviation and metal angles. Not used by the loss
        # (compressor correlation, Lieblein + Cohen, as in A). M1_S, M2_S enter max_Mach (as in A).
        VL = self.Vel_Tri_Last_Stage
        camber = VL['alpha2'] - VL['alpha1']
        stage.R_c_S = self.curvature_radius(stage.chord_S, camber)
        stage.M1_S = np.sqrt(VL['vm']**2 + VL['vu1']**2)/stage.static_states['A'][1]
        stage.M2_S = np.sqrt(VL['vm']**2 + VL['vu2']**2)/stage.static_states['A'][2]
        stage.beta_g_S = self.gauging_angle_salah(VL['alpha2'], stage.M2_S, stage.pitch_S, stage.R_c_S, 'S')
        stage.o_S = np.sin(stage.beta_g_S)*stage.pitch_S
        stage.t_TE_S = self.params['t_TE_o']*stage.o_S
        stage.xhi_S1 = VL['alpha1']
        self.compute_deviation_stator(stage)
        stage.xhi_S2 = VL['alpha2'] - stage.delta_S
        
        return
    
    # ---------------- Blade sections (2026-12-17n) --------------------------------------------------------

    def compute_blade_geometry(self, n_points=40, stack="centroid"):
        """
        Blade sections of the final design on every disc radius (2026-12-17n, Basile: "le design 3D utilise
        l'equilibre radial afin de deriver des geometries d'aubage qui peuvent ensuite etre validees par de la CFD").
        Call after design() (or design_system(x)); results in self.blade_geometry.

        Repeating stators and rotors: eleven-parameter airfoil of Pritchard (ASME 85-GT-219, 1985;
        correlations/turbomachinery/blade_geometry/pritchard.py) on the cylinder of each disc radius r_i:
          - N_B: rounded blade count of the row, pitch s_i = 2 pi r_i / N_B;
          - inlet blade angle = inlet flow angle of the disc (zero incidence): stator alpha1, rotor beta1 (relative);
          - throat o_i = s_i sin(beta_g,i), beta_g,i from gauging_angle_salah as in the disc loss model (mean pitch,
            circular-arc radius of the disc chord and turning): the Ainley-Mathieson outlet-angle correlation of the
            loss model gives the outlet FLOW angle from this throat;
          - exit blade (metal) angle from the throat with Pritchard's throat rule o = s cos(beta_out) - 2 R_TE
            (Fig. 18) solved for beta_out, sign of the outlet flow angle: the deviation flow - metal is the one of
            the Ainley-Mathieson correlation (taking the flow angle as metal angle with this throat gives no
            section: the exit half-wedge iteration fails);
          - a row turning from a negative to a positive angle is built with the opposite angles and mirrored
            (y -> -y);
          - R_TE = t_TE / 2 with t_TE of the loss model (stator: stage.t_TE_S; rotor: t_TE_o pitch_R sin(beta_g,i),
            as in rotor_blade_row_system);
          - chord = disc chord of the loss model (Re_min); params['blade_match_t_max'] True (default): c_x and c_t
            (stagger) solved so that t_max / chord = t_blade / chord of the stress check of the row
            (compute_stator_t_max / compute_rotor_t_max, mean-line value used on every disc); False: c_x solved for
            the chord with Pritchard's default tangential chord (d(beta)/dx constant);
          - parameters to give in params (no usable default in Pritchard 1985; scalar or dict {'S': .., 'R': ..}):
              blade_wedge_in         : inlet half-wedge angle eps_in [deg];
              blade_LE_blockage      : inlet percent blockage 2 R_LE / (s cos beta_in) 100 [%] (eq. 25);
              blade_unguided_turning : unguided turning zeta [deg] (the listing default 0.0001 deg fails: the exit
                                       half-wedge starts at zeta / 2, below its 0.001 deg failure limit).
        De-swirl stator (last row): NACA 65-(C_l0)10 sections (naca65.py) at the design point of the cascade data
        of NACA RM L51G31 (Fig. 111): C_l0 from the design turning alpha1 -> alpha2 = 0 at the solidity of the disc
        sigma_i = chord / s_i, stagger = |alpha1| - alpha_d (sign of alpha1); thickness ratio
        params['deswirl_t_c'] (default 0.10, the tested 65-010 thickness). Outside the data (|alpha1| outside
        [30, 70] deg, sigma outside [0.5, 1.5], turning above the tested cambers) the section is not built and the
        reason is stored.
        Every section is a dict(r, N_B, section or None, error, ...); sections of a row are stacked on their
        centroid (stack_sections, 'centroid', 'le' or 'te') in 3D coordinates (X axial, Y, Z; m).
        """
        p = self.params
        for key in ("blade_wedge_in", "blade_LE_blockage", "blade_unguided_turning"):
            if key not in p:
                raise KeyError(f"compute_blade_geometry: params['{key}'] is required (no default in Pritchard 1985)")
        get = lambda key, row, default=None: (p.get(key, default)[row] if isinstance(p.get(key, default), dict)
                                              else p.get(key, default))
        n_disc = p['n_disc']
        geo = {'stages': [], 'deswirl': None}

        for stage in self.stages[:-1]:
            rows = {}
            for row in ('S', 'R'):
                V = stage.disc_Vel_Tri_S if row == 'S' else stage.disc_Vel_Tri_R
                N_B = int(round(stage.n_blade_S if row == 'S' else stage.n_blade_R))
                pitch_m = stage.pitch_S if row == 'S' else stage.pitch_R
                pos = 2 if row == 'S' else 3
                sections = []
                for i in range(n_disc):
                    r = V['r'][i]
                    if row == 'S':
                        a_in, a_out = V['alpha1'][i], V['alpha2'][i]
                        chord = stage.disc_chord_S[i]
                        M_out = V['v2'][i]/stage.static_states_disc['A'][pos][i]
                    else:
                        a_in, a_out = V['beta1'][i], V['beta2'][i]
                        chord = stage.disc_chord_R[i]
                        M_out = V['w2'][i]/stage.static_states_disc['A'][pos][i]
                    R_c = self.curvature_radius(chord, a_out - a_in)
                    beta_g = self.gauging_angle_salah(a_out, M_out, pitch_m, R_c, row)
                    s_i = 2*np.pi*r/N_B
                    throat = s_i*np.sin(beta_g)
                    t_TE = stage.t_TE_S if row == 'S' else p['t_TE_o']*pitch_m*np.sin(beta_g)
                    b_in = np.degrees(a_in)
                    cos_metal = (throat + t_TE)/s_i   # Pritchard: o = s cos(beta_out) - 2 R_TE, R_TE = t_TE / 2
                    b_out = np.sign(a_out)*np.degrees(np.arccos(cos_metal)) if 0 < cos_metal < 1 else np.nan
                    entry = dict(r=r, N_B=N_B, chord=chord, throat=throat, R_TE=t_TE/2, beta_in=b_in,
                                 beta_out_flow=np.degrees(a_out), beta_out=b_out,
                                 deviation=np.degrees(a_out) - b_out, section=None, error=None)
                    mirrored = b_in < b_out
                    entry['mirrored'] = mirrored
                    if mirrored:
                        b_in, b_out = -b_in, -b_out
                    t_max_c = (stage.t_blade_S/stage.chord_S if row == 'S' else stage.t_blade_R/stage.chord_R)
                    entry['t_max_c_stress'] = t_max_c
                    try:
                        R_LE = edge_radius_from_blockage(get('blade_LE_blockage', row), r, N_B, b_in)
                        kw = dict(throat=throat, zeta=get('blade_unguided_turning', row), n_points=n_points)
                        if p.get('blade_match_t_max', True):
                            sec = pritchard_section_chord_tmax(chord, t_max_c, r, N_B, b_in, get('blade_wedge_in', row),
                                                               b_out, R_LE, t_TE/2, **kw)
                        else:
                            sec = pritchard_section_chord(chord, r, N_B, b_in, get('blade_wedge_in', row), b_out, R_LE,
                                                          t_TE/2, **kw)
                        entry['section'] = mirror(sec) if mirrored else sec
                        entry['R_LE'] = R_LE
                    except Exception as e:
                        entry['error'] = f"{type(e).__name__}: {e}"
                    sections.append(entry)
                rows[row] = sections
            geo['stages'].append(rows)

        # de-swirl stator: NACA 65 at the RM L51G31 design point
        stage = self.stages[-1]
        V = stage.disc_Vel_Tri_S
        N_B = int(round(stage.n_blade_S))
        t_c = p.get('deswirl_t_c', 0.10)
        sections = []
        for i in range(n_disc):
            r = V['r'][i]
            s_i = 2*np.pi*r/N_B
            sigma_i = stage.chord_S/s_i
            b1, b2 = np.degrees(V['alpha1'][i]), np.degrees(V['alpha2'][i])
            entry = dict(r=r, N_B=N_B, chord=stage.chord_S, sigma=sigma_i, beta_in=b1, beta_out=b2, t_c=t_c,
                         section=None, error=None)
            try:
                d = naca65_design(b1, b2, sigma_i)
                entry.update(Cl0=d['Cl0'], alpha_d=d['alpha_d'], stagger=d['stagger'])
                entry['section'] = naca65_cascade_section(d['Cl0'], d['stagger'], stage.chord_S, t_c=t_c, n=2*n_points)
            except Exception as e:
                entry['error'] = f"{type(e).__name__}: {e}"
            sections.append(entry)
        geo['deswirl'] = sections

        # stacking (valid sections only)
        def stack_row(entries):
            ok = [e for e in entries if e['section'] is not None]
            return stack_sections([e['section'] for e in ok], [e['r'] for e in ok], stack) if ok else []
        for rows in geo['stages']:
            rows['S_3D'] = stack_row(rows['S'])
            rows['R_3D'] = stack_row(rows['R'])
        geo['deswirl_3D'] = stack_row(geo['deswirl'])

        self.blade_geometry = geo
        return geo

    def plot_blade_sections(self, stage_index=0, fontsize=12):
        """Sections of the stator and rotor of a stage (hub to tip discs) and of the de-swirl stator, on their
        cylinders (x axial, y tangential), after compute_blade_geometry (2026-12-17n)."""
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
                    ax.plot(np.asarray(x)*1e3, np.asarray(y)*1e3, lw=1, color=plt.cm.viridis(k/max(len(entries) - 1, 1)),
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

    def design_system(self, x):
        """
        Design for the particle x with a work consistent with the imposed pressures (T48 option b,
        2026-12-15, as the 1D model). inputs['W_dot'] [W] is only the FIRST GUESS: the work per unit
        mass Dh0 [J/kg] is iterated until the mean outlet static pressure equals p_ex within
        params['p_match_tol'] (default 1e-3): pass 2 adds (p_out - p_ex) / rho_out (v dp), then secant
        steps. The number of stages of pass 1 is kept. Returns the objective of the last pass.
        """
        tol = self.params.get('p_match_tol', 1e-3)
        max_passes = 10
        p_ex = self.inputs['p_ex']

        # Pass 1: first guess of the work, number of stages free
        self.Dh0_pass = self.inputs['W_dot']/self.inputs['mdot']
        self.nStages_frozen = None
        obj = self.design_system_one_pass(x)
        self.n_Dh0_passes = 1

        if obj < 10000:
            self.nStages_frozen = self.nStages
            Dh0_old = self.Dh0_pass
            p_out_old = self.stages[-1].static_states['P'][2]

            # Pass 2: add the work of the missing expansion (v dp at the outlet)
            rho_out = self.stages[-1].static_states['D'][2]
            self.Dh0_pass = Dh0_old + (p_out_old - p_ex)/rho_out
            converged = abs(p_out_old - p_ex)/p_ex < tol

            while not converged and self.n_Dh0_passes < max_passes:
                if self.Dh0_pass <= 0:
                    obj = 10000
                    break
                obj = self.design_system_one_pass(x)
                self.n_Dh0_passes += 1
                if obj >= 10000:
                    break
                p_out = self.stages[-1].static_states['P'][2]
                converged = abs(p_out - p_ex)/p_ex < tol
                if converged:
                    break

                # Secant step on p_out(Dh0)
                slope = (p_out - p_out_old)/(self.Dh0_pass - Dh0_old)
                if slope == 0:
                    break
                Dh0_old = self.Dh0_pass
                p_out_old = p_out
                self.Dh0_pass = self.Dh0_pass - (p_out - p_ex)/slope

        self.Dh0 = self.Dh0_pass

        # Allowable designs (moved here from the pass, so that each particle is recorded once)
        if obj < 10000:
            self.allowable_positions.append(
                {
                    'position' :  [self.psi, self.phi, self.R, self.M_1st, self.params['Re_min']],
                    'Omega' : self.params['Omega'],
                    'eta_is' : self.eta_is,
                    'nStages' : self.nStages,
                    'W_dot' : self.W_dot,
                    'p0_out' : self.stages[-1].static_states['P'][2],
                })

        return obj

    def design_system_one_pass(self, x):
        # try:
            """One design pass with the work per unit mass self.Dh0_pass [J/kg] (set by design_system)."""
            # print(x)   (2026-12-15: silenced, one line per PSO iteration instead)
            
            self.reset()
            
            self.psi = x[0]
            self.phi = x[1]
            self.R = x[2]
            self.M_1st = x[3]
            self.params['Re_min'] = x[4]
                                    
            self.r_tip = []
            self.r_hub = []
            self.r_hub_tip = []
            self.r_ratio2 = []
            
            # First Stator Instanciation
            self.stages.append(self.stage(self.fluid, self.params['n_disc']))
            self.stages[0].update_total_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
            
            for i in range(self.params['n_disc']):
                self.stages[0].update_total_AS_disc(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1, i)                
            
            "------------- 1) Isentropic Expansion Calculation -----------------------------------------------" 
            s_in = self.stages[0].total_states['S'][1]
            self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], s_in)
            
            h_is_ex = self.AS.hmass()
            Dh0s = self.stages[0].total_states['H'][1] - h_is_ex
            
            # Work per unit mass of this pass, set by design_system (T48, 2026-12-15)
            Dh0 = self.Dh0_pass
            
            self.eta_is = Dh0/Dh0s
            
            "------------- 2) Velocity Triangle Computation (+ Solodity) -------------------------------------" 
            self.computeVelTriangle()
            
            self.solidityStator = 2*np.cos(self.Vel_Tri['alpha2'])/np.cos(self.Vel_Tri['alpha1'])*np.sin(abs(self.Vel_Tri['alpha2']-self.Vel_Tri['alpha1']))/self.params['Zweifel']
            self.solidityRotor  = 2*np.cos(self.Vel_Tri['beta3'])/np.cos(self.Vel_Tri['beta2'])*np.sin(abs(self.Vel_Tri['beta3']-self.Vel_Tri['beta2']))/self.params['Zweifel']
            
            "------------- 3) Guess u from vMax (subsonic flow)  ---------------------------------------------" 
            
            # 2026-12-16 (Basile: M_1st is imposed on the FIRST stage; T24 revisited): u such that the
            # largest blade-row exit Mach of the first stage max(v2/a2, w3/a3) = M_1st, speeds of sound
            # at the first stator / rotor outlets. Was: max(v2, w3) = M_1st * a(isentropic exhaust state),
            # i.e. ~ the Mach of the LAST stage (first stage 15 - 20 % lower).
            h01 = self.stages[0].total_states['H'][1]
            self.Vel_Tri['u'] = self.u_from_first_stage_Mach(self.M_1st, h01, s_in, Dh0s)
            
            "------------- 4) Compute number of stage + recompute u  -----------------------------------------" 
            
            # Compute required number of stages based on assumed u
            Dh0Stage = self.psi * self.Vel_Tri['u']**2
            # Number of stages: from the first pass, then kept (T48, 2026-12-15)
            if self.nStages_frozen is None:
                # T23 (2026-12-15): at least one stage (round() could give 0 -> division by zero)
                self.nStages = max(1, int(round(Dh0/Dh0Stage)))
            else:
                self.nStages = self.nStages_frozen
            
            for i in range(self.nStages-1):
                self.stages.append(self.stage(self.fluid, self.params['n_disc']))
            
            # Recompute u based on the number of stages to satisfy the work. As r_m is constant, u is contant accross stages
            self.Dh0Stage = Dh0/self.nStages
            self.Vel_Tri['u'] = np.sqrt(self.Dh0Stage/self.psi)
            # first-stage Mach after the rounding of the number of stages (differs from M_1st) [-]
            self.M_1st_actual = self.first_stage_exit_Mach(self.Vel_Tri['u'], h01, s_in)
    
            self.omega_rads = self.params['Omega']*(2*np.pi)/60
            self.r_m = self.Vel_Tri['u']/self.omega_rads    
            
            for stage in self.stages:
                stage.disc_Vel_Tri_S['u'] = np.zeros(self.params['n_disc'])
                stage.disc_Vel_Tri_R['u'] = np.zeros(self.params['n_disc'])

                stage.disc_Vel_Tri_S['psi'] = np.zeros(self.params['n_disc'])
                stage.disc_Vel_Tri_R['psi'] = np.zeros(self.params['n_disc'])
                
                stage.disc_Vel_Tri_S['phi'] = np.zeros(self.params['n_disc'])
                stage.disc_Vel_Tri_R['phi'] = np.zeros(self.params['n_disc'])
                
                stage.disc_Vel_Tri_S['R'] = np.zeros(self.params['n_disc'])
                stage.disc_Vel_Tri_R['R'] = np.zeros(self.params['n_disc'])

                stage.disc_Vel_Tri_S['r'] = np.zeros(self.params['n_disc'])
                stage.disc_Vel_Tri_R['r'] = np.zeros(self.params['n_disc'])
        
            "------------- 5) Compute complete velocity triangles and exit losses ----------------------------" 
    
            # Compute velocity triangle with the value of u
            self.Vel_Tri['vm'] = self.Vel_Tri['vmOverU'] * self.Vel_Tri['u']

            self.Vel_Tri['vu2'] = self.Vel_Tri['vu2OverU'] * self.Vel_Tri['u']
            self.Vel_Tri['v2'] = np.sqrt(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)
            self.Vel_Tri['wu2'] = self.Vel_Tri['wu2OverU'] * self.Vel_Tri['u']
            self.Vel_Tri['w2'] = np.sqrt(self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)
            
            self.Vel_Tri['vu3'] = self.Vel_Tri['vu3OverU'] * self.Vel_Tri['u']
            self.Vel_Tri['wu3'] = self.Vel_Tri['wu3OverU'] * self.Vel_Tri['u']
            
            self.Vel_Tri['vu1'] = self.Vel_Tri['vu3']
            self.Vel_Tri['v1'] = self.Vel_Tri['v3'] = np.sqrt(self.Vel_Tri['vu1']**2 + self.Vel_Tri['vm']**2)
            self.Vel_Tri['wu1'] = self.Vel_Tri['wu3']
            self.Vel_Tri['w1'] = self.Vel_Tri['w3'] = np.sqrt(self.Vel_Tri['wu1']**2 + self.Vel_Tri['vm']**2)
    
            self.exit_loss = (self.Vel_Tri['vm']**2+self.Vel_Tri['vu3']**2)/2
            self.exit_loss_W = self.exit_loss*self.inputs['mdot']
    
            "------------- 6) Compute repeating stages ------------------------" 
    
            # T11 (2026-12-15): the first stator receives the swirl vu1 = vu3 (repeating stage), as
            # assumed in the stator (h0in = h_in + (vu1^2 + vm^2)/2): h_in = h0 - v1^2/2 (mean-line
            # value, also used for every disc; was h0 - vm^2/2)
            h_in = self.stages[0].total_states['H'][1] - (self.Vel_Tri['vu1']**2 + self.Vel_Tri['vm']**2)/2
            self.stages[0].update_static_AS(CP.HmassSmass_INPUTS, h_in, s_in, 1)
    
            for i in range(self.params['n_disc']):
                self.stages[0].update_static_AS_disc(CP.HmassSmass_INPUTS, h_in, s_in, 1, i)   
    
            try:
                self.computeRepeatingStages()        
            except Exception:   # T26 (2026-12-15)
                print("Error in stages")
                obj = 10000
                return obj
            
            "------------- 7) Compute rotation speed and number of blades per stage ---------------------------" 
        
            self.n_blade = []
    
            for stage in self.stages:
    
                  stage.n_blade_S = round(2*np.pi*self.r_m/stage.pitch_S)
                  self.n_blade.append(stage.n_blade_S)
    
                  stage.n_blade_R = round(2*np.pi*self.r_m/stage.pitch_R)
                  self.n_blade.append(stage.n_blade_R)
                     
            "------------- 8) Add last redirecting stator stage -------------------------------------------------------------" 
        
            self.stages.append(self.stage(self.fluid, self.params['n_disc']))
            
            self.computeVelTriangleLastStage()
            
            try:
                self.computeLastStage()
            except Exception:   # T26 (2026-12-15)
                print("Error in last stage")
                obj = 10000
                return obj 

            "------------- 9) Compute main outputs -------------------------------------------------------------" 
            
            hin = self.stages[0].total_states['H'][1]
            hout = self.stages[-1].static_states['H'][2]
            # 2026-12-16j: work and total-to-static efficiency with the TOTAL outlet enthalpy h02 = h2 + v2^2 / 2
            # (de-swirl stator outlet, v2 = vm): W = mdot (h01 - h02), eta_ts = (h01 - h02) / (h01 - h2s).
            # Was h2 static: the outlet kinetic energy was counted as work (as T3 for the radial turbines).
            hout_total = self.stages[-1].total_states['H'][2]
            
            self.AS.update(CP.PSmass_INPUTS, self.stages[-1].static_states['P'][2], self.stages[0].static_states['S'][1])
    
            hout_s = self.AS.hmass()
            
            self.W_dot = self.inputs['mdot']*(hin-hout_total)
            self.eta_is = (hin - hout_total)/(hin - hout_s)   # total-to-static
    
            self.penalty_1 = max(self.r_hub_tip[0] - self.params['r_hub_tip_max'],0)*100
            self.penalty_2 = max(self.params['r_hub_tip_min'] - self.r_hub_tip[-1],0)*100
                     
            rel_p_m_dev = abs((self.inputs["p_ex"] - self.stages[-1].static_states['P'][2])/self.inputs["p_ex"])
            rel_p_dev = np.mean(abs((self.inputs["p_ex"] - np.array(self.stages[-1].static_states_disc['P'][2]))/self.inputs["p_ex"]))
            
            if rel_p_m_dev + rel_p_dev >= 1e-1:
                self.penalty_3 = (rel_p_m_dev + rel_p_dev)*10
                self.Pressure_Deviation_m = self.inputs["p_ex"] - self.stages[-1].static_states['P'][2]
                self.Pressure_Deviations = self.inputs["p_ex"] - np.array(self.stages[-1].static_states_disc['P'][2])
            else:
                self.penalty_3 = 0
                self.Pressure_Deviation_m = self.inputs["p_ex"] - self.stages[-1].static_states['P'][2]
                self.Pressure_Deviations = self.inputs["p_ex"] - np.array(self.stages[-1].static_states_disc['P'][2])

            # print(f"penalty_1, 2, 3 : {penalty_1, penalty_2, penalty_3}")
    
            self.penalty = self.penalty_1 + self.penalty_2 + self.penalty_3
    
            # 2026-12-16h: designs with a Mach number above params['M_max'] (default 0.9) are rejected
            self.M_max_design = self.max_Mach()
            if self.M_max_design > self.params.get('M_max', 0.9):
                return 10000
    
            if self.eta_is > 0 and self.eta_is <= 1:
                # T48 (2026-12-15): inputs['W_dot'] is no longer raised here (it is only the first
                # guess of design_system; the work is converged per particle)
                obj = -self.eta_is + self.penalty
            else:
                print("Bad eta_is")
                obj = 10000
    
            # Allowable designs are recorded in design_system, after the last pass (2026-12-15)
    
            return obj

    def report_pso_iteration(self, costs, etas, penalties):
        """
        Display of the PSO objective after each iteration (2026-12-15).
        costs: objective of each particle [-]; etas, penalties: eta_is and penalty of each particle
        (None when the design failed). Prints the best objective so far (with its eta_is and penalty),
        the best objective of this iteration and the number of valid designs (penalty 0).
        """
        self.pso_iteration += 1
        i_best = int(np.argmin(costs))
        best_now = costs[i_best]
        if best_now < self.pso_best_obj:
            self.pso_best_obj = best_now
            self.pso_best_eta = etas[i_best]
            self.pso_best_penalty = penalties[i_best]

        n_valid = 0
        for penalty in penalties:
            if penalty is not None and penalty < 1e-12:
                n_valid += 1

        if not self.pso_verbose:
            return
        if self.pso_best_eta is None:
            best_text = f"{self.pso_best_obj:.5f} (no successful design yet)"
        else:
            best_text = (f"{self.pso_best_obj:.5f} (eta_is {self.pso_best_eta:.4f}, "
                         f"penalty {self.pso_best_penalty:.3f})")
        # 2026-12-17l (Basile: "fais pareil pour la turbine C et la radiale", as turbine A in 2026-12-17k):
        # one status line, overwritten at each iteration (was one printed line per iteration).
        self.pso_status_text = (f"Iteration {self.pso_iteration:3d} | best objective {best_text} | "
                                f"best of this iteration {best_now:.5f} | valid designs {n_valid}/{len(costs)}")
        width = getattr(self, 'pso_status_len', 0)
        print("\r" + self.pso_status_text.ljust(width), end="", flush=True)
        self.pso_status_len = len(self.pso_status_text)

    def design(self, verbose=True):
        bounds = (np.array([
            self.params['psi_bounds'][0],
            self.params['phi_bounds'][0],
            self.params['R_bounds'][0],
            self.params['M_1_st_bounds'][0],
            self.params['Re_bounds'][0],
        ]),
        np.array([
            self.params['psi_bounds'][1],
            self.params['phi_bounds'][1],
            self.params['R_bounds'][1],
            self.params['M_1_st_bounds'][1],
            self.params['Re_bounds'][1],
        ]))
    
        def objective_wrapper(x):
            costs, etas, penalties = [], [], []
            for xi in x:
                # 2026-12-17l: the messages of a rejected particle ("Error in stages", "Error in last
                # stage") are not printed during the PSO (they broke the status line); the rejected
                # particles are counted in "valid designs"
                with contextlib.redirect_stdout(io.StringIO()):
                    c = self.design_system(xi)
                costs.append(c)
                # eta_is and penalty of this particle, for the display
                if c < 10000:
                    etas.append(self.eta_is)
                    penalties.append(self.penalty)
                else:
                    etas.append(None)
                    penalties.append(None)
            self.report_pso_iteration(costs, etas, penalties)
            return np.asarray(costs, dtype=float)

        # Initialize the optimizer. Stop: the best cost changes by less than ftol (relative) during
        # ftol_iter = 5 iterations (former patience), or 20 iterations.
        optimizer = ps.single.GlobalBestPSO(
            n_particles=10,
            dimensions=5,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=bounds,
            ftol=1e-3,
            ftol_iter=5,
        )

        self.allowable_positions = []

        # Display of the objective at each iteration (report_pso_iteration)
        self.pso_verbose = verbose
        self.pso_iteration = 0
        self.pso_best_obj = np.inf
        self.pso_best_eta = None
        self.pso_best_penalty = None
        self.pso_status_len = 0            # 2026-12-17l: status line overwritten in place

        # One optimize() call (T49, 2026-12-15): repeated optimize(iters=1) calls reset the
        # personal bests of the particles.
        optimizer.optimize(objective_wrapper, iters=20, verbose=False)
        if verbose and self.pso_status_len:
            print()                        # 2026-12-17l: end the status line
        self.best_pos = optimizer.swarm.best_pos

        self.design_system(self.best_pos)
        
        "------------- Print Main Results -------------------------------------------------------------" 
        
        print(f"Parameters : {self.psi, self.phi, self.R, self.params['Re_min'], self.M_1st}")
        # print(f"Associated penalties : {best_penalties}")
        
        print(f"Turbine mean radius: {self.r_m} [m]")
        print(f"Turbine rotation speed: {self.params['Omega']} [RPM]")
        print(f"Turbine number of stage : {self.nStages} [-]")
        print(f"Turbine total-to-static efficiency : {self.eta_is} [-]")        
        print(f"Turbine Generation : {self.W_dot} [W]")        
        
        return 

if __name__ == "__main__":   # G51 (2026-12-14): the script runs only when executed, not on import
    case_study = "Salah_Case"

    if case_study == 'Cuerva':

        Turb = AxialTurbineMeanLineDesign('Cyclopentane')
    
        Turb.set_inputs(
            mdot = 46.18, # kg/s
            W_dot = 4500*1e3, # W
            p0_su = 1230*1e3, # Pa
            T0_su = 273.15 + 158, # K
            p_ex = 78300, # Pa
            Mmax = 0.8 # [-]
            )
    
        Turb.set_parameters(
            Zweifel = 0.8, # [-]
            Re_min = 5e5, # [-]
            AR_min = 1, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.6, # [-]
            r_m_bounds = [0.4,0.5], # [m]
            psi_bounds = [0.9,1.4], # [-]
            phi_bounds = [0.4,0.6], # [-] 
            R_bounds = [0.49,0.51], # [-]
            n_disc = 10, # [-]
            damping = 0.5 # [-] 
            )

    elif case_study == 'Zorlu':
    
        Turb = AxialTurbineMeanLineDesign('Cyclopentane')

        Turb.set_inputs(
            mdot = 34.51, # kg/s
            W_dot = 2506000, # W
            p0_su = 767800, # Pa
            T0_su = 273.15 + 131, # K
            p_ex = 82000, # Pa
            Mmax = 0.8 # [-]
            )
    
        Turb.set_parameters(
            Zweifel = 0.8, # [-]
            Re_min = 1e6, # [-] # 5e5, # [-]
            AR_min = 1, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.6, # [-]
            r_m_bounds = [0.16,0.4], # [m]
            psi_bounds = [0.8,1.4], # [-]
            phi_bounds = [0.5,0.7], # [-] 
            R_bounds = [0.49,0.51], # [-]
            n_disc = 10, # [-]
            damping = 0.5 # [-]
            )
    
    elif case_study == 'TCO2_ORC':

        Turb = AxialTurbineMeanLineDesign('CO2')

        Turb.set_inputs(
            mdot = 5*100, # kg/s
            W_dot = 5*4.69*1e6, # W
            p0_su = 140*1e5, # Pa
            T0_su = 273.15 + 121, # K
            p_ex = 39.8*1e5, # Pa
            )
    
        Turb.set_parameters(
            Omega = 3000, # [RPM]
            Zweifel = 0.8, # [-]
            AR_min = 0.8, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.6, # [-]
            # 2026-12-15 'o': was [3e6, 9e6]; after T50 + T19 + T54 the chords set by Re were too short
            # for the gas-bending check (0 valid design in 40 random ones; 13 with [9e6, 3e7])
            Re_bounds = [9*1e6,3*1e7], # [-]
            psi_bounds = [1,2.5], # [-] : 2026-12-17m (Basile), was [1.5,2.5]: 0/40 valid designs with the full radial equilibrium
            phi_bounds = [0.4,1], # [-] : 2026-12-17m (Basile), was [0.4,0.6]; same bounds as Salah_Case and turbine A
            R_bounds = [0.45,0.55], # [-]
            M_1_st_bounds = [0.3, 0.5], # [-]
            damping = 0.2, # [-]
            delta_tip = 0.4*1e-3, # [m] : tip clearance
            N_lw = 0, # [-] : Number of lashing wires
            D_lw = 0, # [m] : Diameter of lashing wires
            e_blade = 0.002*1e-3, # [m] : blade roughness
            n_disc = 5, # [-]
            t_TE_o = 0.05, # [-] : trailing edge to throat opening ratio
            )

    elif case_study == 'Salah_Case':

        Turb = AxialTurbineMeanLineDesign('CO2')

        Turb.set_inputs(
            mdot = 655.18, # kg/s
            W_dot = 100*1e6, # W
            p0_su = 250*1e5, # Pa
            T0_su = 923, # K
            p_ex = 100*1e5, # Pa
            )
    
        Turb.set_parameters(
            Omega = 3000, # [RPM]
            Zweifel = 0.8, # [-]
            AR_min = 0.8, # [-]
            r_hub_tip_max = 0.95, # [-]
            r_hub_tip_min = 0.6, # [-]
            Re_bounds = [3*1e6,9*1e6], # [-]
            psi_bounds = [1,2.5], # [-]
            phi_bounds = [0.4,1], # [-] 
            R_bounds = [0.45,0.55], # [-]
            M_1_st_bounds = [0.3, 0.5], # [-]
            damping = 0.2, # [-]
            delta_tip = 0.4*1e-3, # [m] : tip clearance
            N_lw = 0, # [-] : Number of lashing wires
            D_lw = 0, # [m] : Diameter of lashing wires
            e_blade = 0.002*1e-3, # [m] : blade roughness
            n_disc = 5, # [-]
            t_TE_o = 0.05, # [-] : trailing edge to throat opening ratio
            )

    Turb.design()

    try:
        Turb.plot_geometry()
        Turb.plot_n_blade()
        Turb.plot_radius_verif()
        Turb.plot_Mollier()
    except Exception:
        print("Problem in the optimal design")
    
def scatter_r_m_Omega(Turb):
    
    r_m_values = []
    omega_values = []
    eta_is = []
    
    for position in Turb.allowable_positions:
        r_m_values.append(position['position'][-1])
        omega_values.append(position['Omega'])
        eta_is.append(position['eta_is'])
        
    colors = np.array(eta_is)    
    r_m_values = np.array(r_m_values)  
    omega_values = np.array(omega_values)  
    
    plt.scatter(r_m_values, omega_values, c=colors, cmap="viridis", alpha=0.7)
    plt.colorbar(label="Score")  # Add color legend
    plt.grid()
    plt.xlabel("r_m [m]")
    plt.ylabel("Omega [RPM]")
    plt.title("Means radius vs Rotation speed")
    plt.show()

    return

def scatter_r_m_phi(Turb):
    
    r_m_values = []
    phi_values = []
    eta_is = []
    
    for position in Turb.allowable_positions:
        r_m_values.append(position['position'][-1])
        phi_values.append(position['position'][1])
        eta_is.append(position['eta_is'])
        
    colors = np.array(eta_is)    
    r_m_values = np.array(r_m_values)  
    phi_values = np.array(phi_values)  
    
    plt.scatter(r_m_values, phi_values, c=colors, cmap="viridis", alpha=0.7)
    plt.colorbar(label="eta_is")  # Add color legend
    plt.grid()
    plt.xlabel("r_m [m]")
    plt.ylabel("phi [-]")
    plt.title("Mean radius vs flow coef")
    plt.show()

    return

def scatter_r_m_psi(Turb):
    
    r_m_values = []
    psi_values = []
    eta_is = []
    
    for position in Turb.allowable_positions:
        r_m_values.append(position['position'][-1])
        psi_values.append(position['position'][0])
        eta_is.append(position['eta_is'])
        
    colors = np.array(eta_is)    
    r_m_values = np.array(r_m_values)  
    psi_values = np.array(psi_values)  
    
    plt.scatter(r_m_values, psi_values, c=colors, cmap="viridis", alpha=0.7)
    plt.colorbar(label="eta_is")  # Add color legend
    plt.grid()
    plt.xlabel("r_m [m]")
    plt.ylabel("psi [-]")
    plt.title("Mean radius vs work coef")
    plt.show()

    return

def scatter_psi_phi(Turb):
    
    psi_values = []
    phi_values = []
    eta_is = []
    
    for position in Turb.allowable_positions:
        psi_values.append(position['position'][0])
        phi_values.append(position['position'][1])
        eta_is.append(position['eta_is'])
        
    colors = np.array(eta_is)    
    psi_values = np.array(psi_values)  
    phi_values = np.array(phi_values)  
    
    plt.scatter(psi_values, phi_values, c=colors, cmap="viridis", alpha=0.7)
    plt.colorbar(label="eta_is")  # Add color legend
    plt.grid()
    plt.xlabel("psi [-]")
    plt.ylabel("phi [-]")
    plt.title("'Smith diagram' for this application")
    plt.show()

    return

if __name__ == "__main__":   # G51 (2026-12-14): the script runs only when executed, not on import
    scatter_r_m_psi(Turb)

    scatter_r_m_phi(Turb)

    scatter_psi_phi(Turb)
