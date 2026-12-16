#!/usr/bin/python3

# --- loading libraries 

from connector.mass_connector import MassConnector
from correlations.turbomachinery.aungier_axial_turbine import aungier_loss_model

from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize, differential_evolution, least_squares, root
import pyswarms as ps

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import warnings
warnings.filterwarnings("ignore")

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
            
            Vel_Tri_args = ['u', 'psi', 'phi', 'R', 'r', 'vu1', 'v1', 'wu1', 'w1', 'vu2', 'vm', 'v2', 'wu2', 'w2', 'alpha1', 'alpha2', 'beta1', 'beta2']
            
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
        
        a = self.Vel_Tri['u']*(1-self.R)
        
        if blade_row_type == 'R':
            
            r_h = self.r_m - stage.h_blade_R/2
            
            for i in range(self.params['n_disc']):
                r_h = self.r_m - stage.h_blade_R/2
                stage.disc_Vel_Tri_R['r'][i] = r = r_h + (i+1/2)*stage.h_blade_R/self.params['n_disc']
                
                stage.disc_Vel_Tri_R['u'][i] = r*self.Vel_Tri['u']/self.r_m
                
                stage.disc_Vel_Tri_R['psi'][i] = self.psi * self.Vel_Tri['u']**2 / stage.disc_Vel_Tri_R['u'][i]**2
                stage.disc_Vel_Tri_R['R'][i] = 1-a/stage.disc_Vel_Tri_R['u'][i]
                
                if i == 0:
                    fact_1 = 2*(1-stage.disc_Vel_Tri_R['R'][0])**2 * (np.log(self.r_m/r_h) + self.psi/(2*(1-stage.disc_Vel_Tri_R['R'][0]))*(self.r_m/r_h)*(self.r_m/r_h - 1))
                    stage.disc_Vel_Tri_R['phi'][i] = np.sqrt((self.phi*self.r_m/r_h)**2 + fact_1)
                else:
                    fact_1 = 2*(1-stage.disc_Vel_Tri_R['R'][0])**2 * (np.log(r/r_h) + stage.disc_Vel_Tri_R['psi'][i]/(2*(1-stage.disc_Vel_Tri_R['R'][0]))*(r/r_h)*(r/r_h - 1))
                    # T53 (2026-12-15): (vm/u_h)^2 at this disc; <= 0 means the vortex law gives no
                    # meridional flow there (was: sqrt of a negative number -> NaN sent to CoolProp)
                    phi_h_squared = stage.disc_Vel_Tri_R['phi'][0]**2 - fact_1
                    if phi_h_squared <= 0:
                        raise ValueError("ISRE: meridional velocity <= 0 on disc " + str(i)
                                         + " (R row): vortex law infeasible for this design")
                    stage.disc_Vel_Tri_R['phi'][i] = (r_h/r)*np.sqrt(phi_h_squared)
        else:
            
            for i in range(self.params['n_disc']):
                r_h = self.r_m - stage.h_blade_S/2
                stage.disc_Vel_Tri_S['r'][i] = r = r_h + (i+1/2)*stage.h_blade_S/self.params['n_disc']
                
                stage.disc_Vel_Tri_S['u'][i] = r*self.Vel_Tri['u']/self.r_m
                
                stage.disc_Vel_Tri_S['psi'][i] = self.Vel_Tri['u']**2*self.psi/stage.disc_Vel_Tri_S['u'][i]**2
                stage.disc_Vel_Tri_S['R'][i] = 1-a/stage.disc_Vel_Tri_S['u'][i]

                if i == 0:
                    fact_1 = 2*(1-stage.disc_Vel_Tri_S['R'][0])**2 * (np.log(self.r_m/r_h) + self.psi/(2*(1-stage.disc_Vel_Tri_S['R'][0]))*(self.r_m/r_h)*(self.r_m/r_h - 1))
                    stage.disc_Vel_Tri_S['phi'][i] = np.sqrt((self.phi*self.r_m/r_h)**2 + fact_1)
                else:
                    fact_1 = 2*(1-stage.disc_Vel_Tri_S['R'][0])**2 * (np.log(r/r_h) + stage.disc_Vel_Tri_S['psi'][i]/(2*(1-stage.disc_Vel_Tri_S['R'][0]))*(r/r_h)*(r/r_h - 1))
                    # T53 (2026-12-15): (vm/u_h)^2 at this disc; <= 0 means the vortex law gives no
                    # meridional flow there (was: sqrt of a negative number -> NaN sent to CoolProp)
                    phi_h_squared = stage.disc_Vel_Tri_S['phi'][0]**2 - fact_1
                    if phi_h_squared <= 0:
                        raise ValueError("ISRE: meridional velocity <= 0 on disc " + str(i)
                                         + " (S row): vortex law infeasible for this design")
                    stage.disc_Vel_Tri_S['phi'][i] = (r_h/r)*np.sqrt(phi_h_squared)
                    
        return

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
                Vel_Tri['vm'][i]  = self.stages[stage_index].disc_Vel_Tri_S['vm'][i]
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
                    Vel_Tri['vm'][i]  = vm = self.Vel_Tri['vm']
                    Vel_Tri['v1'][i]  = self.Vel_Tri['v1']
    
                    # Inlet Relative velocities 
                    Vel_Tri['wu1'][i] = self.Vel_Tri['wu1']
                    Vel_Tri['w1'][i]  = self.Vel_Tri['w1']
                
                else:
                    
                    # Inlet Absolute velocities 
                    Vel_Tri['vu1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['vu2'][i]
                    Vel_Tri['vm'][i]  = vm = self.stages[stage_index-1].disc_Vel_Tri_R['vm'][i]
                    Vel_Tri['v1'][i]  = self.stages[stage_index-1].disc_Vel_Tri_R['v2'][i]
    
                    # Inlet Relative velocities 
                    Vel_Tri['wu1'][i] = self.stages[stage_index-1].disc_Vel_Tri_R['wu2'][i]
                    Vel_Tri['w1'][i]  = self.stages[stage_index-1].disc_Vel_Tri_R['w2'][i]
                
                # Outlet Absolute velocities 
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
        stage.n_blade_S = round(2*np.pi*self.r_m/stage.pitch_S)

        self.compute_stator_t_max(stage)

        # 5) Loss model
        
        camber = self.Vel_Tri['alpha2'] - self.Vel_Tri['alpha1']
        
        R_c = 2*np.sin(abs(camber)/2)*stage.chord_S # Geometrical estimation of blade curvature radius
                
        stage.M1_S = self.Vel_Tri['v1']/stage.static_states['A'][1]
        stage.M2_S = self.Vel_Tri['v2']/stage.static_states['A'][2]
        
        beta_g = 0.5*(self.Vel_Tri['alpha1'] + self.Vel_Tri['alpha2'])*180/np.pi 
        
        stage.t_TE_S = self.params['t_TE_o']*stage.pitch_S * np.cos(self.Vel_Tri['alpha2'])/(1+self.params['t_TE_o'])  
        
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

        for i in range(self.params['n_disc']):

            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 2, i)
        
            # 3.1) Speed Profile along blade
            self.compute_speed_profile(stage, 'S')
            self.computeStageVelTriangle(stage_index, 'S')
                
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][1][i]
            h0in = hin + (stage.disc_Vel_Tri_S['vu1'][i]**2 + stage.disc_Vel_Tri_S['vm'][i]**2)/2  
        
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][1][i], 1, i)            
            
            stage.disc_chord_S[i] = (self.params['Re_min']*stage.static_states_disc['V'][2][i])/(stage.static_states_disc['D'][2][i]*stage.disc_Vel_Tri_S['vm'][i])    
            
            # 3.3) Loss model 
                           
            camber = stage.disc_Vel_Tri_S['alpha2'][i] - stage.disc_Vel_Tri_S['alpha1'][i]
            
            R_c = 2*np.sin(abs(camber)/2)*stage.disc_chord_S[i] # Geometrical estimation of blade curvature radius
                    
            M1_S = stage.disc_Vel_Tri_S['v1'][i]/stage.static_states_disc['A'][1][i]
            M2_S = stage.disc_Vel_Tri_S['v2'][i]/stage.static_states_disc['A'][2][i]
            
            beta_g = 0.5*(stage.disc_Vel_Tri_S['alpha1'][i] + stage.disc_Vel_Tri_S['alpha2'][i])*180/np.pi 
                        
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
        stage.n_blade_R = round(2*np.pi*self.r_m/stage.pitch_R)
        
        self.compute_rotor_t_max(stage)
        
        # 5) Loss model
        
        # T15 (2026-12-15): rotor camber from the RELATIVE flow angles (was alpha3 - alpha2)
        camber = self.Vel_Tri['beta3'] - self.Vel_Tri['beta2']
        
        R_c = 2*np.sin(abs(camber)/2)*stage.chord_R # Geometrical estimation of blade curvature radius
                
        stage.M2_R = self.Vel_Tri['w2']/stage.static_states['A'][2]
        stage.M3_R = self.Vel_Tri['w3']/stage.static_states['A'][3]
        
        # abs(): throat o = s*sin(beta_g) > 0, as o_R in the 1D model (T7, 2026-12-15)
        beta_g = abs(0.5*(self.Vel_Tri['beta2'] + self.Vel_Tri['beta3']))*180/np.pi   # mid-passage metal angle
        
        # T16 (2026-12-15): rotor outlet angle beta3 (was the stator outlet angle alpha2)
        stage.t_TE_R = self.params['t_TE_o']*stage.pitch_R * np.cos(self.Vel_Tri['beta3'])/(1+self.params['t_TE_o'])  
        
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

        for i in range(self.params['n_disc']):

            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 3, i)
            
            # 3.1) Speed profiles along blade
            
            self.compute_speed_profile(stage, 'R')
            self.computeStageVelTriangle(stage_index, 'R')
                        
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][2][i]
            h0in = hin + (stage.disc_Vel_Tri_R['wu1'][i]**2 + stage.disc_Vel_Tri_R['vm'][i]**2)/2  
            
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][2][i], 2, i)   
                 
            stage.disc_chord_R[i] = (self.params['Re_min']*stage.static_states_disc['V'][3][i])/(stage.static_states_disc['D'][3][i]*stage.disc_Vel_Tri_R['vm'][i])    
                     
            # 3.3) Loss model            
            # T15 (2026-12-15): rotor camber from the RELATIVE flow angles of the disc
            camber = stage.disc_Vel_Tri_R['beta2'][i] - stage.disc_Vel_Tri_R['beta1'][i]
            
            R_c = 2*np.sin(abs(camber)/2)*stage.disc_chord_R[i] # Geometrical estimation of blade curvature radius
                    
            M2_R = stage.disc_Vel_Tri_R['w1'][i]/stage.static_states_disc['A'][2][i]
            M3_R = stage.disc_Vel_Tri_R['w2'][i]/stage.static_states_disc['A'][3][i]
            
            # abs(): throat o = s*sin(beta_g) > 0, as o_R in the 1D model (T7, 2026-12-15)
            beta_g = abs(0.5*(stage.disc_Vel_Tri_R['beta1'][i] + stage.disc_Vel_Tri_R['beta2'][i]))*180/np.pi   # mid-passage metal angle
            
            # T16 (2026-12-15): rotor outlet relative angle of the disc (was the absolute alpha2)
            stage.t_TE_R = self.params['t_TE_o']*stage.pitch_R * np.cos(stage.disc_Vel_Tri_R['beta2'][i])/(1+self.params['t_TE_o'])  
            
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

    def last_blade_row_system(self, x):
        
        stage = self.stages[-1]
        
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
        stage.pitch_S = stage.chord_S/self.solidityStator
        stage.n_blade_S = round(2*np.pi*self.r_m/stage.pitch_S)
        self.compute_stator_t_max(stage, self.Vel_Tri_Last_Stage)
        
        # 2.3) Compute total inlet state
        hin = stage.static_states['H'][1]
        h0in = hin + (self.Vel_Tri['vu1']**2 + self.Vel_Tri['vm']**2)/2 
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.static_states['S'][1], 1)

        # 2.4) Estimate pressure losses 
        # 2.4.1) Aungier : Profile pressure losses           

        v_1 = np.sqrt(self.Vel_Tri_Last_Stage["vm"]**2 + self.Vel_Tri_Last_Stage["vu1"]**2)
        v_2 = np.sqrt(self.Vel_Tri_Last_Stage["vm"]**2 + self.Vel_Tri_Last_Stage["vu2"]**2)
        
        a = 0.0117 # NACA blade - 0.007 : C.4 circular-arc blade
        
        alpha = 0
        alpha_star = 0
        
        D_e = (np.cos(self.Vel_Tri_Last_Stage['alpha2'])/np.cos(self.Vel_Tri_Last_Stage['alpha1']))*(1.12+a*(alpha - alpha_star)+0.61*np.cos(self.Vel_Tri_Last_Stage['alpha1'])**2 / self.solidityStator * (np.tan(self.Vel_Tri_Last_Stage['alpha1'])-np.tan(self.Vel_Tri_Last_Stage['alpha2'])))
        P_cst = np.cos(self.Vel_Tri_Last_Stage["alpha2"])/2 * self.solidityStator * (v_1/v_2)**2 # Profile Constant
        Yp = 0.004*(1+3.1*(D_e - 1)**2 + 0.4*(D_e-1)**8)/P_cst
    
        # 2.4.2) Cohen : Endwall losses
        EW_Cst = np.cos((self.Vel_Tri_Last_Stage["alpha1"]+self.Vel_Tri_Last_Stage["alpha2"])/2)**3 / np.cos(self.Vel_Tri_Last_Stage["alpha1"])**2  # Endwall Constant
        Yew = 0.02*(self.solidityStator/stage.AR_S)/EW_Cst

        # Pressure loss 
        DP_loss = (Yp+Yew)*(self.Vel_Tri_Last_Stage['vm']**2 + self.Vel_Tri_Last_Stage['vu1']**2)*stage.static_states['D'][1]/2
        p0_out = stage.total_states['P'][1]-DP_loss

        # 2.6) Computation of static outlet state
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        sout = stage.total_states['S'][2]
        
        hout_m = h0in-(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout_m, sout, 2)
        
        pout_m = stage.static_states['P'][2]

        # 2.7) Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_m, stage.static_states['S'][1])
        hout_s = self.AS.hmass()

        stage.eta_is_S = (stage.static_states['H'][1]-stage.static_states['H'][2])/(stage.static_states['H'][1]-hout_s)

        # 3) Solve the ISRE system
            
        for i in range(self.params['n_disc']):
    
            stage.update_static_AS_disc(CP.HmassP_INPUTS, h_static_out[i], p_static_out[i], 2, i)
        
            # 3.1) Speed Profile along blade
            self.compute_speed_profile(stage, 'S')
            self.computeStageVelTriangle(-1, 'S')
                
            # 3.2) Compute total inlet state
            hin = stage.static_states_disc['H'][1][i]
            h0in = hin + (stage.disc_Vel_Tri_S['vu1'][i]**2 + stage.disc_Vel_Tri_S['vm'][i]**2)/2  
        
            stage.update_total_AS_disc(CP.HmassSmass_INPUTS, h0in, stage.static_states_disc['S'][1][i], 1, i)            
                        
            # 3.3) Estimate pressure losses 
            # 3.3.1) Aungier : Profile pressure losses           
    
            v_1 = np.sqrt(stage.disc_Vel_Tri_S['vm'][i]**2 + stage.disc_Vel_Tri_S['vu1'][i]**2)
            v_2 = np.sqrt(stage.disc_Vel_Tri_S['vm'][i]**2 + stage.disc_Vel_Tri_S['vu2'][i]**2)
            
            a = 0.0117 # NACA blade - 0.007 : C.4 circular-arc blade
            
            alpha = 0
            alpha_star = 0
            
            D_e = (np.cos(stage.disc_Vel_Tri_S['alpha2'][i])/np.cos(stage.disc_Vel_Tri_S['alpha1'][i]))*(1.12+a*(alpha - alpha_star)+0.61*np.cos(stage.disc_Vel_Tri_S['alpha1'][i])**2 / self.solidityStator * (np.tan(stage.disc_Vel_Tri_S['alpha1'][i])-np.tan(stage.disc_Vel_Tri_S['alpha2'][i])))
            P_cst = np.cos(stage.disc_Vel_Tri_S["alpha2"][i])/2 * self.solidityStator * (v_1/v_2)**2 # Profile Constant
            Yp = 0.004*(1+3.1*(D_e - 1)**2 + 0.4*(D_e-1)**8)/P_cst
        
            # 3.3.2) Cohen : Endwall losses
            EW_Cst = np.cos((stage.disc_Vel_Tri_S["alpha1"][i]+stage.disc_Vel_Tri_S["alpha2"][i])/2)**3 / np.cos(stage.disc_Vel_Tri_S["alpha1"][i])**2  # Endwall Constant
            Yew = 0.02*(self.solidityStator/stage.AR_S)/EW_Cst
    
            # Pressure loss 
            DP_loss = (Yp+Yew)*(stage.disc_Vel_Tri_S['vm'][i]**2 + stage.disc_Vel_Tri_S['vu1'][i]**2)*stage.static_states_disc['D'][1][i]/2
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
            Vel_Tri['vm'][i]  = vm = self.stages[-2].disc_Vel_Tri_R['vm'][i]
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
        
        return
    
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
            
            v1st = self.AS.speed_sound() * self.M_1st
            
            # Assume u based on the maximum speed
            self.Vel_Tri['u'] = v1st / max([self.Vel_Tri['v2OverU'],self.Vel_Tri['w3OverU']])
            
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
            
            self.AS.update(CP.PSmass_INPUTS, self.stages[-1].static_states['P'][2], self.stages[0].static_states['S'][1])
    
            hout_s = self.AS.hmass()
            
            self.W_dot = self.inputs['mdot']*(hin-hout)
            self.eta_is = (hin - hout)/(hin - hout_s)
    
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
        print(f"Iteration {self.pso_iteration:3d} | best objective {best_text} | "
              f"best of this iteration {best_now:.5f} | valid designs {n_valid}/{len(costs)}", flush=True)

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

        # One optimize() call (T49, 2026-12-15): repeated optimize(iters=1) calls reset the
        # personal bests of the particles.
        optimizer.optimize(objective_wrapper, iters=20, verbose=False)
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
    case_study = "TCO2_ORC"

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
            psi_bounds = [1.5,2.5], # [-]
            phi_bounds = [0.4,0.6], # [-] 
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
            psi_bounds = [1.5,2.5], # [-]
            phi_bounds = [0.4,0.6], # [-] 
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
