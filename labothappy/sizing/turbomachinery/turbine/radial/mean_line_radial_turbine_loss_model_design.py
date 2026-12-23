# -*- coding: utf-8 -*-
"""
Created on Thu Aug 21 13:31:47 2025

@author: Basile
"""

from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.turbomachinery.loss_models.radial_turbine_losses import nozzle_losses, rotor_losses

from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize, root, least_squares

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import warnings
warnings.filterwarnings("ignore")

class RadialTurbineMeanLineDesign(object):

    def __init__(self, fluid):
        # Inputs
        self.inputs = {}
        
        # Params
        self.params = {}  

        # Abstract State 
        self.fluid = fluid
        
        # Blade Dictionnary
        self.stages = []

        # Velocity Triangle Data
        self.Vel_Tri_R = {}
        self.Vel_Tri_S = {}
        
        # Blade Row Efficiency
        self.eta_blade_row = None
        
        self.total_states = {
            'H': np.empty(5, dtype=np.float64),
            'S': np.empty(5, dtype=np.float64),
            'P': np.empty(5, dtype=np.float64),
            'D': np.empty(5, dtype=np.float64),
            'A': np.empty(5, dtype=np.float64),
            'V': np.empty(5, dtype=np.float64),
        }
        self.static_states = {
            k: np.empty(5, dtype=np.float64) for k in self.total_states
        }
        
        # self.total_states  = pd.DataFrame(columns=['H','S','P','D','A','V'], index = [1,2,3,4,5])
        # self.static_states = pd.DataFrame(columns=['H','S','P','D','A','V'], index = [1,2,3,4,5])
        self.AS = CP.AbstractState('HEOS', fluid)
        
        self.AS_bicubic = CP.AbstractState('BICUBIC&HEOS', fluid)
        
        # Nozzle and rotor losses initiated to 0
        self.losses = { 
            'DP0_S_volute' : 0,
            'Dh_S_nozzle' : 0,
        }
        
    def update_total_AS(self, CP_INPUTS, input_1, input_2, position):
        
        try:
            self.AS_bicubic.update(CP_INPUTS, input_1, input_2)
            AS = self.AS_bicubic 
        except Exception:
            self.AS.update(CP_INPUTS, input_1, input_2)
            AS = self.AS
        
        position = position - 1
        
        self.total_states['H'][position] = AS.hmass()            
        self.total_states['S'][position] = AS.smass()            
        self.total_states['P'][position] = AS.p()            
        self.total_states['D'][position] = AS.rhomass()            

        try:        
            self.total_states['A'][position] = AS.speed_sound()            
        except Exception:
            self.total_states['A'][position] = -1  
            
        self.total_states['V'][position] = AS.viscosity()            
        
        return
    
    def update_static_AS(self, CP_INPUTS, input_1, input_2, position):
        
        try:
            self.AS_bicubic.update(CP_INPUTS, input_1, input_2)
            AS = self.AS_bicubic 
        except Exception:
            self.AS.update(CP_INPUTS, input_1, input_2)
            AS = self.AS 
                
        position = position - 1
        
        self.static_states['H'][position] = AS.hmass()            
        self.static_states['S'][position] = AS.smass()            
        self.static_states['P'][position] = AS.p()            
        self.static_states['D'][position] = AS.rhomass()    
        
        try:        
            self.static_states['A'][position] = AS.speed_sound()            
        except Exception:
            self.static_states['A'][position] = -1            
            
        self.static_states['V'][position] = AS.viscosity()            

        return
        
    # ---------------- Data Handling ----------------------------------------------------------------------
    
    def set_inputs(self, **parameters):
        for key, value in parameters.items():
            self.inputs[key] = value
            
    def set_parameters(self, **parameters):
            for key, value in parameters.items():
                self.params[key] = value
                
    # ---------------- Blade row ----------------------------------------------------------------------
     
    def designRotor(self):

        "1) -------- Velocity Triangle ------------------------"
        
        "1.1) -------- (4) Rotor Inlet ------------------------"
        # Rotor + Meridional velocities
        self.Vel_Tri_R['u4'] = u4 = np.sqrt(self.Dh0/self.inputs['psi'])
        self.Vel_Tri_R['vm5'] = vm5 = u4*self.inputs['phi']
        self.Vel_Tri_R['vm4'] = vm4 = vm5/self.inputs['xhi']

        # Absolute velocities        
        self.Vel_Tri_R['vu4'] = vu4 = self.inputs['psi']*self.Vel_Tri_R['u4']
        self.Vel_Tri_R['v4'] = np.sqrt(vu4**2 + vm4**2)
        self.Vel_Tri_R['alpha4'] = alpha4 = np.arctan(vu4/vm4)

        # Relative velocities        
        self.Vel_Tri_R['wu4'] = wu4 = vu4 - u4
        self.Vel_Tri_R['w4'] = w4 = np.sqrt(wu4**2 + vm4**2)
        self.Vel_Tri_R['beta4'] = beta4 = np.arctan(wu4/vm4)

        "1.2) -------- (5) Rotor Outlet ------------------------"
        
        # Rotor Velocity
        self.Vel_Tri_R['u5'] = u5 = u4*self.params['r5_r4_ratio']
        
        # Absolute velocities        
        self.Vel_Tri_R['alpha5'] = alpha5 = 0 # No outlet swirl
        self.Vel_Tri_R['vu5'] = vu5 = vm5*np.tan(alpha5)
        self.Vel_Tri_R['v5'] = np.sqrt(vm5**2 + vu5**2)

        # Relative velocities        
        self.Vel_Tri_R['wu5'] = wu5 = vu5 - u5
        self.Vel_Tri_R['w5'] = w5 = np.sqrt(wu5**2 + vm5**2)
        self.Vel_Tri_R['beta5'] = beta5 = np.arctan(wu5/vm5)
        
        "2) -------- Rotor Computation -----------------------------"

        "2.1) -------- (4) Rotor Inlet ------------------------"
        
        self.update_total_AS(CP.HmassSmass_INPUTS, self.total_states['H'][2], self.total_states['S'][2], 4)
        
        h4 = self.total_states['H'][3] - self.Vel_Tri_R['v4']**2 / 2
        
        self.update_static_AS(CP.HmassSmass_INPUTS, h4, self.total_states['S'][2], 4)
        
        self.M4 = self.Vel_Tri_R['v4']/self.static_states['A'][3]
        self.M4_rel = self.Vel_Tri_R['w4']/self.static_states['A'][3]
        
        self.A4 = self.inputs['mdot']/(self.Vel_Tri_R['vm4']*self.static_states['D'][3])
        
        alpha4_deg = self.Vel_Tri_R['alpha4']*180/np.pi
        self.n_blades_R = np.ceil((np.pi*(110-alpha4_deg)*np.tan(self.Vel_Tri_R['alpha4']))/30) # Jamieson-Glassman
        
        "2.2) -------- (5) Rotor Outlet ------------------------"

        def system_rotor(x): # Mass Balance solving
            # guess outlet state (imposing input p_ex) and radii   
            h5 = x[0]*1e5
            r5t = x[1]
            r4 = x[2]
            
            self.update_static_AS(CP.HmassP_INPUTS, h5, self.inputs['p_ex'], 5)
            
            # Compute flow area
            self.M5 = self.Vel_Tri_R['v5']/self.static_states['A'][4]
            self.M5_rel = M5_rel = self.Vel_Tri_R['w5']/self.static_states['A'][4]
            
            self.A5 = self.inputs['mdot']/(self.Vel_Tri_R['vm5']*self.static_states['D'][4])
            
            # Compute geomtry satisfying the mass balance
            r5h = r5t*self.params['r5h_r5t_ratio']
            
            self.params['r5'] = r5 = r4*self.params['r5_r4_ratio']
            self.params['r4'] = r4
            
            self.params['r5h'] = r5h
            self.params['r5t'] = r5t
            
            # Blockage computation
            beta_5h = np.arctan(r5h*np.tan(self.Vel_Tri_R['beta5'])/r5)
            beta_5t = np.arctan(r5t*np.tan(self.Vel_Tri_R['beta5'])/r5)
            
            # From Aungier rules for preliminary design 
            # T32 (2026-12-22): rotor blade thickness as in Aqel 2023 (PhD thesis, Brunel),
            # sec. 5.5.2, eq. 5.45-5.47 (after Atkinson 1998 / White 2015): t4 = 0.04 r4 at the
            # inlet, outlet thinner at the shroud than at the hub. Was t5h = t5t = 0.04 r4.
            self.params['t4'] = t4 = 0.04*r4     # Aqel eq. 5.45
            self.params['t5h'] = t5h = 0.02*r4   # Aqel eq. 5.46 (outlet hub)
            self.params['t5t'] = t5t = 0.01*r4   # Aqel eq. 5.47 (outlet shroud / tip)
            
            self.params['b4'] = b4 = self.A4/(2*np.pi*r4 - self.n_blades_R*t4)
            self.params['b5'] = b5 = (r5t - r5h)
            # 2026-12-22 (Basile): axial length ratio as a parameter, default 1.5 = Aqel 2023
            # eq. 5.50 (recommended by Aungier 2006); was hard-coded 1.5
            self.params['Lz'] = L_z = self.params.get('Lz_b5_ratio', 1.5)*self.params['b5']
            
            teh = t5h/np.cos(beta_5h)
            tet = t5t/np.cos(beta_5t)
            
            Abb = (r5t - r5h)*(tet+teh)/2
            BK5 = self.n_blades_R*Abb/(np.pi*(r5t**2 - r5h**2))
            
            self.AS.update(CP.HmassP_INPUTS, h5, self.inputs['p_ex'])
            gamma5 = self.AS.cpmass()/self.AS.cvmass()
            
            # Evaluate losses
            self.rotor_losses = rotor_losses(alpha4, beta4, beta5, b4, b5, self.params['cl_a'], self.params['cl_r'],
                                             gamma5, L_z, M5_rel, self.n_blades_R, r4, r5, r5h, r5t, t5t, u4, vm4, vm5, w4, w5)
            
            self.eta_blade_rotor = (self.total_states['H'][3] - h5)/(self.total_states['H'][3]  - (h5 - self.rotor_losses['Dh_tot']))

            self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], self.static_states['S'][3])         
            h5_is = self.AS.hmass()
            
            # T4 (2026-12-14): absolute total enthalpy with v5 (was w5: relative total)
            h05 = h5 + self.Vel_Tri_R['v5']**2 / 2
                        
            self.AS.update(CP.HmassSmass_INPUTS, h5_is, self.static_states['S'][3])
            p5 = self.AS.p()

            # Reconciliate with enthalpy guess
            self.update_static_AS(CP.HmassP_INPUTS, h5, self.inputs['p_ex'], 5)
                        
            self.update_total_AS(CP.HmassSmass_INPUTS, h05, self.static_states['S'][4], 5)  

            # T31 (2026-12-16): relative to the isentropic total-to-static drop h04 - h5_is (> 0);
            # was / h5_is (~0 or < 0 depending on the CoolProp reference state)
            f1 = ((h5 - self.rotor_losses['Dh_tot']) - h5_is)/(self.total_states['H'][3] - h5_is)
            f2 = (self.A5 - np.pi*(r5t**2 - r5h**2)*(1.0 - BK5))/self.A5
            f3 = ((r5**2) - 0.5*(r5t**2 + r5h**2))/r5**2
            
            # 2026-12-22: residual vector for least_squares (was the sum of squares for L-BFGS-B)
            return np.array([f1, f2, f3])

        x0 = [self.static_states['H'][3]*1e-5, self.params['r5t_guess'], self.params['r4_guess']]

        # T31 (2026-12-16): lower bound of h5 = isentropic outlet h(p_ex, s4) (h5 = h5_is + losses),
        # raised to the saturated vapour when p_ex is below the critical pressure (the rotor losses
        # need gamma5 and the speed of sound: single-phase exit). Was h(p_ex, Q = 0.5) * 1.01: PQ
        # fails above the critical pressure, and 1.01 h is not a margin when h <= 0.
        self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], self.static_states['S'][3])
        h5_low = self.AS.hmass()
        if self.inputs['p_ex'] < self.AS.p_critical():
            self.AS.update(CP.PQ_INPUTS, self.inputs['p_ex'], 1.0)
            h5_low = max(h5_low, self.AS.hmass())
        h5_up = self.static_states['H'][3]
        h5_low = h5_low + 1e-4*(h5_up - h5_low)   # off the bound state itself (saturation line)

        bounds = [
            (h5_low*1e-5, h5_up*1e-5),
            (0.01, 1),
            (0.011, 1),
        ]

        # 2026-12-22 (Basile: "Passe a least square"): least_squares (trust region reflective) on
        # the 3 residuals f1, f2, f3. Was minimize(L-BFGS-B) on their sum of squares: it often
        # stopped with 'ABNORMAL' (line search) at a residual ~5e-14, i.e. success = False on a
        # converged rotor, and the design was rejected at random.
        lower = [b[0] for b in bounds]
        upper = [b[1] for b in bounds]
        x0 = np.clip(x0, lower, upper)   # least_squares refuses a first guess outside the bounds
        self.sol_rotor = least_squares(system_rotor, x0, bounds=(lower, upper), method='trf',
                                       xtol=1e-10, ftol=1e-10,
                                       gtol=1e-10)
        # states of the solution (the last call can be a finite-difference point)
        system_rotor(self.sol_rotor.x)
        # convergence measure as before: sum of the squared relative residuals [-]
        self.rotor_residual = np.sum(self.sol_rotor.fun**2)
        
        self.losses['Dh_R_incidence'] = self.rotor_losses['Dh_inc']
        self.losses['Dh_R_passage'] = self.rotor_losses['Dh_p']
        self.losses['Dh_R_clearance'] = self.rotor_losses['Dh_cl']
        self.losses['Dh_R_TE'] = self.rotor_losses['Dh_TE']
        self.losses['Dh_R_tot'] = self.rotor_losses['Dh_tot']
                
        return
        
    def designStator(self):

        "1) -------- (2) Volute Outlet ------------------------"
  
        p0loss_volute = self.losses['DP0_S_volute'] # asssumption
        
        p0_2 = self.total_states['P'][0] - p0loss_volute
        T0_2 = self.inputs['T0_su']

        self.update_total_AS(CP.PT_INPUTS, p0_2, T0_2, 2)        

        "2) -------- (3) Stator Outlet ------------------------"
        
        # T56 (2026-12-16g): stator blade count fixed by Aungier's rule, n_S = n_R + 3 (Aqel 2023, Table
        # 5.1); no longer a solver unknown (T30 had freed it: it went to a bound, as the throat Mach
        # target could not be met). The throat Mach is a result (no target), checked < 1.
        self.n_blades_S = int(round(self.n_blades_R)) + 3

        def system_MB_stator(x):
            h3 = x[0]*1e5
            s3 = x[1]*1e3
            rho_th = x[2]*1e2
            n_s = self.n_blades_S
                          
            # Params : From Aungier's rule
                     
            S3_c_ratio = 0.6
            theta_n = 0*np.pi/180 # deflection
            # d_c_ratio = 0.4 
            t2_c_ratio = 0.012
            t3_c_ratio = 0.025
            tmax_c_ratio = 0.06
            
            
            self.params['pitch_S'] = S3 = 2*np.pi*self.params['r3']/n_s
            self.params['chord_S'] = c = S3/S3_c_ratio
            # d = d_c_ratio*c
            self.params['t2'] = t2_c_ratio*c
            self.params['t3'] = t3_c_ratio*c
            self.params['tmaxS'] = tmax = tmax_c_ratio*c
            
            self.update_static_AS(CP.HmassSmass_INPUTS, h3, s3, 3)

            # T56 (1): state 3 is index 2 (was index 3 = station 4, so s3 had no effect)
            p3 = self.static_states['P'][2]
            
            self.Vel_Tri_S['vu3'] = self.Vel_Tri_R['vu4']*self.params['r4']/self.params['r3']
            self.Vel_Tri_S['vm3'] = self.inputs['mdot']/(2*np.pi*self.params['r3']*self.params['b3']*self.static_states['D'][2])
            self.Vel_Tri_S['v3'] = v3 = np.sqrt(self.Vel_Tri_S['vm3']**2 + self.Vel_Tri_S['vu3']**2)
            self.Vel_Tri_S['alpha3'] = alpha3 = np.arctan(self.Vel_Tri_S['vu3']/self.Vel_Tri_S['vm3'])
    
            # Rodgers correlation for stator loss (1967)
            # Stator Reynolds number (T5, 2026-12-15): rho v b / mu, all at the static state 3
            # (was v3*b3/mu2: no density, viscosity at state 2)
            rho3 = self.static_states['D'][2]
            mu3 = self.static_states['V'][2]
            self.Re_3 = Re_3 = rho3*v3*self.params['b3']/mu3
            self.losses['Dh_S_nozzle'] = nozzle_losses(v3, Re_3, alpha3, S3, c, self.params['b3'])
            
            h03 = self.total_states['H'][1] - self.losses['Dh_S_nozzle']
            
            self.AS.update(CP.HmassSmass_INPUTS, h03, self.total_states['S'][1])
            p03 = self.AS.p()
            
            self.update_total_AS(CP.HmassP_INPUTS, self.total_states['H'][1], p03, 3)
            h3_new = self.total_states['H'][2] - (self.Vel_Tri_S['v3']**2)/2 
                
            self.update_static_AS(CP.HmassSmass_INPUTS, h3_new, self.total_states['S'][2], 3)
        
            "3) -------- (2-3) Stator Throat ------------------------"

            r_th = self.params['r3'] + c/2*np.sin(self.Vel_Tri_S['alpha3']-theta_n/2)          

            # r_th, rho_th
            alpha_th = np.arctan((self.params['r3']/r_th)*(rho_th/self.static_states['D'][2])*np.tan(self.Vel_Tri_S['alpha3']))
            # T56 (2): throat opening and area normal to the flow (Aqel 2023 eq. 5.61-5.62); was the
            # full annulus (2 pi r_th - n_s t_max) b3, i.e. the radial velocity only
            o_th = S3*np.cos(alpha_th)
            A_th = n_s*o_th*self.params['b3']
            v_th = self.inputs['mdot']/(rho_th*A_th)
            
            h_th = self.total_states['H'][2] - v_th**2 / 2

            self.AS.update(CP.HmassSmass_INPUTS, h_th, self.total_states['S'][2])

            a_th = self.AS.speed_sound()
            
            self.M_th = v_th/a_th
            
            # 2026-12-22: relative residuals returned as a vector for least_squares (were squared
            # and summed for L-BFGS-B)
            f1 = (h3 - h3_new)/h3_new
            f2 = (p3 - self.static_states['P'][2])/self.static_states['P'][2]
            f3 = (rho_th - self.AS.rhomass())/self.AS.rhomass()
            
            return np.array([f1, f2, f3])

        # Initial guess
        # x0 = [self.static_states['H'][3] * 1e-5, self.static_states['P'][3] * 1e-5 * 1.5,  self.static_states['D'][3] * 1e-2, self.n_blades_R + 3]
        x0 = [self.static_states['H'][3] * 1e-5, self.total_states['S'][1] * 1e-3,  self.static_states['D'][3] * 1e-2]
        
        # Bounds (in minimize, you need a sequence of (low, high) tuples)
        
        if self.total_states['S'][1] >= self.total_states['S'][3]:
            bounds = [
                (self.static_states['H'][3] * 1e-5, self.total_states['H'][1] * 1e-5),
                (self.total_states['S'][1] * 1e-3, self.total_states['S'][1] * 1e-3* 1.05),
                (self.static_states['D'][3] * 1e-2 * 0.5, self.static_states['D'][0] * 1e-2 * 2)
            ]
        else:
            bounds = [
                (self.static_states['H'][3] * 1e-5, self.total_states['H'][1] * 1e-5),
                (self.total_states['S'][1] * 1e-3, self.total_states['S'][3] * 1e-3),
                (self.static_states['D'][3] * 1e-2 * 0.5, self.static_states['D'][0] * 1e-2 * 2)
            ]
            
        # T56: 3 unknowns (h3, s3, rho_th) for 3 equations, n_S fixed
        # 2026-12-22 (Basile: "Passe a least square"): least_squares (trust region reflective) on
        # the 3 relative residuals, as the rotor. Was minimize(L-BFGS-B) on their sum of squares
        # (stops with 'ABNORMAL' on converged solutions: success = False, design rejected).
        # Tolerances 1e-14 (were 1e-10, 2026-12-22): ftol is a relative reduction of the cost;
        # with 1e-10 it stopped at relative residuals ~5e-6 (L-BFGS-B reached a sum of squares
        # ~1e-14).
        lower = [b[0] for b in bounds]
        upper = [b[1] for b in bounds]
        x0 = np.clip(x0, lower, upper)   # least_squares refuses a first guess outside the bounds
        self.sol_stator1 = least_squares(system_MB_stator, x0, bounds=(lower, upper),
                                         method='trf', xtol=1e-14, ftol=1e-14,
                                         gtol=1e-14)
        # states of the solution (the last call can be a finite-difference point)
        system_MB_stator(self.sol_stator1.x)
        
        # # Check result
        # if sol.success:
        #     print("Solver succeeded!")
        # else:
        #     print("Solver failed.")
        
        # print("Message:", sol.message)
        # print("Solution:", sol.x)
        
        "4) -------- (2) Stator Inlet ------------------------"
        
        # blade angles based on Aungier's function for the blade shape
        a = 0.5*self.params['chord_S'] # Assumption as throat assumed at the middle of the blade
        b = self.params['tmaxS']
        c = self.params['chord_S']
        
        xhi2 = (180/np.pi) * np.arctan(4*b/(4*a - c))
        xhi3 = (180/np.pi) * np.arctan(4*b/(3*c - 4*a))

        # Minimize incidence
        fact = 3.6*np.sqrt(10*self.params['t2']/self.params['chord_S']) + abs(xhi3 - xhi2)/3.4
        i_opt = fact*np.sqrt(self.params['chord_S']/self.params['pitch_S']) - abs(xhi3 - xhi2)/2
        alpha_opt = (xhi2 - i_opt * np.sign(xhi3 - xhi2))*np.pi/180
        
        self.Vel_Tri_S['alpha2'] = alpha_opt
        self.params['r2'] = self.params['r3'] + self.params['chord_S']*np.sin((self.Vel_Tri_S['alpha3']+self.Vel_Tri_S['alpha2'])/2) 
        self.params['b2'] = self.params['b3']

        def stator_inlet_calc(x):
            rho2 = x[0]
            # T28 (2026-12-15): the mass flow gives the meridional (radial) component vm2; the
            # absolute velocity includes the swirl of the inlet angle alpha2: v2 = vm2 / cos(alpha2)
            vm2 = self.inputs['mdot']/(2*np.pi*self.params['r2']*self.params['b2']*rho2)
            self.Vel_Tri_S['v2'] = v2 = vm2/np.cos(self.Vel_Tri_S['alpha2'])
            h2 = self.total_states['H'][0] - v2**2 / 2
            
            self.AS.update(CP.HmassSmass_INPUTS, h2, self.total_states['S'][0])
            rho2_calc = self.AS.rhomass()

            return np.array([rho2 - rho2_calc])

        x0 = [self.total_states['D'][0]]
        
        [rho_lo] = [self.static_states['D'][2]]
        [rho_hi] = [self.total_states['D'][0]]
        
        self.sol_stator2 = least_squares(stator_inlet_calc, x0,
                    bounds=([rho_lo],[rho_hi]),
                    method='trf', xtol=1e-10, ftol=1e-10, gtol=1e-10)

        h2 = self.total_states['H'][0] - self.Vel_Tri_S['v2']**2 / 2
        s2 = PropsSI('S', 'D', self.sol_stator2.x[0], 'H', h2, self.fluid)

        self.update_static_AS(CP.HmassSmass_INPUTS, h2, s2, 2)

        return
     
    def design(self):
        """Design the turbine for the imposed pressures (p0_su, T0_su -> p_ex).

        T4 (2026-12-14): rotor energy balance. The velocity triangles are sized with the Euler
        work Dh0 [J/kg]; the outlet state comes from the loss model at the imposed p_ex. Dh0 is
        iterated until it equals the work of the solved design, h01 - h05 [J/kg]. First guess:
        inputs['W_dot'] / inputs['mdot'] (as before). Optional parameters:
        'Dh0_rel_tol' (relative tolerance, default 1e-3), 'Dh0_max_iter' (default 20).
        Results: self.W_dot [W], self.eta_is (total-to-static) and self.Dh0_converged.
        T25 (2026-12-16): the rotor and stator-inlet solves of the final pass are checked
        (check_solvers): RuntimeError if they did not converge (were never checked). The residual of
        the stator closure (system_MB_stator) is stored in self.stator_residual; since T56
        (2026-12-16g) a closure not converged or a throat Mach >= 1 raises RuntimeError too.
        """
        # First guess of the specific work [J/kg]: requested power / mass flow
        self.Dh0 = self.inputs['W_dot']/self.inputs['mdot']
        rel_tol = self.params.get('Dh0_rel_tol', 1e-3)
        max_iter = self.params.get('Dh0_max_iter', 20)
        self.Dh0_converged = False

        for k in range(max_iter):
            # Solve the stator / rotor with the current Euler work
            self._design_one_pass()

            # Work of the solved design: h01 - h05 = W_dot / mdot
            Dh0_actual = self.W_dot/self.inputs['mdot']
            change = abs(Dh0_actual - self.Dh0)/self.Dh0
            print(f"Dh0 iteration {k+1}: Dh0 = {self.Dh0:.1f}, h01 - h05 = {Dh0_actual:.1f} J/kg")

            if change < rel_tol:
                self.Dh0_converged = True
                self.check_solvers()
                return

            # New Euler work for the next pass
            self.Dh0 = Dh0_actual

        print(f"WARNING: rotor energy balance not converged after {max_iter} iterations "
              f"(last relative change {change:.2e})")
        self.check_solvers()
        return

    def max_Mach(self):
        """
        2026-12-16h (Basile: "Disqualifie les designs avec M > 0.9", option "Relatifs + col"): largest
        of M4_rel, M5_rel, M5 and M_th (self.M_max_design, self.M_max_where) <= params['M_max'] (default
        0.9). The absolute Mach numbers at the stator outlet / rotor inlet (M3, M4) are not limited.
        """
        values = {'M4_rel': self.M4_rel, 'M5_rel': self.M5_rel, 'M5': self.M5, 'M_th': self.M_th}
        self.M_max_where = max(values, key=values.get)
        return float(values[self.M_max_where])

    def check_solvers(self):
        """T25 (2026-12-16): check the solves of the last design pass.

        - rotor (system_rotor, least_squares on 3 relative residuals since 2026-12-22): converged
          when self.rotor_residual = sum of their squares < params 'solver_fun_tol' (default 1e-8,
          i.e. relative residuals ~1e-4);
        - stator inlet density (stator_inlet_calc, least_squares on rho2 [kg/m^3]): converged when
          |rho2 - rho2_calc| / rho2 < 1e-6.
        RuntimeError otherwise. 'success' alone is not used: L-BFGS-B reports success when it
        stops, whatever the residual.
        - stator closure (system_MB_stator, 3 relative residuals, T56 2026-12-16g; least_squares
          since 2026-12-22): converged when the sum of their squares self.stator_residual <
          solver_fun_tol; throat
          Mach self.M_th < 1 (subsonic throat, Aqel 2023).
        """
        fun_tol = self.params.get('solver_fun_tol', 1e-8)

        self.rotor_residual = np.sum(np.asarray(self.sol_rotor.fun)**2)   # 2026-12-22 (vector fun)
        if self.rotor_residual > fun_tol:
            raise RuntimeError(f"rotor solve not converged: residual {self.rotor_residual:.2e} "
                               f"> {fun_tol:.1e} ({self.sol_rotor.message})")

        rho2 = self.sol_stator2.x[0]
        rho2_error = abs(self.sol_stator2.fun[0])/rho2
        if rho2_error > 1e-6:
            raise RuntimeError(f"stator inlet density not converged: relative error "
                               f"{rho2_error:.2e}")

        # 2026-12-22: least_squares (vector fun): sum of the squared relative residuals [-]
        self.stator_residual = np.sum(np.asarray(self.sol_stator1.fun)**2)
        if self.stator_residual > fun_tol:
            raise RuntimeError(f"stator closure not converged: residual {self.stator_residual:.2e} "
                               f"> {fun_tol:.1e} ({self.sol_stator1.message})")
        if self.M_th >= 1:
            raise RuntimeError(f"stator throat choked: M_th = {self.M_th:.3f} >= 1")
        # 2026-12-16h: Mach limit (relative rotor Mach numbers, rotor outlet, stator throat)
        self.M_max_design = self.max_Mach()
        if self.M_max_design > self.params.get('M_max', 0.9):
            raise RuntimeError(f"Mach number above M_max: {self.M_max_where} = {self.M_max_design:.3f} "
                               f"> {self.params.get('M_max', 0.9)}")
        return

    def _design_one_pass(self):    
        
        self.update_total_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
        self.update_static_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
        
        "------------- 1) Isentropic Expansion Calculation -----------------------------------------------" 
        s_in = self.total_states['S'][0]
        self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], s_in)
        
        h_is_ex = self.AS.hmass()
        Dh0s = self.total_states['H'][0] - h_is_ex
                
        # T4 (2026-12-14): self.Dh0 (Euler work of the velocity triangles) is set and
        # iterated by the caller until it equals the work h01 - h05 of the solved design.
        self.eta_is = self.Dh0/Dh0s
        
        def determine_stator_inlet(x):
            h03, p03 = x*1e5
                        
            "------------- 2) Rotor Design -------------------------------------"       
            # !!! : Guess on stator outlet
            self.update_total_AS(CP.HmassP_INPUTS, h03, p03,3)
        
            self.designRotor()

            "------------- 3) Stator Design  ------------------------------------"         
            # Stator - rotor interspace
            self.params['r3'] = self.params['r4'] + self.params['S_b4_ratio'] * self.params['b4'] * np.cos(self.Vel_Tri_R['alpha4'])
            self.params['b3'] = self.params['b4']
            
            self.designStator()

            p03_new = self.total_states['P'][2]
            h03_new = self.total_states['H'][2]

            return np.array([h03_new, p03_new])*1e-5

        # sol = minimize(self.stator_blade_row_system, x0=(h_out_guess,pout_guess), args=(stage), bounds=[(stage.static_states['H'][1]-2*self.Dh0Stage, stage.static_states['H'][1]), (self.inputs['p_ex']*0.8, stage.static_states['P'][1])])         
        
        # Initial guess vector
        x0_disc = np.concatenate(([self.total_states['H'][0]], [self.total_states['P'][0]]))*1e-5
        
        res = 1
        x_in = x0_disc
        
        c = 0
        
        while res > 1e-4:
            
            print(f"iteration {c+1}")
            
            if c > 100:
                # T27 (2026-12-15): raise instead of exit() (exit() closed Python / Spyder)
                raise RuntimeError("stator / rotor loop not converged in 100 iterations")
            
            # print(f"x_in : {x_in}")
            
            x_out = determine_stator_inlet(x_in)

            # print(f"x_out : {x_out}")
            
            res_vec = abs((x_in - x_out)/x_out)
            res = sum(res_vec)
            
            x_in = (1-self.params['damping'])*x_in + self.params['damping'] * x_out 
                          
            # print(f"new x_in : {x_in}")

            c += 1
            
            print(f"res : {res}")
                        
        determine_stator_inlet(x_out)

        hin = self.total_states['H'][0]
        hout = self.static_states['H'][4]
        # T3 (2026-12-14): the work and the total-to-static efficiency use the TOTAL outlet
        # enthalpy h05 = h5 + v5^2/2 (absolute velocity). The exit kinetic energy is lost:
        # it is not work. Was: W_dot = mdot*(h01 - h5), eta = (h01 - h5)/(h01 - h5s).
        hout_total = hout + self.Vel_Tri_R['v5']**2 / 2
        
        self.AS.update(CP.PSmass_INPUTS, self.static_states['P'][4], self.static_states['S'][0])

        self.hout_s = self.AS.hmass()
        
        self.W_dot = self.inputs['mdot']*(hin-hout_total)   # T3: W = mdot (h01 - h05)
                
        # T3: total-to-static efficiency eta_ts = (h01 - h05)/(h01 - h5s)
        self.eta_is = (hin - hout_total)/(hin - self.hout_s)
        # total-to-total (2026-12-22, Basile): p05 from (h05, s5),
        # eta_tt = (h01 - h05) / (h01 - h05s), h05s = h(p05, s01)
        self.AS.update(CP.HmassSmass_INPUTS, hout_total, self.static_states['S'][4])
        self.AS.update(CP.PSmass_INPUTS, self.AS.p(), self.static_states['S'][0])
        self.eta_is_tt = (hin - hout_total)/(hin - self.AS.hmass())

        self.exit_loss = self.inputs['mdot']*(self.Vel_Tri_R['v5']**2)/2        
        
        return

if __name__ == "__main__":   # G51 (2026-12-14): the script runs only when executed, not on import
    Turb = RadialTurbineMeanLineDesign('CO2')

    Turb.set_inputs(
        mdot = 100, # kg/s
        W_dot = 4.69*1e6, # W
        p0_su = 140*1e5, # Pa
        T0_su = 273.15 + 121, # K
        p_ex = 39.8*1e5, # Pa
        psi = 1, # [-] : Iterate
        phi = 0.4, # [-] : Iterate
        xhi = 0.4, # [-] : Iterate
        )

    Turb.set_parameters(
        r5_r4_ratio = 0.5, # [-] : Iterate
        r5h_r5t_ratio = 0.3, # [-] : Iterate
        S_b4_ratio = 1.05, # flow path length to blade height ratio -> from 1 to 2 depending on the app, 1.05 max for CO2
        t_TE_c_S_max = 0.02, # [-]
        t_TE_S = 5*1e-4, # [m]
        cl_a = 0.4*1e-3, # [m] : Axial clearance
        cl_r = 0.4*1e-3, # [m] : Radial clearance
        damping = 0.5, # [-]
        r5t_guess = 0.15, # [m]
        r4_guess = 0.22, # [m]
        )
    
    Turb.design()

