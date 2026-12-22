# -*- coding: utf-8 -*-
"""
Created on Thu Aug 21 13:31:47 2025

@author: Basile
"""

from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.turbomachinery.loss_models.radial_turbine_losses import nozzle_losses, rotor_losses
# 2026-12-17 z: Bezier meridional channel of the rotor (Casey & Robinson GT2008-50561 patch)
from labothappy.correlations.turbomachinery import bezier_blade_construction_Aungier as bezier_CR
# T42 (2026-12-14): Anderson acceleration of the stator / rotor fixed point (axial Aungier model)
from labothappy.sizing.turbomachinery.turbine.axial import axial_ML_design as aungier_axial   # 2026-12-17 v (file moved)
AndersonMixer = aungier_axial.AxialTurbineMeanLineDesign.AndersonMixer

from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize, root, least_squares

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyswarms as ps
import time

import warnings
warnings.filterwarnings("ignore")

#%%

# ---- joblib worker (process-based) ----
import os, numpy as np
from joblib import Parallel, delayed

from contextlib import contextmanager
from tqdm import tqdm
import joblib
from joblib.parallel import BatchCompletionCallBack

@contextmanager
def tqdm_joblib(tqdm_object):
    """Context manager to patch joblib to report into tqdm progress bar."""
    class TqdmBatchCompletionCallback(BatchCompletionCallBack):
        def __call__(self, *args, **kwargs):
            tqdm_object.update(n=self.batch_size)
            return super().__call__(*args, **kwargs)

    old_cb = joblib.parallel.BatchCompletionCallBack
    joblib.parallel.BatchCompletionCallBack = TqdmBatchCompletionCallback
    try:
        yield tqdm_object
    finally:
        joblib.parallel.BatchCompletionCallBack = old_cb
        tqdm_object.close()

_SOLVER = None  # cached per-process
# 2026-12-17 w (Basile: "Corrige le cache solver"): the worker solver is cached per process, but
# rebuilt when the case changes (class, fluid, parameters or inputs). Was built on the first call
# only: the loky workers are reused between design_parallel calls of one session, so a second case
# ran with the fluid and parameters of the first one.
import pickle
_SOLVER_KEY = None

def _case_key(cls, fluid, *dicts):
    """Bytes identifying one case (class, fluid, parameter / input dicts)."""
    return pickle.dumps((cls.__module__, cls.__qualname__, fluid) + dicts, protocol=pickle.HIGHEST_PROTOCOL)

# --- worker for joblib ---
def _eval_particle(x, cls, fluid, params, inputs):
    """Evaluate one particle using a per-process cached solver."""
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("NUMEXPR_MAX_THREADS", "1")
    warnings.filterwarnings("ignore")

    global _SOLVER, _SOLVER_KEY
    key = _case_key(cls, fluid, params, inputs)
    if _SOLVER is None or key != _SOLVER_KEY:   # 2026-12-17 w: new case -> new solver
        s = cls(fluid)
        s.set_parameters(**params)
        s.set_inputs(**inputs)
        _SOLVER = s
        _SOLVER_KEY = key

    # Re-apply inputs every call to avoid cross-particle contamination
    _SOLVER.set_inputs(**inputs)
    _SOLVER.W_dot = 0  # start clean for this evaluation

    x = np.asarray(x, dtype=float)
    cost = float(_SOLVER.design_system(x))
    return cost, float(_SOLVER.W_dot)

#%%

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
        
        self.CAPEX = {}
        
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
    
    # ---------------- Data Export ----------------------------------------------------------------------

    def export_params_dict(self):
        
        stator_vars = [
            "h_blade_S", "chord_S", "xhi_S1", "xhi_S2",
            "pitch_S", "o_S", "t_TE_S", "t_blade_S", "n_blade_S", "R_c_S"
        ]
        rotor_vars = [
            "h_blade_R", "chord_R", "xhi_R1", "xhi_R2",
            "pitch_R", "o_R", "t_TE_R", "t_blade_R", "n_blade_R", "R_c_R"
        ]

        def collect(var_list):
            """For each variable, collect its value across all stages into a list."""
            out = {}
            for var in var_list:
                values = [getattr(stage, var, None) for stage in self.stages]
                if any(v is not None for v in values):
                    out[var] = values
            return out

        param_keys = ["damping", "delta_tip", "N_lw", "D_lw", "e_blade", "Omega_rated"]


        return {
            "type": "Axial Turbine",
            "mdot_rated": self.inputs['mdot'],
            "Wdot_rated": self.inputs['W_dot'],
            "N_rot_rated": self.Omega,
            "total_to_static_efficiency": self.eta_is,
            "DP_rated": round(self.inputs['p0_su']/self.inputs['p_ex'],2),
            "n_stages": 1,
            
            "p0_su": self.inputs['p0_su'],
            "T0_su": self.inputs['T0_su'],
            "p_ex": self.inputs['p_ex'],
                        
            'cl_a': self.params['cl_a'],
            'cl_r': self.params['cl_r'],
            
            'r2': self.params['r2'],
            'r3': self.params['r3'],
            'r4': self.params['r4'],
            'r5': self.params['r5'],
            'r5h': self.params['r5h'],
            'r5t': self.params['r5t'],
            
            't2': self.params['t2'],
            't3': self.params['t3'],
            't4': self.params['t4'],
            't5h': self.params['t5h'],
            't5t':self.params['t5t'],
            't_TE_S': self.params['t_TE_S'],

            'b2': self.params['b2'],
            'b3': self.params['b3'],
            'b4': self.params['b4'],
            'b5': self.params['b5'],
            
            'pitch_S': self.params['pitch_S'],
            'chord_S': self.params['chord_S'],

            'Lz': self.params['Lz'],
            
            "CAPEX": self.CAPEX,
        }
    
    # ---------------- Data Handling ----------------------------------------------------------------------
    
    def set_inputs(self, **parameters):
        for key, value in parameters.items():
            self.inputs[key] = value
            
    def set_parameters(self, **parameters):
            for key, value in parameters.items():
                self.params[key] = value
                
    # ---------------- Blade row ----------------------------------------------------------------------
     
    # T43 (2026-12-14): designRotor and designStator copied from
    # mean_line_radial_turbine_loss_model_design.py (adiabatic stator h03 = h02). Solver
    # tolerance self.solver_tol (params 'solver_tol', default 1e-10 as in that file: with
    # 1e-6 the L-BFGS-B solves stop early and the work jumps between Dh0 passes).
    # The previous stator of this file had no energy
    # equation h03 = h02 and its solve did not converge: the stator/rotor coupling diverged.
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
            self.params['Lz'] = L_z = 1.5*self.params['b5']
            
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
                                       xtol=self.solver_tol, ftol=self.solver_tol,
                                       gtol=self.solver_tol)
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
                    method='trf', xtol=self.solver_tol, ftol=self.solver_tol, gtol=self.solver_tol)

        h2 = self.total_states['H'][0] - self.Vel_Tri_S['v2']**2 / 2
        s2 = PropsSI('S', 'D', self.sol_stator2.x[0], 'H', h2, self.fluid)

        self.update_static_AS(CP.HmassSmass_INPUTS, h2, s2, 2)

        return
     
    def design_system(self, x):
        """Objective of the optimizer for the design variables x (imposed pressures).

        T4 (2026-12-14): rotor energy balance. The velocity triangles are sized with the Euler
        work Dh0 [J/kg]; the outlet state comes from the loss model at the imposed p_ex. Dh0 is
        iterated until it equals the work of the solved design, h01 - h05 [J/kg]. First guess:
        inputs['W_dot'] / inputs['mdot'] (kept fixed during the PSO since 2026-12-15). A design
        whose balance does not converge is rejected (obj = 1000).
        Optional parameters: 'Dh0_rel_tol' (default 5e-4), 'Dh0_max_iter' (default 20),
        'solver_tol' (tolerance of the rotor / stator solvers, default 1e-10).
        Results: self.W_dot [W], self.eta_is (total-to-static), self.Dh0_converged.
        """
        # First guess of the specific work [J/kg]: current power guess / mass flow
        self.Dh0 = self.inputs['W_dot']/self.inputs['mdot']
        rel_tol = self.params.get('Dh0_rel_tol', 5e-4)
        max_iter = self.params.get('Dh0_max_iter', 20)
        self.Dh0_converged = False
        # Tolerance of the rotor / stator solvers (ftol, gtol, xtol) [-]
        self.solver_tol = self.params.get('solver_tol', 1e-10)

        for k in range(max_iter):
            # Solve the stator / rotor with the current Euler work
            obj = self._design_system_one_pass(x)
            if obj >= 1000:
                self.W_dot = 0   # failed design: no power reported to the W_dot guess update
                return obj

            # Work of the solved design: h01 - h05 = W_dot / mdot
            Dh0_actual = self.W_dot/self.inputs['mdot']
            change = abs(Dh0_actual - self.Dh0)/self.Dh0

            if change < rel_tol:
                self.Dh0_converged = True
                if not (self.solver_residuals_ok and self.Mach_ok):
                    # 2026-12-16h: or a Mach number above M_max
                    # T25 (2026-12-16): rotor / stator-inlet solve of the final pass not converged
                    self.W_dot = 0
                    return 1000
                return obj

            # New Euler work for the next pass
            self.Dh0 = Dh0_actual

        # Energy balance not converged: design rejected
        self.W_dot = 0
        return 1000

    def _design_system_one_pass(self, x):    
        
        self.inputs['psi'] = x[0]
        self.inputs['phi'] = x[1]
        self.inputs['xhi'] = x[2]
        self.params['r5_r4_ratio'] = x[3]
        self.params['r5h_r5t_ratio'] = x[4]
        
        self.update_total_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
        self.update_static_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
        
        "------------- 1) Isentropic Expansion Calculation -----------------------------------------------" 
        s_in = self.total_states['S'][0]
        self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], s_in)
        
        h_is_ex = self.AS.hmass()
        Dh0s = self.total_states['H'][0] - h_is_ex
                
        # T4 (2026-12-14): self.Dh0 (Euler work of the velocity triangles) is set and
        # iterated by design_system until it equals the work h01 - h05 of the solved design.
        self.eta_is = self.Dh0/Dh0s
        
        def determine_stator_inlet(x):
            h03, p03 = x*1e5
            
            # print(f"old : {h03}, {p03}")
            
            "------------- 2) Rotor Design -------------------------------------"       
            self.update_total_AS(CP.HmassP_INPUTS, h03, p03, 3)
        
            self.designRotor()

            "------------- 3) Stator Design  ------------------------------------"         
            # Stator - rotor interspace
            self.params['r3'] = self.params['r4'] + self.params['S_b4_ratio'] * self.params['b4'] * np.cos(self.Vel_Tri_R['alpha4'])
            self.params['b3'] = self.params['b4']
            
            self.designStator()

            p03_new = self.total_states['P'][2]
            h03_new = self.total_states['H'][2]
            
            # T42 (2026-12-14): fixed-point form x = g(x): return the new stator outlet state
            return np.array([h03_new, p03_new])*1e-5

        # res = 1
        # x_in = x0_disc
        
        # c = 0
        
        try:
            
            start_time = time.time()
            max_seconds = 20  # limit [s] for one Dh0 pass

            # T42 (2026-12-14): stator / rotor coupling solved as a fixed point x = g(x) on the
            # stator outlet total state x = [h03, p03]*1e-5, with Anderson acceleration (mixer
            # of the axial Aungier model). Was: minimize from the bound corner (h01, p01), which
            # stopped at once (nit = 0, ~12 % residual) and was accepted without check.
            tol = self.params.get('FP_tol', 5e-5)   # sum of the relative changes of h03, p03 [-]
            max_iter = self.params.get('FP_max_iter', 100)
            mixer = AndersonMixer(m=2, beta=0.5, damping=self.params['damping'])

            # Initial guess: inlet total state (as before)
            x_in = np.array([self.total_states['H'][0], self.total_states['P'][0]])*1e-5
            converged = False

            for it in range(max_iter):
                if time.time() - start_time > max_seconds:
                    raise TimeoutError("Optimization exceeded time limit")

                # One rotor + stator evaluation: new stator outlet total state
                x_out = determine_stator_inlet(x_in)

                # Residual: sum of the relative changes of h03 and p03 (as in the E model)
                res = np.sum(np.abs((x_in - x_out)/x_out))
                if res <= tol:
                    converged = True
                    break

                # Next guess (Anderson-accelerated)
                x_in = mixer.step(x_in, x_out)

            self.FP_iterations = it + 1
            self.FP_residual = res
            if not converged:
                return 1000   # coupling not converged: design rejected
            
            self.designRotor()
        
        except TimeoutError:
            obj = 1000
            # print(f"Fail time: {obj}")
            return obj
    
        except Exception:
            obj = 1000
            # print(f"Fail err: {obj}")
            return obj

        hin = self.total_states['H'][0]
        hout = self.static_states['H'][4]
        # T3 (2026-12-14): the work and the total-to-static efficiency use the TOTAL outlet
        # enthalpy h05 = h5 + v5^2/2 (absolute velocity). The exit kinetic energy is lost:
        # it is not work. Was: W_dot = mdot*(h01 - h5), eta = (h01 - h5)/(h01 - h5s).
        hout_total = hout + self.Vel_Tri_R['v5']**2 / 2
        
        self.AS.update(CP.PSmass_INPUTS, self.static_states['P'][4], self.static_states['S'][0])

        self.hout_s = self.AS.hmass()
        
        self.Omega = self.Vel_Tri_R['u4']/self.params['r4']
        self.W_dot = self.inputs['mdot']*(hin-hout_total)   # T3: W = mdot (h01 - h05)
                
        # T3: total-to-static efficiency eta_ts = (h01 - h05)/(h01 - h5s)
        self.eta_is = (hin - hout_total)/(hin - self.hout_s)

        self.exit_loss = self.inputs['mdot']*(self.Vel_Tri_R['v5']**2)/2        
        
        # T25 (2026-12-16): residuals of the rotor and stator-inlet solves of this pass
        # ('success' alone: L-BFGS-B reports success when it stops, whatever the residual).
        # Rotor: sum of squared relative residuals < 'solver_fun_tol' (default 1e-8);
        # stator inlet density: relative error < 1e-6. Checked by design_system on the FINAL pass
        # only (an intermediate Dh0 pass may stop at ~5e-6 and the final pass converge).
        # T56 (2026-12-16g): stator closure residual < solver_fun_tol and subsonic throat M_th < 1
        # (was the 'success' check only).
        fun_tol = self.params.get('solver_fun_tol', 1e-8)
        rotor_ok = self.rotor_residual < fun_tol   # 2026-12-22: least_squares (vector fun)
        rho2_error = abs(self.sol_stator2.fun[0])/self.sol_stator2.x[0]
        # 2026-12-22: least_squares (vector fun): sum of the squared relative residuals [-]
        self.stator_residual = np.sum(np.asarray(self.sol_stator1.fun)**2)
        stator_ok = self.stator_residual < fun_tol and self.M_th < 1
        self.solver_residuals_ok = rotor_ok and rho2_error < 1e-6 and stator_ok
        # 2026-12-16h: Mach limit (relative rotor Mach numbers, rotor outlet, stator throat)
        self.M_max_design = self.max_Mach()
        self.Mach_ok = self.M_max_design <= self.params.get('M_max', 0.9)

        if self.sol_rotor.success and self.sol_stator1.success and self.sol_stator2.success:
            if self.static_states['S'][4] <= self.static_states['S'][0] or self.static_states['S'][4] <= self.static_states['S'][2] or self.static_states['S'][2] <= self.static_states['S'][0]:
                obj = 1000
                # print(f"Fail entrop: {obj}")
                return obj  
            else:
                obj = -self.eta_is
        else:
            obj = 1000
            # print(f"Fail sol: {obj}")
            return obj        
        
        # print(f"obj : {obj}")
        
        return obj
    
    #%%
    
    def max_Mach(self):
        """
        2026-12-16h (Basile: "Disqualifie les designs avec M > 0.9", option "Relatifs + col"): largest
        of M4_rel, M5_rel, M5 and M_th (self.M_max_design, self.M_max_where) <= params['M_max'] (default
        0.9). The absolute Mach numbers at the stator outlet / rotor inlet (M3, M4) are not limited.
        """
        values = {'M4_rel': self.M4_rel, 'M5_rel': self.M5_rel, 'M5': self.M5, 'M_th': self.M_th}
        self.M_max_where = max(values, key=values.get)
        return float(values[self.M_max_where])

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
        Checks (self.channel_ok, reasons in self.channel_issues, warning if not ok):
          - hub and shroud: z non-decreasing (no point behind the inlet) and r non-increasing along the curve;
          - hub and shroud do not cross (shroud - hub on the same side of the mean line all along).
        Reported, not checked (no limit source): minimum radii of curvature, area A(t) = pi (r_h + r_s) w(t)
        on the straight quasi-orthogonals.
        Results in self.channel (dict): 'hub', 'shroud', 'mean' (n, 2) arrays (z, r) [m]; 'ctrl_hub',
        'ctrl_shroud'; 'L_hub', 'L_shroud', 'L_mean' [m]; 'R_min_hub', 'R_min_shroud' [m]; 'area' (n,) [m2];
        'sf'; 'ok'; 'issues'.
        """
        if sf is None:
            sf = self.params.get('channel_sf', 0.3)
        r4, b4, r5h, r5t, Lz = (self.params[k] for k in ('r4', 'b4', 'r5h', 'r5t', 'Lz'))

        patch = bezier_CR.make_patch("rotor",
            LE_hub=bezier_CR.make_corner(0.0, r4), LE_shroud=bezier_CR.make_corner(b4, r4),
            TE_hub=bezier_CR.make_corner(Lz, r5h), TE_shroud=bezier_CR.make_corner(Lz, r5t),
            tan_LE_hub=-np.pi/2, tan_LE_shroud=-np.pi/2, tan_TE_hub=0.0, tan_TE_shroud=0.0,
            sf_hub=(sf, 0.5, sf), sf_shroud=(sf, sf))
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
                        'area': area, 'sf': sf, 'ok': not issues, 'issues': issues}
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

    def cost_estimation(self):
        
        if self.fluid == 'CO2' or self.fluid == 'CarbonDioxide' or self.fluid == 'R744':
            """
            SCO2 POWER CYCLE COMPONENT COST CORRELATIONS FROM DOE DATA
            SPANNING MULTIPLE SCALES AND APPLICATIONS (2019)
            
            Nathan T. Weiland,  Blake W. Lance, Sandeep R. Pidaparti
            
            Especially good for 10 - 750 
            Based on 2017 CEPCI (chemical plant cost index) for dollars
            """
            
            T_550 = 273.15+550 # K
            
            if self.inputs['T0_su'] > T_550: # °C
                f = 1 + 1.137*1e-5*(self.inputs['T0_su'] - T_550)**2
            else:
                f = 1
        
            W_dot_MW = self.W_dot/1e6
            self.CAPEX['Turbine'] = 406200*W_dot_MW**0.8 * f
        
        else:
            """
            Supplementary Information:
            Techno-economic analysis of recuperated Joule-Brayton
            pumped thermal energy storage (2022)
                        
            Joshua D. McTigue, Pau Farres-Antunez, Kavin Sundarnath Jawaharlal Ayyanathanc, Christos N. Markides, Alexander J. White           
            Based on 1995 CEPCI (chemical plant cost index) for dollars
            """
            rho0_air = PropsSI('D', 'T', 15+273.15, 'P', 101325, 'Air')
            rho_out = self.stages[-1].get_static_prop('D',2)
            
            W_dot_MW = self.W_dot/1e6
            
            n = 1
            
            if self.eta_is >= 0.92:
                 fact_1 = 1.051 * 266 * self.inputs['mdot'] * np.log(self.inputs['p0_su']/self.inputs['p_ex']) / (0.94 - self.eta_is)
            else:
                 fact_1 = 1.051 * 266 * self.inputs['mdot'] * np.log(self.inputs['p0_su']/self.inputs['p_ex']) / (0.92 - self.eta_is)                
                
            fact_2 = (1+np.exp(0.036*(self.inputs['T0_su']) - 1.207 * 54.4))
            
            fact_3 = (rho_out/rho0_air)**(-n)
            
            self.CAPEX['Turbine'] = fact_1*fact_2*fact_3
            
        # Generator Costs
        
        """
        SCO2 POWER CYCLE COMPONENT COST CORRELATIONS FROM DOE DATA
        SPANNING MULTIPLE SCALES AND APPLICATIONS (2019)
        
        Nathan T. Weiland,  Blake W. Lance, Sandeep R. Pidaparti
        
        Especially good for 10 - 750 
        Based on 2017 CEPCI (chemical plant cost index) for dollars
        """
        
        self.eta_alt = 0.97
        self.W_dot_el = self.W_dot*self.eta_alt
        
        W_dot_el_MW = self.W_dot_el/1e6
        
        self.CAPEX['Alternator'] = 108900 * W_dot_el_MW**0.5463
        
        self.f_install = 0.35 
        self.CAPEX['Installation'] = self.f_install*(self.CAPEX['Alternator'] + self.CAPEX['Turbine'])
        
        self.CAPEX['Total'] = self.CAPEX['Turbine'] + self.CAPEX['Alternator'] + self.CAPEX['Installation']
        
        return
        
#%%

    def report_pso_iteration(self, costs):
        """
        Display of the PSO objective after each iteration (2026-12-15): best objective so far
        (objective = -eta_is, 1000 = rejected design), best objective of this iteration and number of
        successful designs.
        """
        self.pso_iteration += 1
        best_now = min(costs)
        self.pso_best_obj = min(self.pso_best_obj, best_now)
        n_valid = 0
        for c in costs:
            if c < 1000:
                n_valid += 1
        if not self.pso_verbose:
            return
        # 2026-12-17l (Basile: "fais pareil pour la turbine C et la radiale", as turbine A in 2026-12-17k):
        # one status line, overwritten at each iteration (was one printed line per iteration).
        # design_parallel shows it in the progress bar of the next iteration and prints the last one.
        self.pso_status_text = (f"Iteration {self.pso_iteration:3d} | best objective {self.pso_best_obj:.5f} | "
                                f"best of this iteration {best_now:.5f} | successful designs {n_valid}/{len(costs)}")
        self.pso_status_short = {"best": f"{self.pso_best_obj:.5f}", "successful": f"{n_valid}/{len(costs)}"}
        if getattr(self, 'pso_bar_mode', False):
            return
        width = getattr(self, 'pso_status_len', 0)
        print("\r" + self.pso_status_text.ljust(width), end="", flush=True)
        self.pso_status_len = len(self.pso_status_text)

    def design(self, n_particles=10, max_iter=50, verbose=True):
        """Sequential PSO (one process). n_particles: swarm size; max_iter: maximum number of PSO
        iterations (2026-12-16: was fixed to 2 inside the function, a test value; now an argument
        with the default of design_parallel). Stop earlier when the best cost changes by less
        than ftol = 1e-3 (relative) during 3 iterations."""
        bounds = (np.array([
            self.params['psi_bounds'][0],
            self.params['phi_bounds'][0],
            self.params['xhi_bounds'][0],
            self.params['r5_r4_bounds'][0],
            self.params['r5h_r5t_bounds'][0],
        ]),
        np.array([
            self.params['psi_bounds'][1],
            self.params['phi_bounds'][1],
            self.params['xhi_bounds'][1],
            self.params['r5_r4_bounds'][1],
            self.params['r5h_r5t_bounds'][1],
        ]))
    
        def objective_wrapper(x):
            rounded_x = np.copy(x)
            costs, wdots = [], []
            for xi in rounded_x:
                c = self.design_system(xi)
                costs.append(c)
            self.report_pso_iteration(costs)
            return np.asarray(costs, dtype=float)
    
        # Stop: the best cost changes by less than ftol (relative) during ftol_iter = 3 iterations
        # (former patience), or max_iter iterations.
        optimizer = ps.single.GlobalBestPSO(
            n_particles=n_particles,
            dimensions=5,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=bounds,
            ftol=1e-3,
            ftol_iter=3,
        )

        # Display of the objective at each iteration (report_pso_iteration)
        self.pso_verbose = verbose
        self.pso_iteration = 0
        self.pso_best_obj = np.inf
        self.pso_bar_mode = False          # 2026-12-17l: status line overwritten in place
        self.pso_status_len = 0

        # One optimize() call (T49, 2026-12-15): repeated optimize(iters=1) calls reset the personal
        # bests; no W_dot raise (Dh0 is converged per particle in design_system).
        optimizer.optimize(objective_wrapper, iters=max_iter, verbose=False)
        if verbose and self.pso_status_len:
            print()                        # 2026-12-17l: end the status line

        best_pos = optimizer.swarm.best_pos
        self.design_system(best_pos)
        self.rotor_meridional_channel()   # 2026-12-17 z: Bezier meridional channel of the final design
        self.rotor_camberline()           # 2026-12-17 aa: blade angle / wrap angle on that channel
    
        self.cost_estimation()
        
        if __name__ == "__main__":
            print(f"Work Coef : {self.inputs['psi']}")
            print(f"Flow Coef : {self.inputs['phi']}")
            print(f"Xhi : {self.inputs['xhi']}")
            print(f"r5_r4_ratio : {self.params['r5_r4_ratio']}")
            print(f"r5h_r5t_ratio  : {self.params['r5h_r5t_ratio']}")
        
            print(f"P_in : {self.total_states['P'][0]} [Pa]")
            print(f"P_out: {self.static_states['P'][4]} [Pa]")
            print(f"Omega: {self.Omega} [RPM]")
            print(f"eta_is: {self.eta_is}")
            print(f"W_dot : {self.W_dot} [W]")
            
            print(f"r4 : {self.params['r4']} [m]")
            print(f"r5 : {self.params['r5']} [m]")
            
        return best_pos

    def design_parallel(self, n_jobs=-1, backend="loky", chunksize="auto", n_particles = 20, max_iter=50,
                        verbose=True):
        os.environ["PYTHONWARNINGS"] = "ignore" 
        
        bounds = (np.array([
            self.params['psi_bounds'][0],
            self.params['phi_bounds'][0],
            self.params['xhi_bounds'][0],
            self.params['r5_r4_bounds'][0],
            self.params['r5h_r5t_bounds'][0],
        ]),
        np.array([
            self.params['psi_bounds'][1],
            self.params['phi_bounds'][1],
            self.params['xhi_bounds'][1],
            self.params['r5_r4_bounds'][1],
            self.params['r5h_r5t_bounds'][1],
        ]))
        
        dimensions = 5
        
        # snapshot of class + parameters
        inp = dict(self.inputs)
    
        def pick(*names, default=None):
            for n in names:
                if n in inp and inp[n] is not None:
                    return inp[n]
            return default
    
        # this dict is updated each iteration to carry the latest W_dot target
        inputs_snapshot = {
            "p0_su": pick("p0_su", "P0_su", "P_su", "p_su"),
            "T0_su": pick("T0_su", "t0_su", "T_su", "t_su"),
            "p_ex" : pick("p_ex", "P_ex"),
            "mdot" : pick("mdot", "m_dot"),
            "W_dot": pick("W_dot", "W"),
        }
    
        snapshot = {
            "cls": type(self),
            "fluid": self.fluid,
            "params": dict(self.params),
            "inputs": inputs_snapshot,
        }
        
        def objective_wrapper(X):
            X = np.asarray(X, dtype=float)
            # 2026-12-17l: one bar per iteration, removed when the iteration is done (leave=False), with
            # the status of the previous iteration (was a bar kept on screen at each iteration)
            with tqdm_joblib(tqdm(total=len(X), desc=f"Turbine iteration {self.pso_iteration + 1}", unit="pt",
                                  leave=False, ncols=120, dynamic_ncols=False,
                                  postfix=getattr(self, 'pso_status_short', None))):
                results = Parallel(n_jobs=n_jobs, backend=backend, batch_size=chunksize)(
                    delayed(_eval_particle)(
                        xi, snapshot["cls"], snapshot["fluid"],
                        snapshot["params"], snapshot["inputs"]
                    ) for xi in X
                )
            # results: list of (cost, W_dot)
            costs = [r[0] for r in results]
            self.report_pso_iteration(costs)
            return np.asarray(costs, dtype=float)
    
    
        # --- PSO optimizer --- Stop: the best cost changes by less than ftol (relative) during
        # ftol_iter = 3 iterations (former patience), or max_iter iterations.
        optimizer = ps.single.GlobalBestPSO(
            n_particles=n_particles, dimensions=dimensions,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=bounds,
            ftol=1e-3, ftol_iter=3,
        )

        # Display of the objective at each iteration (report_pso_iteration)
        self.pso_verbose = verbose
        self.pso_iteration = 0
        self.pso_best_obj = np.inf
        self.pso_bar_mode = True           # 2026-12-17l: status in the bar, last one printed at the end
        self.pso_status_short = None
        self.pso_status_text = None

        # One optimize() call (T49, 2026-12-15): repeated optimize(iters=1) calls reset the personal
        # bests; no W_dot raise (T48: Dh0 is converged per particle in design_system, the guess
        # inputs['W_dot'] stays fixed so that the objective does not change between iterations).
        optimizer.optimize(objective_wrapper, iters=max_iter, verbose=False)
        if verbose and self.pso_status_text:
            print(self.pso_status_text)

        best_pos = optimizer.swarm.best_pos
    
        # Finalize
        self.design_system(best_pos)
        self.rotor_meridional_channel()   # 2026-12-17 z: Bezier meridional channel of the final design
        self.rotor_camberline()           # 2026-12-17 aa: blade angle / wrap angle on that channel
        # self.cost_estimation()
        self.cost_estimation()

        if __name__ == "__main__":
            print(f"Work Coef : {self.inputs['psi']}")
            print(f"Flow Coef : {self.inputs['phi']}")
            print(f"Xhi : {self.inputs['xhi']}")
            print(f"r5_r4_ratio : {self.params['r5_r4_ratio']}")
            print(f"r5h_r5t_ratio  : {self.params['r5h_r5t_ratio']}")
        
            print(f"P_in : {self.total_states['P'][0]} [Pa]")
            print(f"P_out: {self.static_states['P'][4]} [Pa]")
            print(f"Omega: {self.Omega} [RPM]")
            print(f"eta_is: {self.eta_is}")
            print(f"W_dot : {self.W_dot} [W]")
            
            print(f"r4 : {self.params['r4']} [m]")
            print(f"r5 : {self.params['r5']} [m]")
                
        return best_pos

if __name__ == "__main__":
    Turb = RadialTurbineMeanLineDesign('CO2')
    
    Turb.set_inputs(
        mdot = 100, # kg/s
        W_dot = 4.69*1e6, # W
        p0_su = 140*1e5, # Pa
        T0_su = 273.15 + 121, # K
        p_ex = 39.8*1e5, # Pa
        )
    
    Turb.set_parameters(
        r5_r4_bounds = [0.3,0.7], # [-] : r5/r4 ratio
        psi_bounds = [0.5, 1.5],
        phi_bounds = [0.3, 0.6],
        xhi_bounds = [0.3, 0.6],
        r5h_r5t_bounds = [0.3, 0.4], # [-] : hub_tip ratio at the exit
        
        S_b4_ratio = 1.05, # flow path length to blade height ratio -> from 1 to 2 depending on the app, 1.05 max for CO2
        t_TE_c_S_max = 0.02, # [-]
        t_TE_S = 5*1e-4, # [m]
        cl_a = 0.4*1e-3, # [m] : Axial clearance
        cl_r = 0.4*1e-3, # [m] : Radial clearance
        
        damping = 0.5, # [-]
        r5t_guess = 0.15, # [m]
        r4_guess = 0.22, # [m]
        )
        
    Turb.design_parallel(max_iter=3, n_jobs=-1)

