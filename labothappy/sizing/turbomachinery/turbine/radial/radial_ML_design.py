# -*- coding: utf-8 -*-
"""
Created on Thu Aug 21 13:31:47 2025

@author: Basile
"""

from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.turbomachinery.loss_models.radial_turbine_losses import nozzle_losses, rotor_losses
# T42 (2026-12-14): Anderson acceleration of the stator / rotor fixed point (axial Aungier model)
from labothappy.toolbox.helper_function.anderson_mixer import AndersonMixer

from CoolProp.CoolProp import PropsSI
from scipy.optimize import fsolve, minimize, root, least_squares, brentq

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
            "type": "Radial Turbine",
            "mdot_rated": self.inputs['mdot'],
            "Wdot_rated": self.W_dot,   # 2026-12-23: solved power [W] (was the first guess)
            "N_rot_rated": self.Omega*60/(2*np.pi),   # 2026-12-23: [rpm] (was rad/s)
            "total_to_static_efficiency": self.eta_is,
            "total_to_total_efficiency": self.eta_is_tt,   # 2026-12-22
            "DP_rated": round(self.inputs['p0_su']/self.inputs['p_ex'],2),
            "n_stages": 1,
            
            "p0_su": self.inputs['p0_su'],
            "T0_su": self.inputs['T0_su'],
            "p_ex": self.inputs['p_ex'],
                        
            'cl_a': self.params['cl_a'],
            'cl_r': self.params['cl_r'],
            
            'gamma_S': self.params['gamma_S'],   # [rad], from radial
            'o_S': self.params['o_S'],
            'r_th': self.params['r_th'],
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

            # 2026-12-24: also needed by the off-design model RadialTurbineMeanLine (blade numbers, stator inlet
            # vane angle, rotor outlet blade angle = design flow angle beta5, no deviation) [-, -, rad, rad]
            'n_blades_S': int(self.n_blades_S),
            'n_blades_R': int(self.n_blades_R),
            'xhi2': self.params['beta2_S'],
            'xhi5': self.Vel_Tri_R['beta5'],
            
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
    # the former serial file (adiabatic stator h03 = h02). Solver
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

        x0 = getattr(self, '_x_rotor', None)
        if x0 is None:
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
        self._x_rotor = self.sol_rotor.x
        # convergence measure as before: sum of the squared relative residuals [-]
        self.rotor_residual = np.sum(self.sol_rotor.fun**2)
        
        self.losses['Dh_R_incidence'] = self.rotor_losses['Dh_inc']
        self.losses['Dh_R_passage'] = self.rotor_losses['Dh_p']
        self.losses['Dh_R_clearance'] = self.rotor_losses['Dh_cl']
        self.losses['Dh_R_TE'] = self.rotor_losses['Dh_TE']
        self.losses['Dh_R_tot'] = self.rotor_losses['Dh_tot']
                
        return
        
    def stator_vane_geometry(self, gamma):
        """
        Two adjacent stator vanes with a straight chord (theta_n = 0, Aqel 2023 Table 5.1) at the
        setting angle gamma [rad], measured from the RADIAL direction at the trailing edge
        (2026-12-23). Construction of Aqel 2023 sec. 5.5.4, after Aungier 2006.
        Uses params r3, chord_S, t2, t3, tmaxS [m] and n_blades_S.
        Returns: o  = throat opening [m]: distance from the trailing edge of one vane to the chord
                      of the next one, minus the half thicknesses of both vanes
                 r_th = radius of the middle of the throat [m]
                 r2   = leading edge radius [m]
                 beta2 = vane angle at the leading edge, from the local radial direction [rad]
        Vane thickness: t2 at the leading edge, tmax at d/c = 0.4, t3 at the trailing edge (Aqel
        Table 5.1), linear in between (simplification: Aungier's thickness law not available).
        """
        r3, c = self.params['r3'], self.params['chord_S']
        t2, t3, tmax = self.params['t2'], self.params['t3'], self.params['tmaxS']
        pitch_angle = 2*np.pi/self.n_blades_S

        # Trailing edge of the vane at (r3, 0); chord direction towards its leading edge
        ux, uy = np.cos(gamma), np.sin(gamma)
        # Trailing edge of the neighbour facing the chord
        xn, yn = r3*np.cos(pitch_angle), r3*np.sin(pitch_angle)
        # Closest chord point: distance l from the trailing edge (0 <= l <= c)
        l = min(max((xn - r3)*ux + yn*uy, 0.0), c)
        xf, yf = r3 + l*ux, l*uy
        x_c = 1 - l/c       # position from the leading edge [-]
        t_foot = np.interp(x_c, [0.0, 0.4, 1.0], [t2, tmax, t3])
        o = np.hypot(xn - xf, yn - yf) - t_foot/2 - t3/2
        r_th = np.hypot(0.5*(xn + xf), 0.5*(yn + yf))

        r2 = np.sqrt(r3**2 + c**2 + 2*r3*c*np.cos(gamma))
        beta2 = np.arcsin(r3*np.sin(gamma)/r2)   # sine rule (centre, trailing edge, leading edge)
        return o, r_th, r2, beta2

    def designStator(self):

        "1) -------- (2) Volute Outlet ------------------------"
  
        p0loss_volute = self.losses['DP0_S_volute'] # asssumption
        
        p0_2 = self.total_states['P'][0] - p0loss_volute

        # 2026-12-22 (volute loss of the geometry model): adiabatic volute, the TOTAL ENTHALPY is
        # kept, h02 = h01 (was T02 = T01: not the same for a real gas, Joule-Thomson). Same state
        # when p0loss_volute = 0 (Aqel model).
        self.update_total_AS(CP.HmassP_INPUTS, self.total_states['H'][0], p0_2, 2)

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
            # deflection theta_n = 0: straight vanes (stator_vane_geometry)
            # d_c_ratio = 0.4 (in stator_vane_geometry)
            t2_c_ratio = 0.012
            t3_c_ratio = 0.025
            tmax_c_ratio = 0.06
            
            
            self.params['pitch_S'] = S3 = 2*np.pi*self.params['r3']/n_s
            self.params['chord_S'] = c = S3/S3_c_ratio
            # d = d_c_ratio*c
            self.params['t2'] = t2_c_ratio*c
            self.params['t3'] = t3_c_ratio*c
            self.params['tmaxS'] = tmax_c_ratio*c
            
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

            # 2026-12-23: setting angle gamma_S [rad, from radial] such that the opening between two
            # adjacent vanes is the required one, o_th = S3 cos(alpha_th) (Aqel 2023 eq. 5.60-5.65);
            # r_th comes from the same construction. Was r_th = r3 + c/2 sin(alpha3), but alpha3 is
            # measured from the radial direction.
            def alpha_throat(r_th):
                return np.arctan((self.params['r3']/r_th)*(rho_th/self.static_states['D'][2])*np.tan(alpha3))

            def opening_error(gamma):
                o, r_th, _, _ = self.stator_vane_geometry(gamma)
                return (o - S3*np.cos(alpha_throat(r_th)))/S3

            gamma_max = np.radians(89.0)
            
            if opening_error(0.0)*opening_error(gamma_max) > 0:
                raise ValueError("stator: no setting angle gives the required throat opening")
                
            gamma_S = brentq(opening_error, 0.0, gamma_max, xtol=1e-13, rtol=1e-13)
            _, r_th, r2, beta2 = self.stator_vane_geometry(gamma_S)
            alpha_th = alpha_throat(r_th)
            o_th = S3*np.cos(alpha_th)

            self.params['gamma_S'] = gamma_S
            self.params['r_th'] = r_th
            self.params['o_S'] = o_th
            self.params['r2'] = r2
            self.params['beta2_S'] = beta2

            # T56 (2): throat area normal to the flow (Aqel 2023 eq. 5.61-5.62)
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
        x0 = getattr(self, '_x_stator', None)
        if x0 is None:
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
        self._x_stator = self.sol_stator1.x
        
        # # Check result
        # if sol.success:
        #     print("Solver succeeded!")
        # else:
        #     print("Solver failed.")
        
        # print("Message:", sol.message)
        # print("Solution:", sol.x)
        
        "4) -------- (2) Stator Inlet ------------------------"
        
        # 2026-12-23: r2 and the vane angle beta2 come from the vane construction (setting angle
        # included), and the flow is aligned with the vane: alpha2 = beta2. Aqel eq. 5.67-5.68 gives
        # alpha2 = beta2 - i* sign(beta3 - beta2), beta = camberline angles: with theta_n = 0 the sign
        # is that of 0, so no incidence correction (|i*| = 1.6 deg). Was: angles computed with tmax
        # as camber and relative to the chord, sign given by the round-off (11.9, 13.5 or 15.1 deg).
        self.Vel_Tri_S['alpha2'] = self.params['beta2_S']
        self.params['b2'] = self.params['b3']

        def stator_inlet_calc(x):
            rho2 = x[0]
            # T28 (2026-12-15): the mass flow gives the meridional (radial) component vm2; the
            # absolute velocity includes the swirl of the inlet angle alpha2: v2 = vm2 / cos(alpha2)
            vm2 = self.inputs['mdot']/(2*np.pi*self.params['r2']*self.params['b2']*rho2)
            self.Vel_Tri_S['v2'] = v2 = vm2/np.cos(self.Vel_Tri_S['alpha2'])
            h2 = self.total_states['H'][0] - v2**2 / 2
            
            # 2026-12-22: static state 2 at the entropy of the total state 2 (index 1; was the
            # inlet entropy, index 0: same when the volute loss is 0)
            self.AS.update(CP.HmassSmass_INPUTS, h2, self.total_states['S'][1])
            rho2_calc = self.AS.rhomass()

            return np.array([rho2 - rho2_calc])

        x0 = [self.total_states['D'][1]]   # 2026-12-22: total density at 2 (was 1)
        
        [rho_lo] = [self.static_states['D'][2]]
        [rho_hi] = [self.total_states['D'][1]]   # 2026-12-22: total density at 2 (was 1)
        
        self.sol_stator2 = least_squares(stator_inlet_calc, x0,
                    bounds=([rho_lo],[rho_hi]),
                    method='trf', xtol=self.solver_tol, ftol=self.solver_tol, gtol=self.solver_tol)

        h2 = self.total_states['H'][0] - self.Vel_Tri_S['v2']**2 / 2
        s2 = PropsSI('S', 'D', self.sol_stator2.x[0], 'H', h2, self.fluid)

        self.update_static_AS(CP.HmassSmass_INPUTS, h2, s2, 2)

        return
     
    def design_point(self, psi, phi, xhi, r5_r4_ratio, r5h_r5t_ratio):
        """One design, without optimisation (2026-12-23, replaces the serial file
        mean_line_radial_turbine_loss_model_design.py). psi = Dh0/u4^2, phi = vm5/u4, xhi = vm5/vm4, radius
        ratios r5/r4 and r5h/r5t [-]. inputs['W_dot'] is only the first guess of the power.
        Raises RuntimeError with the reason when the design is rejected. Returns eta_is (total-to-static)."""
        if self.design_system([psi, phi, xhi, r5_r4_ratio, r5h_r5t_ratio]) >= 1000:
            raise RuntimeError(f"radial turbine design rejected: {self.reject_reason}")
        return self.eta_is

    def design_system(self, x):
        """Objective of the optimizer for the design variables x (imposed pressures).

        T4 (2026-12-14): rotor energy balance. The velocity triangles are sized with the Euler
        work Dh0 [J/kg]; the outlet state comes from the loss model at the imposed p_ex. Dh0 is
        iterated until it equals the work of the solved design, h01 - h05 [J/kg]. First guess:
        inputs['W_dot'] / inputs['mdot'] (kept fixed during the PSO since 2026-12-15). A design
        whose balance does not converge is rejected (obj = 1000).
        Optional parameters: 'Dh0_rel_tol' (default 5e-4), 'Dh0_max_iter' (default 20),
        'solver_tol' (tolerance of the rotor / stator solvers, default 1e-10), 'r5t_r4_max' (largest r5t/r4,
        default: no limit). Reason of a rejection: self.reject_reason.
        Results: self.W_dot [W], self.eta_is (total-to-static), self.Dh0_converged.
        """
        # 2026-12-23: solutions of the previous pass, first guesses of the next one (faster, same solution). Reset
        # here: the result does not depend on the previous design.
        self._x_rotor = self._x_stator = self._x_FP = None
        self.reject_reason = None
        self.Dh0_converged = False

        # 2026-12-23: optional limit on r5t/r4 (sharp turn of the shroud, not seen by the losses), known before the
        # solve: r5^2 = (r5t^2 + r5h^2)/2
        r5t_r4_max = self.params.get('r5t_r4_max')
        if r5t_r4_max is not None:
            r5t_r4 = x[3]*np.sqrt(2/(1 + x[4]**2))
            if r5t_r4 > r5t_r4_max:
                self.W_dot = 0
                self.reject_reason = f"r5t/r4 = {r5t_r4:.3f} > r5t_r4_max = {r5t_r4_max}"
                return 1000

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
                    if not self.solver_residuals_ok:
                        self.reject_reason = (f"solve not converged or choked throat (M_th = {self.M_th:.3f}, residuals "
                                              f"rotor {self.rotor_residual:.1e}, stator {self.stator_residual:.1e})")
                    else:
                        self.reject_reason = (f"Mach number above M_max: {self.M_max_where} = {self.M_max_design:.3f} > "
                                              f"{self.params.get('M_max', 0.9)}")
                    return 1000
                return obj

            # New Euler work for the next pass
            self.Dh0 = Dh0_actual

        # Energy balance not converged: design rejected
        self.reject_reason = f"rotor energy balance not converged in {max_iter} iterations"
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
            x_in = getattr(self, '_x_FP', None)
            if x_in is None:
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
                self.reject_reason = f"stator / rotor coupling not converged in {max_iter} iterations"
                return 1000   # coupling not converged: design rejected
            self._x_FP = x_in
            
            self.designRotor()
        
        except TimeoutError:
            self.reject_reason = f"more than {max_seconds} s for one pass"
            obj = 1000
            # print(f"Fail time: {obj}")
            return obj
    
        except Exception as error:
            self.reject_reason = f"{type(error).__name__}: {error}"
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
        self.params['Omega'] = self.Vel_Tri_R['u4']/self.params['r4'] * 60 / (2*np.pi)
        self.W_dot = self.inputs['mdot']*(hin-hout_total)   # T3: W = mdot (h01 - h05)
                
        # T3: total-to-static efficiency eta_ts = (h01 - h05)/(h01 - h5s)
        self.eta_is = (hin - hout_total)/(hin - self.hout_s)
        # total-to-total (2026-12-22, Basile): p05 from (h05, s5),
        # eta_tt = (h01 - h05) / (h01 - h05s), h05s = h(p05, s01)
        self.AS.update(CP.HmassSmass_INPUTS, hout_total, self.static_states['S'][4])
        self.AS.update(CP.PSmass_INPUTS, self.AS.p(), self.static_states['S'][0])
        self.eta_is_tt = (hin - hout_total)/(hin - self.AS.hmass())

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
                self.reject_reason = "entropy decreases along the turbine"
                return obj  
            else:
                obj = -self.eta_is
        else:
            obj = 1000
            self.reject_reason = "rotor or stator solver failed"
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

    # 2026-12-22 (Basile: two radial models): the rotor meridional channel and camberline (2026-12-17 z, aa)
    # moved to radial_turbine_geometry_design.py (RadialTurbineGeometryDesign, subclass of this class).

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
        # design shows it in the progress bar of the next iteration and prints the last one.
        self.pso_status_text = (f"Iteration {self.pso_iteration:3d} | best objective {self.pso_best_obj:.5f} | "
                                f"best of this iteration {best_now:.5f} | successful designs {n_valid}/{len(costs)}")
        self.pso_status_short = {"best": f"{self.pso_best_obj:.5f}", "successful": f"{n_valid}/{len(costs)}"}
        if getattr(self, 'pso_bar_mode', False):
            return
        width = getattr(self, 'pso_status_len', 0)
        print("\r" + self.pso_status_text.ljust(width), end="", flush=True)
        self.pso_status_len = len(self.pso_status_text)

    def design(self, n_jobs=-1, backend="loky", chunksize="auto", n_particles = 30, max_iter=50,
                        verbose=True, patience = None):
        os.environ["PYTHONWARNINGS"] = "ignore" 
        
        if patience is None:
            patience = max_iter
        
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
            ftol=1e-3, ftol_iter=patience,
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
            print(f"Omega: {self.Omega*60/(2*np.pi)} [RPM]")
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
        # 2026-12-23: design ranges of Aqel 2023 (PhD thesis, Brunel), Table 6.5. Were psi 0.5-1.5, phi 0.3-0.6,
        # xhi 0.3-0.6, r5h/r5t 0.3-0.4, no limit on r5t/r4
        psi_bounds = [0.85, 1.0], # [-] : Dh0/u4^2
        phi_bounds = [0.2, 0.3], # [-] : vm5/u4
        xhi_bounds = [1.0, 1.5], # [-] : vm5/vm4
        r5_r4_bounds = [0.3, 0.7], # [-] : r5/r4 ratio
        r5h_r5t_bounds = [0.4, 0.7], # [-] : hub_tip ratio at the exit
        r5t_r4_max = 0.7, # [-] : largest rotor outlet tip radius / inlet radius (optional)
        
        S_b4_ratio = 1.05, # flow path length to blade height ratio -> from 1 to 2 depending on the app, 1.05 max for CO2
        t_TE_c_S_max = 0.02, # [-]
        t_TE_S = 5*1e-4, # [m]
        cl_a = 0.4*1e-3, # [m] : Axial clearance
        cl_r = 0.4*1e-3, # [m] : Radial clearance
        
        damping = 0.5, # [-]
        r5t_guess = 0.15, # [m]
        r4_guess = 0.22, # [m]
        )
        
    Turb.design(max_iter=50, n_jobs=-1, patience = 10)

