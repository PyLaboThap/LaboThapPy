#!/usr/bin/python3

# --- loading libraries 

from labothappy.connector.mass_connector import MassConnector
from labothappy.correlations.turbomachinery.loss_models.aungier_axial_turbine import aungier_loss_model

from labothappy.component.expander.turbine_mean_line_Aungier import AxialTurbineMeanLine
from CoolProp.CoolProp import PropsSI
from scipy.optimize import brentq, root_scalar
import pyswarms as ps
 
import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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

# right above _eval_particle (near your joblib imports)
_SOLVER = None
# 2026-12-17 w (Basile: "Corrige le cache solver"): the worker solver is cached per process, but
# rebuilt when the case changes (class, fluid, parameters or inputs). Was built on the first call
# only: the loky workers are reused between design_parallel calls of one session, so a second case
# ran with the fluid and parameters of the first one.
import pickle
_SOLVER_KEY = None

def _case_key(cls, fluid, *dicts):
    """Bytes identifying one case (class, fluid, parameter / input dicts)."""
    return pickle.dumps((cls.__module__, cls.__qualname__, fluid) + dicts, protocol=pickle.HIGHEST_PROTOCOL)

@contextmanager
def tqdm_joblib(tqdm_object):
    """Context manager to patch joblib to report into a single tqdm progress bar."""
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
        # IMPORTANT: do not close here; caller will close once total run finishes

# --- worker for joblib ---
def _eval_particle(x, cls, fluid, params, stage_params, inputs):
    """Evaluate one particle using a per-process cached solver."""
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("NUMEXPR_MAX_THREADS", "1")

    global _SOLVER, _SOLVER_KEY
    key = _case_key(cls, fluid, params, stage_params, inputs)
    if _SOLVER is None or key != _SOLVER_KEY:   # 2026-12-17 w: new case -> new solver
        s = cls(fluid)
        s.set_parameters(**params)
        if stage_params:
            s.set_stage_parameters(**stage_params)
        s.set_inputs(**inputs)
        _SOLVER = s
        _SOLVER_KEY = key

    # Re-apply inputs every call to avoid cross-particle contamination
    _SOLVER.set_inputs(**inputs)
    _SOLVER.W_dot = 0  # start clean for this evaluation

    x = np.asarray(x, dtype=float)
    cost = float(_SOLVER.design_system(x))
    Wdot = float(_SOLVER.W_dot)

    # If this candidate is allowable, prepare a compact record to send back
    allow_rec = None
    
    if cost < 10000:  # your “allowable” condition
        allow_rec = (
            _SOLVER.obj,
            _SOLVER.eta_is,
            _SOLVER.W_dot,
            _SOLVER.psi, _SOLVER.phi, _SOLVER.R,
            _SOLVER.params['Re_min'],
            _SOLVER.x4_record(),
            _SOLVER.params['M_1_st'],
            _SOLVER.params['Re_min_R']   # 2026-12-22: record[3:] = design vector x (7 entries)
        )

    return cost, Wdot, allow_rec

#%%

class AxialTurbineMeanLineDesign(object):

    def __init__(self, fluid):
        # Inputs
        self.inputs = {}
        
        # Params
        self.params = {}

        # Abstract State 
        self.fluid = fluid
        # self.AS = CP.AbstractState('HEOS', fluid)
        self.AS = CP.AbstractState("BICUBIC&HEOS", fluid)
        
        # Blade Dictionnary
        self.stages = []

        # Velocity Triangle Data
        self.Vel_Tri = {}
        self.Vel_Tri_Last_Stage = {}
        
        # Blade Row Efficiency
        self.eta_blade_row = None
        self.allowable_positions = []
        self.W_dot = 0
        
        self.CAPEX = {}

    def reset(self):

        # self.AS (BICUBIC&HEOS) is created once in __init__ and kept (speed-up 2026-12-15:
        # creating it costs ~4 ms per design pass)
        
        # Blade Dictionnary
        self.stages = []
        
        # Velocity Triangle Data
        self.Vel_Tri = {}
        self.Vel_Tri_Last_Stage = {}
        
        # Blade Row Efficiency
        self.eta_blade_row = None
        self.n_blade = []              # <-- make sure it always exists

        return
    # ---------------- Stage Sub Class ----------------------------------------------------------------------
    
    class stage(object):
        
        # AbstractStates shared by all stage objects, one pair per fluid (speed-up 2026-12-15:
        # creating a table AbstractState costs ~1.2 ms and ~30 stage objects are made per particle)
        shared_AS = {}

        def __init__(self, fluid):
            self.total_states = {
                'H': np.empty(3, dtype=np.float64),
                'S': np.empty(3, dtype=np.float64),
                'P': np.empty(3, dtype=np.float64),
                'D': np.empty(3, dtype=np.float64),
                'A': np.empty(3, dtype=np.float64),
                'V': np.empty(3, dtype=np.float64),
            }
            self.static_states = {
                k: np.empty(3, dtype=np.float64) for k in self.total_states
            }
            
            self._last_update = {'tot': None, 'stat': None}
            
            # Fluid states (speed-up 2026-12-15): tables BICUBIC&HEOS for (h, p) and (p, s) inputs
            # (~3 us per update instead of ~160 us with HEOS); HEOS for PT inputs, for the first
            # (h, s) state of the stage and as fallback. self.AS = the AbstractState holding the
            # last computed state (read by update_total_AS / update_static_AS).
            if fluid not in self.shared_AS:
                self.shared_AS[fluid] = (CP.AbstractState('HEOS', fluid),
                                         CP.AbstractState('BICUBIC&HEOS', fluid))
            self.AS_heos = self.shared_AS[fluid][0]
            self.AS_tab = self.shared_AS[fluid][1]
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
            
            self.stage = None
            self.AR = None
            
            self.xhi_S1 = None
            self.xhi_S2 = None
            
            self.xhi_R1 = None
            self.xhi_R2 = None


        def _maybe_update(self, kind, CP_INPUTS, a, b):
            """
            Compute the fluid state from the inputs (a, b) and leave it in self.AS.
            The AbstractStates are shared by all stages (2026-12-15), so the update is never
            skipped: another stage may have changed the shared state since the last call
            (the former T1 cache skipped 0 updates in practice). Returns True.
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
                    # The tables do not accept (h, s): Newton on the pressure with (p, s) inputs.
                    # At constant entropy dh = dp / rho, so p_new = p + rho (h_target - h(p, s)).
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
                # Outside the tables or Newton not converged: exact HEOS state
                self.AS_heos.update(CP_INPUTS, a, b)
                self.AS = self.AS_heos
            self.p_last = self.AS.p()
            return True
    
        def update_total_AS(self, CP_INPUTS, a, b, position):
            i = int(position-1)
            self._maybe_update('tot', CP_INPUTS, a, b)
            AS = self.AS
            T = self.total_states
            T['H'][i] = AS.hmass()
            T['S'][i] = AS.smass()
            T['P'][i] = AS.p()
            T['D'][i] = AS.rhomass()
            try:   T['A'][i] = AS.speed_sound()
            except Exception: T['A'][i] = -1.0
            T['V'][i] = AS.viscosity()
    
        def update_static_AS(self, CP_INPUTS, a, b, position):
            i = int(position-1)
            self._maybe_update('stat', CP_INPUTS, a, b)
            AS = self.AS
            S = self.static_states
            S['H'][i] = AS.hmass()
            S['S'][i] = AS.smass()
            S['P'][i] = AS.p()
            S['D'][i] = AS.rhomass()
            try:   S['A'][i] = AS.speed_sound()
            except Exception: S['A'][i] = -1.0
            S['V'][i] = AS.viscosity()

        def get_total_prop(self, prop, position):
            value = self.total_states[prop][position-1]
            return value
        
        def get_static_prop(self, prop, position):
            value = self.static_states[prop][position-1]
            return value
    
    # --- Anderson acceleration helper -------------------------------------------
    
    class AndersonMixer:
        """
        Anderson acceleration (type-I) for fixed-point problems x = g(x).
        Designed for small vectors (here: 2D). Stable and fast.
        """
        def __init__(self, m=2, beta=0.5, damping=0.3, reg=1e-10):
            self.m = int(m)            # history size
            self.beta = float(beta)    # relaxation on AA step
            self.damping = float(damping)  # fallback Picard damping
            self.reg = float(reg)      # Tikhonov regularization
            self.reset()
    
        def reset(self):
            self.x_hist = []
            self.f_hist = []
            self.k = 0
    
        def step(self, xk, gk):
            """Return next iterate given x_k and g(x_k)."""
            fk = gk - xk
    
            # first step: simple damped Picard
            if self.k == 0:
                x_next = (1.0 - self.damping) * xk + self.damping * gk
                self.x_hist = [xk.copy()]
                self.f_hist = [fk.copy()]
                self.k = 1
                return x_next
    
            # build ΔF and ΔX columns from last m steps
            x_stack = self.x_hist[-self.m:] + [xk]
            f_stack = self.f_hist[-self.m:] + [fk]
            dF_cols, dX_cols = [], []
            for j in range(1, len(f_stack)):
                dF_cols.append(f_stack[j] - f_stack[j-1])
                dX_cols.append(x_stack[j] - x_stack[j-1])
    
            if not dF_cols:  # safety
                return (1.0 - self.damping) * xk + self.damping * gk
    
            dF = np.column_stack(dF_cols)
            dX = np.column_stack(dX_cols)
    
            # solve (dF^T dF + reg I) alpha = dF^T f_k
            AtA = dF.T @ dF
            rhs = dF.T @ fk
            AtA.flat[::AtA.shape[0] + 1] += self.reg  # regularize
    
            try:
                alpha = np.linalg.solve(AtA, rhs)
                x_aa = gk - dX @ alpha               # AA-I formula
                x_next = (1.0 - self.beta) * gk + self.beta * x_aa
            except np.linalg.LinAlgError:
                x_next = (1.0 - self.damping) * xk + self.damping * gk
    
            # update history
            self.x_hist.append(xk.copy())
            self.f_hist.append(fk.copy())
            if len(self.x_hist) > self.m + 1:
                self.x_hist = self.x_hist[-(self.m+1):]
                self.f_hist = self.f_hist[-(self.m+1):]
            self.k += 1
            return x_next
    
    
    def solve_fixed_point(self, func, x0, mixer, tol=None, max_iter=100):
        """
        Generic fixed-point driver. func(x) must return g(x).
        Uses the residual sum(|(x-g)/g|) like your profiler loop.
        tol: residual tolerance; None -> params 'fp_tol' (default 1e-4; was 1e-6, speed-up 2026-12-15:
        eta_is changes by less than 1e-4 on the TCO2 test particles).
        T25 (2026-12-16): raises RuntimeError when the residual is still above tol after max_iter
        iterations (was: returned the last iterate silently). The callers catch it and reject the
        design (obj = 10000), as the ISRE model does.
        """
        if tol is None:
            tol = self.params.get('fp_tol', 1e-4)
        x = np.asarray(x0, dtype=float)
        for it in range(max_iter):
            g = np.asarray(func(x), dtype=float)
            res = np.sum(np.abs((x - g) / np.maximum(1e-12, np.abs(g))))
            if res <= tol:
                return g, it + 1
            x = mixer.step(x, g)
        raise RuntimeError(f"blade row fixed point not converged in {max_iter} iterations "
                           f"(residual {res:.2e} > {tol:.1e})")
        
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
        
        p = [self.stages[0].get_static_prop('P',1)]
        s = [self.stages[0].get_static_prop('S',1)]
        h = [self.stages[0].get_static_prop('H',1)]
        
        for i in range(self.nStages):
            p.append(self.stages[i].get_static_prop('P',2))
            p.append(self.stages[i].get_static_prop('P',3))
        
            s.append(self.stages[i].get_static_prop('S',2))
            s.append(self.stages[i].get_static_prop('S',3))
            
            h.append(self.stages[i].get_static_prop('H',2))
            h.append(self.stages[i].get_static_prop('H',3))
        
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

    # ---------------- Export Geom ------------------------------------------------------------------------
    
    def export_params(self, turb_var_name: str = "Turb_OD"):
        """
        Print a ready-to-copy call to set_parameters() with selected parameters,
        mixing values from self.params, self, and self.inputs as specified.
        """
        # --- keys to pull from self.params (fallback to attributes if missing) ---
        param_keys = ["damping", "delta_tip", "N_lw", "D_lw", "e_blade", "Omega_rated"]
    
        selected = {}
    
        # 1) Derived/off-design style entries from attributes & inputs
        r_m = getattr(self, "r_m", None)
        nStages = getattr(self, "nStages", None)
    
        mdot_rated = None
        if hasattr(self, "inputs"):
            mdot_rated = self.inputs.get("mdot", self.inputs.get("m_dot"))
    
        DP_rated = None
        if hasattr(self, "inputs"):
            # Robust name fallbacks
            p0_su = (self.inputs.get("p0_su", None) or
                     self.inputs.get("P0_su", None) or
                     self.inputs.get("P_su", None))
            p_ex  = (self.inputs.get("p_ex", None) or
                     self.inputs.get("P_ex", None))
            if p0_su is not None and p_ex not in (None, 0):
                DP_rated = p0_su / p_ex
    
        # Insert in a sensible order
        if r_m is not None:        selected["r_m"] = r_m
        if nStages is not None:    selected["nStages"] = nStages
        if mdot_rated is not None: selected["mdot_rated"] = mdot_rated
        if DP_rated is not None:   selected["DP_rated"] = DP_rated
    
        # 2) Design params from self.params (or attributes)
        for k in param_keys:
            if hasattr(self, "params") and k in self.params:
                selected[k] = self.params[k]
            elif hasattr(self, k):
                selected[k] = getattr(self, k)
    
        # --- formatting helpers ---
        def fmt(v):
            if isinstance(v, float):
                return f"{v:.12g}"
            if isinstance(v, (list, tuple)):
                inner = ", ".join(fmt(x) for x in v)
                return f"[{inner}]"
            return repr(v)
    
        args_str = ",\n    ".join(f"{k} = {fmt(v)}" for k, v in selected.items())

    def export_stage_vectors(self):
        """
        Export stage geometry as Python vectors (lists), one per variable.
        Stator and rotor variables are grouped separately.
        """
        # Define stator and rotor attribute lists
        stator_vars = [
            "h_blade_S", "chord_S", "xhi_S1", "xhi_S2",
            "pitch_S", "o_S", "t_TE_S", "t_blade_S", "n_blade_S", "R_c_S", "e_S"
        ]
        rotor_vars = [
            "h_blade_R", "chord_R", "xhi_R1", "xhi_R2",
            "pitch_R", "o_R", "t_TE_R", "t_blade_R", "n_blade_R", "R_c_R", "e_R"
        ]
    
        # Helper for formatting values nicely
        def fmt(val):
            if isinstance(val, float):
                return f"{val:.10g}"
            return repr(val)
        
        # Collect and print stator arrays
        for var in stator_vars:
            values = []
            for stage in self.stages:
                values.append(getattr(stage, var, None))
            if any(v is not None for v in values):  # only print if something exists
                arr = [fmt(v) for v in values]
                print(f"{var} = [{', '.join(arr)}],")
        
        # Collect and print rotor arrays
        for var in rotor_vars:
            values = []
            for stage in self.stages:
                values.append(getattr(stage, var, None))
            if any(v is not None for v in values):
                arr = [fmt(v) for v in values]
                print(f"{var} = [{', '.join(arr)}],")
    
    def export_params_dict(self):
        
        stator_vars = [
            "h_blade_S", "chord_S", "xhi_S1", "xhi_S2",
            "pitch_S", "o_S", "t_TE_S", "t_blade_S", "n_blade_S", "R_c_S", "e_S"
        ]
        rotor_vars = [
            "h_blade_R", "chord_R", "xhi_R1", "xhi_R2",
            "pitch_R", "o_R", "t_TE_R", "t_blade_R", "n_blade_R", "R_c_R", "e_R"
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
            "N_rot_rated": self.params['Omega'],
            "total_to_static_efficiency": self.eta_is,
            "total_to_total_efficiency": self.eta_is_tt,   # 2026-12-22
            "DP_rated": round(self.inputs['p0_su']/self.inputs['p_ex'],2),
            "n_stages": self.nStages,
            
            "p0_su": self.inputs['p0_su'],
            "T0_su": self.inputs['T0_su'],
            "p_ex": self.inputs['p_ex'],
            
            "r_m" : self.r_m,
            "delta_tip" : self.params['delta_tip'],
            "N_lw" : self.params['N_lw'],
            "D_lw" : self.params['D_lw'],
            "e_blade" : self.params['e_blade'],
            
            "stator": collect(stator_vars),
            "rotor": collect(rotor_vars),
            
            "CAPEX": self.CAPEX,
        }
            
    # ---------------- Loss Models ------------------------------------------------------------------------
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
        # 2026-12-22 (Basile: "corrigeons le reste"): lower bound t_max / c of Kacker & Okapuu 1982
        # (Agromayor & Nord 2019 eq. 30), was 0.1: see t_c_min
        t_min = self.t_c_min(xhi)*c
        t_max = 0.35*c

        # 2026-12-15 'o': reject (as C) instead of clipping silently (stress above the allowable)
        if t > t_max:
            raise ValueError("t_req is too high")

        t = float(np.clip(t, t_min, t_max))

        # populate stage + bending stress obtained with the final thickness [Pa]
        stage.t_blade_S = t
        z = (c**3) * (10.0 * t / c)**n / B
        stage.sigma_bmax_S = M_bending / z
        return

    def t_c_min(self, camber_deg):
        """
        Lower bound of t_max / c of the stress models (2026-12-22, Basile: "corrigeons le
        reste"; was 0.1). params['t_c_min'] (default 'KO'): 'KO' = Kacker & Okapuu 1982
        correlation of t_max / c with the camber angle theta = |theta_in - theta_out| (metal
        = flow angles at the sizing stage), as written by Agromayor & Nord 2019 (IJTPP 4:32)
        eq. 30: 0.15 for theta <= 40 deg; 0.15 + 1.25e-3 (theta - 40) for 40 < theta <= 120;
        0.25 above. A number = fixed ratio (0.1 = former bound). The stress thickness stays
        the value when larger.
        Why: the profile loss (Aungier, factor (5 t_max / c)^xi) used t/c = 0.1 on most rows,
        thinner than real blades: NASA single stage of Kofskey & Nusbaum 1972 (TN D-6967)
        t/c 0.193 / 0.172 (KO: 0.183 / 0.214); eta_ts 75.5 % with 0.1, 76.4 % with the real
        t_max (measured 80.0 %; Claude Logs/tmp/validation_1D_2026-12-22).
        """
        rule = self.params.get('t_c_min', 'KO')
        if rule != 'KO':
            return float(rule)
        theta = abs(camber_deg)
        if theta <= 40:
            return 0.15
        if theta <= 120:
            return 0.15 + 1.25e-3*(theta - 40)
        return 0.25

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
        # 2026-12-22 (Basile: "corrigeons le reste"): lower bound t_max / c of Kacker & Okapuu 1982
        # (Agromayor & Nord 2019 eq. 30), was 0.1: see t_c_min
        t_min = self.t_c_min(xhi_deg)*c
        t_max = 0.35*c

        # 2026-12-15 'o': reject (as C) instead of clipping silently (stress above the allowable)
        if t > t_max:
            raise ValueError("t_req is too high")

        t = float(np.clip(t, t_min, t_max))

        # write back + stresses obtained with the final thickness [Pa]
        stage.t_blade_R = t
        z = (c**3) * (10.0 * t / c)**n / B
        stage.sigma_bmax_R = M_bending / z
        stage.sigma_ct_R = sigma_ct
        return

    def stator_blade_row_system(self, x):
                
        stage = self.stages[self.curr_stage_index]

        # 1) Guess outlet state
        h_static_out = x[0]*1e5
        p_static_out = x[1]*1e5
        
        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 2)

        # 2026-12-22: first stator with its own inlet angle (params['alpha_in']), else
        # repeating stage
        V = self.Vel_Tri
        first = self.curr_stage_index == 0
        a1 = V['alpha1_first'] if first else V['alpha1']
        vu1 = V['vu1_first'] if first else V['vu1']
        v1 = V['v1_first'] if first else V['v1']
        solidity = self.solidityStator1 if first else self.solidityStator
        stagger = self.stagger_S1 if first else self.stagger_S
        
        v = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['vu2']**2)
        w = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['wu2']**2)
        stage.M_S = max(v,w)/stage.get_static_prop('A',2)
        
        # 2) Compute total inlet state
        hin = stage.get_static_prop('H',1)
        h0in = hin + (vu1**2 + self.Vel_Tri['vm']**2)/2
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.get_static_prop('S',1), 1)            
        
        # 3) Compute A_flow and h_blade based on r_m guess
        stage.A_flow_S = self.inputs['mdot']/(stage.get_static_prop('D',2)*self.Vel_Tri['vm'])
        stage.h_blade_S = stage.A_flow_S/(2*np.pi*self.r_m)
        
        if stage.h_blade_S > self.r_m*0.8:
            raise ValueError('')
        
        # 4) Compute cord, aspect ratio, blade pitch and blade number
                
        stage.chord_S = (self.params['Re_min']*stage.get_static_prop('V',2))/(stage.get_static_prop('D',2)*self.Vel_Tri['vm'])            
        stage.AR_S = stage.h_blade_S/stage.chord_S
        
        stage.pitch_S = stage.chord_S/solidity
        # 2026-12-16l: continuous blade count inside the fixed point (round() made it non-smooth: 2-cycle
        # between two counts, design rejected); rounded after convergence
        stage.n_blade_S = 2*np.pi*self.r_m/stage.pitch_S
        
        self.compute_stator_t_max(stage, dict(V, vu1=vu1, alpha1=a1) if first else None)
        
        # 5) Loss model
        
        camber = self.Vel_Tri['alpha2'] - a1
        
        stage.R_c_S = self.curvature_radius(stage.chord_S, camber) # circular arc (2026-12-16l)
                
        stage.M1_S = v1/stage.get_static_prop('A',1)
        stage.M2_S = self.Vel_Tri['v2']/stage.get_static_prop('A',2)
        
        # T45 (2026-12-16k); 2026-12-22: e from s/e (was R_c, see suction_back_radius)
        stage.e_S = self.suction_back_radius(stage.pitch_S, 'S')
        stage.beta_g_S = self.gauging_angle_salah(self.Vel_Tri['alpha2'], stage.M2_S, stage.pitch_S,
                                                  stage.e_S, 'S')
        stage.o_S = np.sin(stage.beta_g_S)*stage.pitch_S

        stage.t_TE_S = max(self.params['t_TE_o']*stage.o_S, self.params['t_TE_min'])   # t/o ratio, o of draft k (2026-12-16l)
        self.check_hub_passage('stator', stage.pitch_S, stage.h_blade_S, stage.t_blade_S, stage.o_S, stage.t_TE_S, stagger)   # 2026-12-17 u
        
        # 2026-12-22 (Basile: "Utilise s/e dans Km comme pour le col"): R_c arg. (K_M only) = e
        stage.Y_vec_S = aungier_loss_model(a1, self.Vel_Tri['alpha2'], stage.beta_g_S*180/np.pi, a1, stage.chord_S, 
                               0, self.params['D_lw'], self.params['e_blade'], stage.h_blade_S, stage.get_static_prop('V',2), 
                               stage.M1_S, stage.M2_S, self.params['N_lw'], stage.e_S, stage.get_static_prop('D',2), stage.pitch_S, stage.t_blade_S, stage.t_TE_S,
                               self.Vel_Tri['vm'], self.Vel_Tri['v2'],1)
                
        # stage.Y_vec_S = aungier_loss_model(self.Vel_Tri['beta1'], self.Vel_Tri['beta2'], self.Vel_Tri['beta1'], stage.chord_S, stage.delta_tip, stage.e_blade)    
        Y = stage.Y_vec_S['Y_tot']
                
        p0_out = (stage.get_total_prop('P',1) + Y * p_static_out)/(1+Y)

        # Computation of static outlet pressure
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        sout = stage.get_total_prop('S',2)
        
        hout = h0in-(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 2)
        
        pout_calc = stage.get_static_prop('P',2)

        # Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_calc, stage.get_static_prop('S',1))
        hout_s = self.AS.hmass()

        stage.eta_is_S = (stage.get_static_prop('H',1)-stage.get_static_prop('H',2))/(stage.get_static_prop('H',1)-hout_s)

        return np.array([hout, pout_calc])*1e-5 # (p_static_out - pout_calc)**2 + (h_static_out - hout)**2

    def rotor_blade_row_system(self, x):
        
        stage = self.stages[self.curr_stage_index]
        
        # 1) Guess outlet state
        [h_static_out, p_static_out] = x*1e5
        
        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 3)
        
        v = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['vu3']**2)
        w = np.sqrt(self.Vel_Tri['vm']**2 + self.Vel_Tri['wu3']**2)
        stage.M_R = max(v,w)/stage.get_static_prop('A',3)
        
        # 2) Compute total inlet state
        hin = stage.get_static_prop('H',2)
        h0in = hin + (self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)/2  
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.get_static_prop('S',2), 2)            
        
        # 3) Compute A_flow and h_blade based on r_m 
        stage.A_flow_R = self.inputs['mdot']/(stage.get_static_prop('D',3)*self.Vel_Tri['vm'])
        stage.h_blade_R = stage.A_flow_R/(2*np.pi*self.r_m)
        
        if stage.h_blade_R > self.r_m*0.8:
            raise ValueError('')
        
        # 4) Compute cord, aspect ratio, pitch and blade number
        # rotor chord from its own Reynolds number Re_min_R (x[6], 2026-12-22; was stator Re_min)
        stage.chord_R = (self.params.get('Re_min_R', self.params['Re_min'])*stage.get_static_prop('V',3))/(stage.get_static_prop('D',3)*self.Vel_Tri['vm'])            
        stage.AR_R = stage.h_blade_R/stage.chord_R
        
        stage.pitch_R = stage.chord_R/self.solidityRotor
        # 2026-12-16l: continuous blade count inside the fixed point (round() made it non-smooth: 2-cycle
        # between two counts, design rejected); rounded after convergence
        stage.n_blade_R = 2*np.pi*self.r_m/stage.pitch_R
        
        self.compute_rotor_t_max(stage)
        
        # 5) Loss model
        
        # T15 (2026-12-15): rotor camber from the RELATIVE flow angles (was alpha3 - alpha2)
        camber = self.Vel_Tri['beta3'] - self.Vel_Tri['beta2']
        
        stage.R_c_R = self.curvature_radius(stage.chord_R, camber) # circular arc (2026-12-16l)
                
        stage.M2_R = self.Vel_Tri['w2']/stage.get_static_prop('A',2)
        stage.M3_R = self.Vel_Tri['w3']/stage.get_static_prop('A',3)
        
        # T45 (2026-12-16k); 2026-12-22: e from s/e (was R_c, see suction_back_radius)
        stage.e_R = self.suction_back_radius(stage.pitch_R, 'R')
        stage.beta_g_R = self.gauging_angle_salah(self.Vel_Tri['beta3'], stage.M3_R, stage.pitch_R,
                                                  stage.e_R, 'R')
        stage.o_R = abs(np.sin(stage.beta_g_R)*stage.pitch_R)
        
        
        # T16 (2026-12-15): rotor outlet angle beta3 (was the stator outlet angle alpha2)
        stage.t_TE_R = max(self.params['t_TE_o']*stage.o_R, self.params['t_TE_min'])   # t/o ratio, o of draft k (2026-12-16l)
        self.check_hub_passage('rotor', stage.pitch_R, stage.h_blade_R, stage.t_blade_R, stage.o_R, stage.t_TE_R, self.stagger_R)   # 2026-12-17 u
        
        # 2026-12-22 (Basile: "Utilise s/e dans Km comme pour le col"): R_c arg. (K_M only) = e
        stage.Y_vec_R = aungier_loss_model(-self.Vel_Tri['beta2'], -self.Vel_Tri['beta3'], abs(stage.beta_g_R)*180/np.pi, -self.Vel_Tri['beta2'], stage.chord_R, 
                               self.params['delta_tip'], self.params['D_lw'], self.params['e_blade'], stage.h_blade_R, stage.get_static_prop('V',3), 
                               stage.M2_R, stage.M3_R, self.params['N_lw'], stage.e_R, stage.get_static_prop('D',3), stage.pitch_R, stage.t_blade_R, stage.t_TE_R,
                               self.Vel_Tri['vm'], self.Vel_Tri['w3'],1)

        Y = stage.Y_vec_R['Y_tot']
                
        p0_out = (stage.get_total_prop('P',2) + Y * p_static_out)/(1+Y)

        # Computation of static outlet pressure
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 3)
        sout = stage.get_total_prop('S',3)
        
        hout = h0in-(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 3)
        
        pout_calc = stage.get_static_prop('P',3)

        # Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_calc, stage.get_static_prop('S',2))
        hout_s = self.AS.hmass()

        stage.eta_is_R = (stage.get_static_prop('H',2)-stage.get_static_prop('H',3))/(stage.get_static_prop('H',2)-hout_s)

        return np.array([hout, pout_calc])*1e-5 # (p_static_out - pout_calc)**2 + (h_static_out - hout)**2

    def last_blade_row_system(self, x):
        # 1) Guess outlet state
        [h_static_out, p_static_out] = x*1e5
        
        stage = self.stages[-1]
        
        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 2)
        
        v = np.sqrt(self.Vel_Tri_Last_Stage['vm']**2 + self.Vel_Tri_Last_Stage['vu2']**2)
        w = np.sqrt(self.Vel_Tri_Last_Stage['vm']**2 + self.Vel_Tri_Last_Stage['wu2']**2)
        stage.M_S = max(v,w)/stage.get_static_prop('A',2)
        
        # 2) Compute total inlet state
        hin = stage.get_static_prop('H',1)
        h0in = hin + (self.Vel_Tri_Last_Stage['vu1']**2 + self.Vel_Tri_Last_Stage['vm']**2)/2  
        
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, stage.get_static_prop('S',1), 1)            
        
        # 3) Compute A_flow and h_blade based on r_m guess
        stage.A_flow_S = self.inputs['mdot']/(stage.get_static_prop('D',2)*self.Vel_Tri['vm'])
        stage.h_blade_S = stage.A_flow_S/(2*np.pi*self.r_m)

        if stage.h_blade_S > self.r_m*0.8:
            raise ValueError('')

        # 4) Compute cord, aspect ratio, blade pitch and blade number
                
        stage.chord_S = (self.params['Re_min']*stage.get_static_prop('V',2))/(stage.get_static_prop('D',2)*self.Vel_Tri['vm'])            
        stage.AR_S = stage.h_blade_S/stage.chord_S
        
        stage.pitch_S = stage.chord_S/stage.sigma_S
        stage.n_blade_S = 2*np.pi*self.r_m/stage.pitch_S   # continuous in the fixed point (2026-12-16l)
        
        # T55 (2026-12-16): triangle of the last stage (was the repeating-stage triangle)
        self.compute_stator_t_max(stage, self.Vel_Tri_Last_Stage)
        
        # 5) Loss model
        
        # T17 (2026-12-16h): geometry of the de-swirl stator from the LAST-stage triangle (was the
        # repeating-stage triangle: camber, R_c, M1, M2, beta_g, o, t_TE and deviation of a nozzle)
        VL = self.Vel_Tri_Last_Stage
        camber = VL['alpha2'] - VL['alpha1']
        
        stage.R_c_S = self.curvature_radius(stage.chord_S, camber) # circular arc (2026-12-16l)
                
        stage.M1_S = np.sqrt(VL['vm']**2 + VL['vu1']**2)/stage.get_static_prop('A',1)
        stage.M2_S = np.sqrt(VL['vm']**2 + VL['vu2']**2)/stage.get_static_prop('A',2)
        
        # Gauging angle from the tangential direction, o / s = sin(beta_g), with Salah's Ainley-Mathieson
        # outlet angle (T45, 2026-12-16k; draft h used 90 deg - |alpha2|): axial outlet alpha2 = 0
        stage.beta_g_S = self.gauging_angle_salah(VL['alpha2'], stage.M2_S, stage.pitch_S, stage.R_c_S, 'S')
        stage.o_S = np.sin(stage.beta_g_S)*stage.pitch_S

        stage.t_TE_S = max(self.params['t_TE_o']*stage.o_S, self.params['t_TE_min'])   # t/o ratio, o of draft k (2026-12-16l)
        self.check_hub_passage('de-swirl stator', stage.pitch_S, stage.h_blade_S, stage.t_blade_S, stage.o_S, stage.t_TE_S,
                               0.5*(VL['alpha1'] + VL['alpha2']))   # 2026-12-17 u
        
        # 5) Estimate pressure losses 
        # 2026-12-16n: compressor-type losses of the de-swirl stator checked on the sources (see
        # deswirl_stator_losses): Lieblein D_eq and profile loss, Howell end-wall and secondary losses.
        stage.D_eq_S, Yp, Yew, Ys = self.deswirl_stator_losses(VL['alpha1'], VL['alpha2'], stage.sigma_S, stage.AR_S)
        stage.Yp_S, stage.Yew_S, stage.Ys_S = Yp, Yew, Ys
        if stage.D_eq_S > self.params.get('D_eq_max', 2.0):   # Lieblein: stall above D_eq ~ 2 (2026-12-16n)
            raise ValueError(f"de-swirl stator stall: D_eq = {stage.D_eq_S:.3f} > {self.params.get('D_eq_max', 2.0)}")

        # Pressure loss (profile + end wall + secondary)
        DP_loss = (Yp+Yew+Ys)*(self.Vel_Tri_Last_Stage['vm']**2 + self.Vel_Tri_Last_Stage['vu1']**2)*stage.get_static_prop('D',1)/2
        p0_out = stage.get_total_prop('P',1)-DP_loss
                
        # Computation of static outlet pressure
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)
        sout = stage.get_total_prop('S',2)
        
        hout = h0in-(self.Vel_Tri_Last_Stage['vu2']**2 + self.Vel_Tri_Last_Stage['vm']**2)/2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 2)
        
        pout_calc = stage.get_static_prop('P',2)

        # Isentropic efficiency of the blade
        self.AS.update(CP.PSmass_INPUTS, pout_calc, stage.get_static_prop('S',1))
        hout_s = self.AS.hmass()

        stage.eta_is_S = (stage.get_static_prop('H',1)-stage.get_static_prop('H',2))/(stage.get_static_prop('H',1)-hout_s)

        # print(f"h0in: {h0in}")
        # print(f"h1: {stage.static_states['H'][1]}")
        # print(f"kinetic1: {(self.Vel_Tri_Last_Stage['vu1']**2 + self.Vel_Tri_Last_Stage['vm']**2)/2}")
        # print(f"h2: {stage.static_states['H'][2]}")
        # print(f"kinetic2: {(self.Vel_Tri_Last_Stage['vu2']**2 + self.Vel_Tri_Last_Stage['vm']**2)/2}")

        return np.array([hout, pout_calc])*1e-5 # return (p_static_out - pout_calc)**2 + (h_static_out - hout)**2

    def choking_margin(self, verbose=True):
        """
        Choking margin of the final design (2026-12-23): the design is given to the off-design model
        (component/expander), with the largest mass flow of each repeating row for its inlet state at the design
        point, and of the whole turbine (fixed inlet total state and speed; smaller, since the density at the
        last rows falls when the flow rises). Method: Anderson et al. 2024, J. Turbomach. 147(4) 041002.
        Returns dict(turbine = m_max / mdot, choked_row, rows = [dict(stage, row, margin = m_max / mdot, M, M_crit,
        where)]).
        """
        t = AxialTurbineMeanLine(self.fluid)
        t.set_inputs(m_dot=self.inputs['mdot'], P_su=self.inputs['p0_su'], T_su=self.inputs['T0_su'],
                     N_rot=self.omega_rads*60/(2*np.pi), P_ex=self.inputs['p_ex'], fluid=self.fluid)
        t.set_parameters(r_m=self.r_m, nStages=self.nStages, damping=self.params.get('damping', 0.3),
                         **{k: self.params[k] for k in ('delta_tip', 'N_lw', 'D_lw', 'e_blade')})
        names = [f"{n}_{r}" for r in 'SR' for n in ('h_blade', 'chord', 'pitch', 'o', 't_TE', 't_blade', 'e')]
        names += ['xhi_S1', 'xhi_S2', 'xhi_R1', 'xhi_R2']
        t.set_stage_parameters(**{n: [getattr(st, n, None) for st in self.stages] for n in names})
        t.check_calculable()
        t.check_parametrized()
        t.solve(map_case=True)
        rows = []
        for k in range(int(self.nStages)):
            for r, name in (('S', 'M2_S'), ('R', 'M3_R')):
                M = getattr(t.stages[k], name)
                limit = t.row_choking(k, r)
                rows.append(dict(stage=k+1, row=r, margin=limit['m_dot']/self.inputs['mdot'], M=M,
                                 M_crit=limit['M'], where=limit['where']))
        m_max, error = t.max_mass_flow()
        out = dict(turbine=m_max/self.inputs['mdot'], choked_row=f"{error.row}{error.stage}", rows=rows)
        if verbose:
            low = min(rows, key=lambda x: x['margin'])
            print(f"Choking : turbine at {100*out['turbine']:.1f} % of the design mass flow (row {out['choked_row']}); "
                  f"smallest row margin {100*low['margin']:.0f} % ({low['row']}{low['stage']}, M = {low['M']:.2f}, "
                  f"critical M = {low['M_crit']:.2f})")
        return out

    def max_Mach(self):
        """
        Largest Mach number of the design (2026-12-16h, Basile: "Disqualifie les designs avec M > 0.9
        de maniere generale"): blade-row inlet / outlet Mach numbers of every stage, absolute for the
        stators, relative for the rotors (M1_S, M2_S, M_S, M2_R, M3_R, M_R).
        Sets self.M_max_where (name and stage of the largest value). Designs with a value above
        params['M_max'] (default 0.9) are rejected.
        """
        M, where = 0.0, None
        for k, stage in enumerate(self.stages):
            for name in ('M1_S', 'M2_S', 'M_S', 'M2_R', 'M3_R', 'M_R'):
                value = getattr(stage, name, None)
                if value is not None and np.isfinite(value) and value > M:
                    M, where = float(value), f"{name} stage {k+1}"
        self.M_max_where = where
        return M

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

    def check_hub_passage(self, row, pitch, h, t_max, o, t_TE, stagger):
        """2026-12-17 u (Basile: geometric check at the hub, without radial equilibrium, blade section assumed
        constant along the span). Same blade count on the span, so the hub pitch is s_h = s r_h / r_m, r_h = r_m - h/2.
        Raises ValueError (design rejected) when the passage closes at the hub:
          - throat: the metal exit angle of the mean section, cos(b_out) = (o + t_TE) / s (Pritchard 85-GT-219 rule
            o = s cos(b_out) - 2 R_TE, as in the ISRE geometry model), kept at the hub: o_h = s_h cos(b_out) - t_TE <= 0;
          - thickness: t_max >= s_h cos(stagger), the distance between the chord lines of two adjacent blades
            (stagger of the circular arc, row_solidity). Simplified: necessary conditions, not a section construction.
        No value is imposed (no general hub rule was found in the literature, 2026-12-17)."""
        k = (self.r_m - h/2)/self.r_m
        s_h = k*pitch
        o_h = k*(o + t_TE) - t_TE
        if o_h <= 0:
            raise ValueError(f"{row}: throat closed at the hub (o_h = {o_h:.3e} m)")
        if t_max >= s_h*np.cos(stagger):
            raise ValueError(f"{row}: blade thickness {t_max:.3e} m >= hub passage s_h cos(stagger) = {s_h*np.cos(stagger):.3e} m")
        return s_h, o_h

    def row_solidity(self, a_in, a_out):
        """Solidity c / s (true chord) of a repeating blade row, its stagger [rad] (circular arc, Salah 2023 eq.
        3.36) and its Zweifel coefficient on the axial chord b = c cos(stagger) (2026-12-17 t)."""
        sigma_x = 2*np.cos(a_out)/np.cos(a_in)*np.sin(abs(a_out - a_in))   # (b / s) * Zweifel
        stagger = 0.5*(a_in + a_out)
        sigma = sigma_x/self.params['Zweifel']/np.cos(stagger)
        return sigma, stagger, sigma_x/(sigma*np.cos(stagger))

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

    def suction_back_radius(self, pitch, row):
        """
        2026-12-22 (Basile, option 1): e of the Ainley-Mathieson outlet angle (Salah 2023 eq.
        3.32, term 4 s/e) = radius of the rear (uncovered) suction surface between throat and
        trailing edge (Salah Table 3.2 'Radius of blade rear suction side curvature'; Dahlquist
        2009 Lund MSc: arc giving the uncovered turning). Salah takes s/e as a blade-geometry input
        (Table 3.1): e = pitch / params['s_e_ratio'] (scalar or {'S': , 'R': }), default 0.4.
        Values found: Salah Table 3.2 0.364 S / 0.235 R (140 kW air turbine); Dahlquist 2009
        0.30-0.61 (10 Siemens blades); Pritchard sections solved with this correlation + curvature
        continuity at the throat on the TCO2 points: 0.26-0.54 (Claude Logs/tmp/
        pritchard_zeta_2026-12-22). Was R_c = c / (2 sin(theta/2)) (whole-camber circular arc:
        s/R_c 0.7-1.3, 3-5x these values). Also the radius of the Aungier K_M term (M2' > 0.6)
        since 2026-12-22 (Basile: "Utilise s/e dans Km comme pour le col"; was R_c: ORC R245fa
        V1 of Da Lio 2014, s/R_c 1.1 gave K_M 6.0 at M2 0.73, stator Yp 0.12, eta_ts 82.0 vs
        89.1 %; with e: K_M 2.0, 85.3 %; Claude Logs/tmp/validation_1D_2026-12-22). Aungier's
        own definition not checked (book not available). R_c is kept for the de-swirl stator.
        """
        s_e = self.params.get('s_e_ratio', 0.4)
        if isinstance(s_e, dict):
            s_e = s_e[row]
        return pitch/s_e if s_e > 0 else np.inf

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

    def compute_deviation_stator(self, stage):
        
        delta_0S = np.arcsin((stage.o_S/stage.pitch_S)*(1+(1-stage.o_S/stage.pitch_S)*(2*stage.beta_g_S/np.pi)**2)) - stage.beta_g_S
        
        if stage.M2_S <= 0.5:
            stage.delta_S = delta_0S
        else:
            # T14 (2026-12-17g): blend f = 1 at M = 0.5 to f = 0 at M = 1; X <= 1 (f < 0 above M = 1)
            X = min(2*stage.M2_S-1, 1.0)
            stage.delta_S = delta_0S*(1-10*X**3 + 15*X**4 - 6*X**5)
        
        return 

    def compute_deviation_rotor(self, stage):
                
        delta_0R = np.arcsin((stage.o_R/stage.pitch_R)*(1+(1-stage.o_R/stage.pitch_R)*(2*stage.beta_g_R/np.pi)**2)) - abs(stage.beta_g_R)
        
        if stage.M3_R <= 0.5:
            stage.delta_R = delta_0R
        else:
            # T14 (2026-12-17g): blend f = 1 at M = 0.5 to f = 0 at M = 1; X <= 1 (f < 0 above M = 1)
            X = min(2*stage.M3_R-1, 1.0)
            stage.delta_R = delta_0R*(1-10*X**3 + 15*X**4 - 6*X**5)

        return 

    # ---------------- Flow Computations ------------------------------------------------------------------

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

    def Re_R_bounds(self):
        """
        Bounds of the rotor chord Reynolds number Re_min_R, design variable x[6] (2026-12-22):
        params['Re_R_bounds'], default params['Re_bounds'] (the stator bounds). Equal bounds
        impose the value (fix_equal_bounds).
        """
        return self.params.get('Re_R_bounds', self.params['Re_bounds'])

    def x4_record(self):
        """x[4] of the current design (2026-12-22): speed [RPM] if Omega_choices, else r_m [m]."""
        return self.params['Omega'] if "Omega_choices" in self.params else self.r_m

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

        # 2026-12-22 (Basile: "corrigeons le reste"): inlet flow angle of the FIRST stator,
        # params['alpha_in'] [deg] (signs of alpha2; 0 = axial inlet), default None: repeating stage
        # (alpha1 = alpha3, as before). NASA single stage of Kofskey & Nusbaum 1972 (axial inlet):
        # the repeating stage gave alpha1 = alpha3 = -20 deg, stator turning 86 instead of 66 deg.
        a_in = self.params.get('alpha_in', None)
        self.Vel_Tri['alpha1_first'] = self.Vel_Tri['alpha1'] if a_in is None else np.radians(a_in)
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
        self.Vel_Tri['w3'] = np.sqrt(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)

        # Angles in radians
        self.Vel_Tri_Last_Stage['alpha1'] = self.Vel_Tri['alpha3'] 
        self.Vel_Tri_Last_Stage['alpha2'] = 0

        self.Vel_Tri_Last_Stage['beta1'] = self.Vel_Tri['beta3']
        # T18 (2026-12-15): wu2 = -u -> beta2 = arctan(wu2 / vm) (sign; value not used elsewhere)
        self.Vel_Tri_Last_Stage['beta2'] = np.arctan(self.Vel_Tri_Last_Stage['wu2']/self.Vel_Tri['vm'])
        
        return 
    
    def computeBladeRow(self,stage_index,row_type):
        stage = self.stages[stage_index]

        self.curr_stage_index = stage_index
               
        if row_type == 'S': # Stator
            
            # print("Stator")
        
            RP_1_row = (self.inputs['p0_su']/self.inputs['p_ex'])**(1/(2*self.nStages))
            h_out_guess = stage.get_static_prop('H',1) - self.Dh0Stage/2
            pout_guess = stage.get_static_prop('P',1)/RP_1_row
            # sol = minimize(self.stator_blade_row_system, x0=(h_out_guess,pout_guess), args=(stage), bounds=[(stage.static_states['H'][1]-2*self.Dh0Stage, stage.static_states['H'][1]), (self.inputs['p_ex']*0.8, stage.static_states['P'][1])])         
            
            # Initial guess vector
            x0_disc = np.array([h_out_guess, pout_guess]) * 1e-5
            
            # Anderson-accelerated fixed point
            mixer = self.AndersonMixer(
                m=2,
                beta=0.5,
                damping=self.params.get('damping', 0.3),
                reg=1e-10
            )
            
            x_out, iters = self.solve_fixed_point(self.stator_blade_row_system, x0_disc, mixer, max_iter=100)
            
            # finalize at the converged point
            self.stator_blade_row_system(x_out)
            
            # 2026-12-22: first stator inlet angle (params['alpha_in'])
            V = self.Vel_Tri
            stage.xhi_S1 = V['alpha1_first'] if stage_index == 0 else V['alpha1']
            self.compute_deviation_stator(stage)
            stage.xhi_S2 = self.Vel_Tri['alpha2'] - stage.delta_S
            
            # print(f'Y_S : {stage.Y_vec_S}')

        else: # Rotor

            # print("Rotor")

            RP_1_row = (self.inputs['p0_su']/self.inputs['p_ex'])**(1/(2*self.nStages))
            h_out_guess = stage.get_static_prop('H',2) - self.Dh0Stage/2
            pout_guess = stage.get_static_prop('P',2)/RP_1_row
            # sol = minimize(self.rotor_blade_row_system, x0=(h_out_guess,pout_guess), args=(stage), bounds=[(stage.static_states['H'][1]-2*self.Dh0Stage, stage.static_states['H'][1]), (self.inputs['p_ex']*0.8, stage.static_states['P'][1])])    
            
            # Initial guess vector
            x0_disc = np.array([h_out_guess, pout_guess]) * 1e-5
            
            mixer = self.AndersonMixer(
                m=2,
                beta=0.5,
                damping=self.params.get('damping', 0.3),
                reg=1e-10
            )
            x_out, iters = self.solve_fixed_point(self.rotor_blade_row_system, x0_disc, mixer,
                                             max_iter=100)
            
            self.rotor_blade_row_system(x_out)
                        
            stage.xhi_R1 = self.Vel_Tri['beta2']
            self.compute_deviation_rotor(stage)
            stage.xhi_R2 = self.Vel_Tri['beta3'] - stage.delta_R
                        
            # print(f'Y_R : {stage.Y_vec_R}')
        return
            
    def computeRepeatingStages(self):
        
        for i in range(int(self.nStages)):
            if i == 0:
                self.computeBladeRow(i, 'S')
                self.computeBladeRow(i, 'R')

            else:
                for prop in self.stages[i].static_states.keys():
                    self.stages[i].static_states[prop][0] = self.stages[i-1].static_states[prop][2]
                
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
        stage = self.stages[-1]
        # 2026-12-16n (Basile: sigma of the de-swirl stator via D_eq, D_eq < 1.7): solidity from Lieblein's
        # D_eq at the target params['D_eq_deswirl'] (default 1.7), at least the repeating-stator solidity
        stage.sigma_S = self.deswirl_solidity([self.Vel_Tri_Last_Stage['alpha1']], self.Vel_Tri_Last_Stage['alpha2'],
                                              self.solidityStator, self.params.get('D_eq_deswirl', 1.7),
                                              sigma_max=self.params.get('sigma_deswirl_max', 1.5))   # cap 2026-12-16o
        for prop in self.stages[-1].static_states.keys():
            stage.static_states[prop][0] = self.stages[-2].static_states[prop][2]
        
        h_out_guess = self.stages[-2].get_total_prop('H',3)
        pout_guess = self.stages[-2].get_total_prop('P',3)
        # sol = minimize(self.last_blade_row_system, x0=(h_out_guess,pout_guess), bounds=[(self.stages[-1].static_states['H'][1], h_out_guess), (self.stages[-1].static_states['P'][1], pout_guess)])         
        
        # Initial guess vector
        x0_disc = np.array([h_out_guess, pout_guess]) * 1e-5

        mixer = self.AndersonMixer(
            m=2,
            beta=0.5,
            damping=self.params.get('damping', 0.3),
            reg=1e-10
        )
        x_out, iters = self.solve_fixed_point(self.last_blade_row_system, x0_disc, mixer,
                                         max_iter=100)
        
        self.last_blade_row_system(x_out)
        stage.n_blade_S = round(stage.n_blade_S)   # 2026-12-16l: rounded after convergence
        
        # T17 (2026-12-16h): blade angles of the de-swirl stator from the last-stage triangle
        stage.xhi_S1 = self.Vel_Tri_Last_Stage['alpha1']
        self.compute_deviation_stator(stage)
        stage.xhi_S2 = self.Vel_Tri_Last_Stage['alpha2'] - stage.delta_S
        
        return
    
    def cost_estimation(self):
        
        if self.fluid == 'CO2' or self.fluid == 'CarbonDioxide' or self.fluid == 'R744':
            """
            SCO2 POWER CYCLE COMPONENT COST CORRELATIONS FROM DOE DATA
            SPANNING MULTIPLE SCALES AND APPLICATIONS (2019)
            
            Nathan T. Weiland,  Blake W. Lance, Sandeep R. Pidaparti
            
            Especially good for 10 - 750 
            Based on 2017 CEPCI (chemical plant cost index) for dollars
            """
            
            T_500 = 273.15+500
            
            if self.inputs['T0_su'] > T_500: # K  
                f = 1 + 1.106*1e-4*(self.inputs['T0_su'] - T_500)**2
            else:
                f = 1
        
            W_dot_MW = self.W_dot/1e6
            self.CAPEX['Turbine'] = 182600*W_dot_MW**0.5561 * f
        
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
    def design_system(self, x):
        """
        Design of the turbine for the particle x, with a work consistent with the imposed pressures
        (T48 option b, 2026-12-15).

        The pressures p0_su and p_ex are imposed. inputs['W_dot'] [W] is only the FIRST GUESS of the
        work: the work per unit mass Dh0 [J/kg] (which sets u and the stage work) is iterated until
        the computed outlet static pressure equals p_ex within the relative tolerance
        params['p_match_tol'] (default 1e-3, below p_rel_tol of the penalty).
        - pass 1: Dh0 = inputs['W_dot'] / mdot, number of stages from round(Dh0 / Dh0Stage);
        - pass 2: Dh0 + (p_out - p_ex) / rho_out (work of the missing expansion, v dp);
        - next passes: secant steps on p_out(Dh0).
        The number of stages of pass 1 is kept in the next passes (round() is not continuous).
        Returns the objective of the last pass (with its pressure penalty if not converged).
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
            p_out_old = self.stages[-1].get_static_prop('P', 2)

            # Pass 2: add the work of the missing expansion (v dp at the outlet)
            rho_out = self.stages[-1].get_static_prop('D', 2)
            self.Dh0_pass = Dh0_old + (p_out_old - p_ex)/rho_out
            converged = abs(p_out_old - p_ex)/p_ex < tol

            while not converged and self.n_Dh0_passes < max_passes:
                if self.Dh0_pass <= 0:
                    self.obj = 10000
                    obj = self.obj
                    break
                obj = self.design_system_one_pass(x)
                self.n_Dh0_passes += 1
                if obj >= 10000:
                    break
                p_out = self.stages[-1].get_static_prop('P', 2)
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
        if obj < 10000 and self.penalty < 1:
            # 2026-12-22: record[3:] = design vector x: x[4] as given (Omega if Omega_choices; was
            # r_m, taken as a speed by design_system(record[3:])), Re_min_R appended
            self.allowable_positions.append([self.obj, self.eta_is, self.W_dot, self.psi, self.phi,
                                             self.R, self.params['Re_min'], self.x4_record(),
                                             self.params['M_1_st'], self.params['Re_min_R']])

        return obj

    def design_system_one_pass(self, x):
        """One design pass with the work per unit mass self.Dh0_pass [J/kg] (set by design_system)."""
        self.penalty = -1

        self.reset()
        
        if "Omega_choices" in self.params:
            self.psi = x[0]
            self.phi = x[1]
            self.R = x[2]
            self.params['Re_min'] = x[3]
            self.params['Omega'] = self.params['Omega_choices'][np.abs(self.params['Omega_choices'] - x[4]).argmin()]
            self.params['M_1_st'] = x[5]
            
        else: # Iterate on r_m
            self.psi = x[0]
            self.phi = x[1]
            self.R = x[2]
            self.params['Re_min'] = x[3]
            self.r_m = x[4]
            self.params['M_1_st'] = x[5]
        # 2026-12-22 (Basile, option a): rotor chord Reynolds number = 7th design variable x[6];
        # a 6-entry vector keeps one Reynolds number for both rows (Re_min_R = Re_min)
        self.params['Re_min_R'] = x[6] if len(x) > 6 else x[3]

        self.r_tip = []
        self.r_hub = []
        self.r_hub_tip = []
        self.r_ratio2 = []
        
        # First Stator Instanciation
        self.stages.append(self.stage(self.fluid))
        self.stages[0].update_total_AS(CP.PT_INPUTS, self.inputs['p0_su'], self.inputs['T0_su'], 1)
        
        "------------- 1) Isentropic Expansion Calculation -----------------------------------------------" 
        s_in = self.stages[0].get_total_prop('S',1)
        self.AS.update(CP.PSmass_INPUTS, self.inputs['p_ex'], s_in)
        
        h_is_ex = self.AS.hmass()
        Dh0s = self.stages[0].get_total_prop('H',1) - h_is_ex

        # Work per unit mass of this pass, set by design_system (T48, 2026-12-15)
        Dh0 = self.Dh0_pass
        
        # self.eta_is = Dh0/Dh0s
        
        "------------- 2) Velocity Triangle Computation (+ Solodity) -------------------------------------" 
        self.computeVelTriangle()
        
        # 2026-12-17 t (Basile: "Gardons la formulation Zweifel, mais utilise sa definition de l'angle de calage"):
        # Zweifel's coefficient is defined on the AXIAL chord b (Pritchard, ASME 85-GT-219, program listing:
        # ZWEIFEL = 4 pi R / (CX NB) sin(b_in - b_out) cos(b_out) / cos(b_in), SOL = CHORD / PITCH): the expression
        # 2 cos^2 a2 |tan a2 - tan a1| / Zweifel is b / s, not c / s. It was used as c / s (pitch = chord / solidity,
        # chord = true chord of Re_min), i.e. a pitch too large by c / b. Now solidity = c / s = (b / s) / cos(stagger), with the stagger of a
        # circular-arc camber line, Salah 2023 eq. 3.36-3.37 (after Dixon & Hall 2010): zeta = (a1' + a2') / 2,
        # b = c cos(zeta); metal angles = flow angles (A builds its circular arc on the flow angles: no incidence or
        # deviation at the sizing stage). Compared with the optimum pitch-to-chord ratio of Aungier 2006 (Salah 2023
        # eq. 3.43-3.46): small differences on the 4 examples (Basile kept Zweifel + stagger).
        self.solidityStator, self.stagger_S, self.Zweifel_S = self.row_solidity(self.Vel_Tri['alpha1'], self.Vel_Tri['alpha2'])
        # first stator with its own inlet angle (params['alpha_in'], 2026-12-22)
        self.solidityStator1, self.stagger_S1, self.Zweifel_S1 = self.row_solidity(
            self.Vel_Tri['alpha1_first'], self.Vel_Tri['alpha2'])
        self.solidityRotor, self.stagger_R, self.Zweifel_R = self.row_solidity(self.Vel_Tri['beta2'], self.Vel_Tri['beta3'])
        
        "------------- 3) Guess u from vMax (subsonic flow)  ---------------------------------------------" 
        
        # 2026-12-16 (Basile: M_1st is imposed on the FIRST stage; T24 revisited): u such that the
        # largest blade-row exit Mach of the first stage max(v2/a2, w3/a3) = M_1st, speeds of sound
        # at the first stator / rotor outlets. Was: max(v2, w3) = M_1st * a(isentropic exhaust state),
        # i.e. ~ the Mach of the LAST stage (first stage 15 - 20 % lower).
        h01 = self.stages[0].get_total_prop('H',1)
        try:
            self.Vel_Tri['u'] = self.u_from_first_stage_Mach(self.params['M_1_st'], h01, s_in, Dh0s)
        except ValueError:
            # 2026-12-22: CoolProp state out of range at the upper bound of u (h01 - v2^2 / 2 too
            # low, e.g. sCO2 with phi 0.6): design rejected (was an uncaught error stopping the PSO)
            self.obj = 10000
            return self.obj
        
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
            self.stages.append(self.stage(self.fluid))
        
        # Recompute u based on the number of stages to satisfy the work. As r_m is constant, u is contant accross stages
        self.Dh0Stage = Dh0/self.nStages
        self.Vel_Tri['u'] = np.sqrt(self.Dh0Stage/self.psi)
        # first-stage Mach after the rounding of the number of stages (differs from M_1st) [-]
        self.M_1st_actual = self.first_stage_exit_Mach(self.Vel_Tri['u'], h01, s_in)

        if "Omega_choices" in self.params:
            self.omega_rads = self.params['Omega']*(2*np.pi)/60
            self.r_m = self.Vel_Tri['u']/(self.omega_rads)
        else:
            self.omega_rads = self.Vel_Tri['u']/(self.r_m)
            self.params['Omega'] = self.omega_rads*60/(2*np.pi)
        
        "------------- 5) Compute complete velocity triangles and exit losses ----------------------------" 

        # Compute velocity triangle with the value of u
        self.Vel_Tri['vm'] = self.Vel_Tri['vmOverU'] * self.Vel_Tri['u']
        self.Vel_Tri['vu2'] = self.Vel_Tri['vu2OverU'] * self.Vel_Tri['u']
        self.Vel_Tri['vu3'] = self.Vel_Tri['vu3OverU'] * self.Vel_Tri['u']
        self.Vel_Tri['wu2'] = self.Vel_Tri['wu2OverU'] * self.Vel_Tri['u']
        self.Vel_Tri['wu3'] = self.Vel_Tri['wu1'] = self.Vel_Tri['wu3OverU'] * self.Vel_Tri['u']
        self.Vel_Tri['vu1'] = self.Vel_Tri['vu3']
        # first stator inlet (params['alpha_in'], 2026-12-22): vu1 of the repeating stage by default
        if self.params.get('alpha_in', None) is None:
            self.Vel_Tri['vu1_first'] = self.Vel_Tri['vu1']
        else:
            self.Vel_Tri['vu1_first'] = self.Vel_Tri['vm']*np.tan(self.Vel_Tri['alpha1_first'])
        self.Vel_Tri['v1_first'] = np.sqrt(self.Vel_Tri['vu1_first']**2 + self.Vel_Tri['vm']**2)

        self.Vel_Tri['v1'] = np.sqrt(self.Vel_Tri['vu1']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['v2'] = np.sqrt(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['v3'] = np.sqrt(self.Vel_Tri['vu3']**2 + self.Vel_Tri['vm']**2)

        self.Vel_Tri['w1'] = np.sqrt(self.Vel_Tri['wu1']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['w2'] = np.sqrt(self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['w3'] = np.sqrt(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)

        self.exit_loss = (self.Vel_Tri['vm']**2+self.Vel_Tri['vu3']**2)/2
        self.exit_loss_W = self.exit_loss*self.inputs['mdot']

        "------------- 6) Compute repeating stages ------------------------" 

        # T11 (2026-12-15): the first stator receives the repeating-stage swirl vu1 = vu3, as
        # assumed by stator_blade_row_system (h0in = h_in + (vu1^2 + vm^2)/2): static inlet
        # h_in = h0 - v1^2/2 (was h0 - vm^2/2, which created vu1^2/2 of enthalpy)
        # 2026-12-22: swirl of the first stator inlet (params['alpha_in'], default vu1 = vu3)
        h_in = (self.stages[0].get_total_prop('H',1)
                - (self.Vel_Tri['vu1_first']**2 + self.Vel_Tri['vm']**2)/2)
        self.stages[0].update_static_AS(CP.HmassSmass_INPUTS, h_in, s_in, 1)
        
        try:
            self.computeRepeatingStages()        
        except Exception:   # T26 (2026-12-15): not a bare except
            # print("Error in stages")
            self.obj = 10000
            return self.obj
        
        "------------- 7) Compute number of blades per stage ---------------------------" 

        self.n_blade = []

        for stage in self.stages:
              stage.n_blade_S = round(2*np.pi*self.r_m/stage.pitch_S)
              self.n_blade.append(stage.n_blade_S)

              stage.n_blade_R = round(2*np.pi*self.r_m/stage.pitch_R)
              self.n_blade.append(stage.n_blade_R)

        "------------- 8) Add last redirecting stator stage -------------------------------------------------------------" 

        self.stages.append(self.stage(self.fluid))
        
        self.computeVelTriangleLastStage()
        
        try:
            self.computeLastStage()
        except Exception:   # T26 (2026-12-15): not a bare except
            # print("Error in last stage")
            self.obj = 10000
            return self.obj

        "------------- 9) Compute main outputs -------------------------------------------------------------" 
        
        hin = self.stages[0].get_total_prop('H',1)
        hout = self.stages[-1].get_static_prop('H',2)
        # 2026-12-16j: work and total-to-static efficiency with the TOTAL outlet enthalpy h02 = h2 + v2^2 / 2
        # (de-swirl stator outlet, v2 = vm): W = mdot (h01 - h02), eta_ts = (h01 - h02) / (h01 - h2s).
        # Was h2 static: the outlet kinetic energy was counted as work (as T3 for the radial turbines).
        hout_total = self.stages[-1].get_total_prop('H',2)
        
        self.AS.update(CP.PSmass_INPUTS, self.stages[-1].get_static_prop('P',2), self.stages[0].get_static_prop('S',1))

        hout_s = self.AS.hmass()
        
        self.W_dot = self.inputs['mdot']*(hin-hout_total)
                
        self.eta_is = (hin - hout_total)/(hin - hout_s)   # total-to-static
        # total-to-total (2026-12-22, Basile): isentropic state at the outlet TOTAL pressure p02
        # (de-swirl stator outlet): eta_tt = (h01 - h02) / (h01 - h02s), h02s = h(p02, s01)
        self.AS.update(CP.PSmass_INPUTS, self.stages[-1].get_total_prop('P',2),
                       self.stages[0].get_static_prop('S',1))
        self.eta_is_tt = (hin - hout_total)/(hin - self.AS.hmass())   # total-to-total

        self.penalty_1 = max(self.r_hub_tip[0] - self.params['r_hub_tip_max'],0)*100
        self.penalty_2 = max(self.params['r_hub_tip_min'] - self.r_hub_tip[-1],0)*100
        
        self.params['p_rel_tol'] = self.params.get('p_rel_tol', 0.01)
        
        if abs((self.inputs["p_ex"] - self.stages[-1].get_static_prop('P',2))/self.inputs["p_ex"]) >= self.params['p_rel_tol']:
            self.penalty_3 = abs((self.inputs["p_ex"] - self.stages[-1].get_static_prop('P',2))/self.inputs["p_ex"])*100
            self.Pressure_Deviation = self.inputs["p_ex"] - self.stages[-1].get_static_prop('P',2)
        else:
            self.penalty_3 = 0
            self.Pressure_Deviation = self.inputs["p_ex"] - self.stages[-1].get_static_prop('P',2)

        self.penalty = self.penalty_1 + self.penalty_2 + self.penalty_3 

        # 2026-12-16h: designs with a Mach number above params['M_max'] (default 0.9) are rejected
        self.M_max_design = self.max_Mach()
        if self.M_max_design > self.params.get('M_max', 0.9):
            self.obj = 10000
            return self.obj

        if self.eta_is > 0 and self.eta_is <= 1:
            self.obj = -self.eta_is + self.penalty
            # print(f"opt 'success' : {obj}")
        else:
            # print("Bad eta_is")
            self.obj = 10000

        # Allowable designs are recorded in design_system, after the last pass (T48, 2026-12-15)
        
        # print(f"obj : {self.obj}")
        return self.obj

#%%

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
        # 2026-12-17k (Basile: "Enleve aussi le texte qui est printe de l'iteration precedente"): one line,
        # overwritten at each iteration (was one printed line per iteration). design_parallel shows it in
        # the progress bar of the next iteration (pso_status_short) and prints the last one at the end.
        self.pso_status_text = (f"Iteration {self.pso_iteration:3d} | best objective {best_text} | "
                                f"best of this iteration {best_now:.5f} | valid designs {n_valid}/{len(costs)}")
        self.pso_status_short = {"best": f"{self.pso_best_obj:.5f}",
                                 "eta": "-" if self.pso_best_eta is None else f"{self.pso_best_eta:.4f}",
                                 "valid": f"{n_valid}/{len(costs)}"}
        if getattr(self, 'pso_bar_mode', False):
            return
        width = getattr(self, 'pso_status_len', 0)
        print("\r" + self.pso_status_text.ljust(width), end="", flush=True)
        self.pso_status_len = len(self.pso_status_text)

    @staticmethod
    def fix_equal_bounds(bounds):
        """
        2026-12-17j: a design variable can be imposed with lower = upper bound (e.g. M_1st_bounds =
        [0.3, 0.3], examples Cuerva and Zorlu, was M_1_st = 0.3). pyswarms cannot handle a zero range
        (the 'periodic' boundary handler divides by it: positions NaN). The upper bound of these
        dimensions is moved by 1e-9 (relative) for pyswarms, and the objective uses the imposed value.
        Returns (bounds for pyswarms, mask of the imposed dimensions, imposed values).
        """
        lb = np.asarray(bounds[0], dtype=float)
        ub = np.array(bounds[1], dtype=float)
        fixed = ub <= lb
        x_fixed = lb[fixed]
        ub[fixed] = lb[fixed] + 1e-9*np.maximum(np.abs(lb[fixed]), 1.0)
        return (lb, ub), fixed, x_fixed

    def design(self, verbose=True):
        bounds = (np.array([
            self.params['psi_bounds'][0],
            self.params['phi_bounds'][0],
            self.params['R_bounds'][0],
            self.params['Re_bounds'][0],
            self.params['r_m_bounds'][0],
            self.params['M_1st_bounds'][0],
            self.Re_R_bounds()[0],
        ]),
        np.array([
            self.params['psi_bounds'][1],
            self.params['phi_bounds'][1],
            self.params['R_bounds'][1],
            self.params['Re_bounds'][1],
            self.params['r_m_bounds'][1],
            self.params['M_1st_bounds'][1],
            self.Re_R_bounds()[1],
        ]))
    
        # T21 (2026-12-15): in the 'Omega_choices' mode x[4] is the rotation speed [RPM], not r_m:
        # its bounds are the smallest and largest speed choices (were the r_m bounds [m])
        if "Omega_choices" in self.params:
            bounds[0][4] = min(self.params['Omega_choices'])
            bounds[1][4] = max(self.params['Omega_choices'])
        bounds, fixed, x_fixed = self.fix_equal_bounds(bounds)   # 2026-12-17j

        def objective_wrapper(x):
            rounded_x = np.copy(x)
            rounded_x[:, fixed] = x_fixed   # 2026-12-17j: dimensions with lower = upper bound
            costs, wdots = [], []
            etas, penalties = [], []
            for xi in rounded_x:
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
    
        optimizer = ps.single.GlobalBestPSO(
            n_particles=40,
            dimensions=7,   # 2026-12-22: + Re_min_R
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=bounds,
            ftol=1e-3,
            ftol_iter=10,
        )

        # One optimize() call (T48 / T49, 2026-12-15). The work Dh0 is converged per particle in
        # design_system, so the objective no longer changes between iterations (no W_dot raise), and
        # repeated optimize(iters=1) calls reset the personal bests. Stop: the best cost changes by
        # less than ftol (relative) during ftol_iter = 5 iterations (former patience), or 40 iterations.
        # Display of the objective at each iteration (report_pso_iteration)
        self.pso_verbose = verbose
        self.pso_iteration = 0
        self.pso_best_obj = np.inf
        self.pso_best_eta = None
        self.pso_best_penalty = None
        self.pso_bar_mode = False          # 2026-12-17k: status line overwritten in place
        self.pso_status_len = 0

        optimizer.optimize(objective_wrapper, iters=40, verbose=False)
        if verbose and self.pso_status_len:
            print()                        # 2026-12-17k: end the status line

        best_pos = np.copy(optimizer.swarm.best_pos)
        best_pos[fixed] = x_fixed   # 2026-12-17j
        self.design_system(best_pos)
        self.cost_estimation()
        
        self.allowable_positions.sort(key=lambda x: x[0])
        
        if __name__ == "__main__":
            print(f"Parameters : {self.psi, self.phi, self.R, self.params['Re_min'], self.r_m}")
            print(f"Rotor Re : {self.params['Re_min_R']} [-]")
            print(f"Turbine mean radius: {self.r_m} [m]")
            print(f"Turbine rotation speed: {self.params['Omega']} [RPM]")
            print(f"Turbine number of stage : {self.nStages} [-]")
            print(f"Turbine total-to-static efficiency : {self.eta_is} [-]")
            print(f"Turbine Generation : {self.W_dot} [W]")
            self.choking_margin()   # 2026-12-23
            
        return best_pos

#%% 

    def design_parallel(self, n_jobs=-1, n_particles = 50, max_iter=50, backend="loky", chunksize="auto",
                        verbose=True):
        import numpy as np
        import pyswarms as ps
    
        # --- always 7D swarm (psi, phi, R, Re_min, r_m, M_1_st, Re_min_R) (2026-12-22: + Re_R) ---
        bounds = (np.array([
            self.params['psi_bounds'][0],
            self.params['phi_bounds'][0],
            self.params['R_bounds'][0],
            self.params['Re_bounds'][0],
            self.params['r_m_bounds'][0],
            self.params['M_1st_bounds'][0],
            self.Re_R_bounds()[0],
        ]), np.array([
            self.params['psi_bounds'][1],
            self.params['phi_bounds'][1],
            self.params['R_bounds'][1],
            self.params['Re_bounds'][1],
            self.params['r_m_bounds'][1],
            self.params['M_1st_bounds'][1],
            self.Re_R_bounds()[1],
        ]))
        dimensions = 7

        # T21 (2026-12-15): in the 'Omega_choices' mode x[4] is the rotation speed [RPM], not r_m:
        # its bounds are the smallest and largest speed choices (were the r_m bounds [m])
        if "Omega_choices" in self.params:
            bounds[0][4] = min(self.params['Omega_choices'])
            bounds[1][4] = max(self.params['Omega_choices'])
        bounds, fixed, x_fixed = self.fix_equal_bounds(bounds)   # 2026-12-17j

    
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
            "stage_params": getattr(self, "stage_params", None),
            "inputs": inputs_snapshot,
        }
    
        def objective_wrapper(X):
            X = np.array(X, dtype=float)
            X[:, fixed] = x_fixed   # 2026-12-17j: dimensions with lower = upper bound
            # 2026-12-17j (Basile): one bar per iteration, removed when the iteration is done (was one
            # bar for the whole run, printed again under each iteration line)
            pbar = tqdm(total=len(X), desc=f"Turbine iteration {self.pso_iteration + 1}", unit="pt",
                        leave=False, ncols=120, dynamic_ncols=False,
                        postfix=getattr(self, 'pso_status_short', None))   # 2026-12-17k: last iteration
            with tqdm_joblib(pbar):
                results = Parallel(n_jobs=n_jobs, backend=backend, batch_size=chunksize)(
                    delayed(_eval_particle)(
                        xi, snapshot["cls"], snapshot["fluid"],
                        snapshot["params"], snapshot["stage_params"],
                        snapshot["inputs"]
                    ) for xi in X
                )
            pbar.close()
            costs, etas, penalties = [], [], []
            for c, w, rec in results:
                costs.append(c)
                if rec is not None:
                    self.allowable_positions.append(rec)
                    # rec = (obj, eta_is, ...) and obj = -eta_is + penalty
                    etas.append(rec[1])
                    penalties.append(rec[0] + rec[1])
                else:
                    etas.append(None)
                    penalties.append(None)
            self.report_pso_iteration(costs, etas, penalties)
            return np.asarray(costs, dtype=float)
    
        optimizer = ps.single.GlobalBestPSO(
            n_particles=n_particles, dimensions=dimensions,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=bounds,
            ftol=1e-3, ftol_iter=5,
        )

        # One optimize() call (T48 / T49, 2026-12-15). The work Dh0 is converged per particle in
        # design_system, so the objective no longer changes between iterations (no W_dot raise), and
        # repeated optimize(iters=1) calls reset the personal bests. Stop: the best cost changes by
        # less than ftol (relative) during ftol_iter = 5 iterations (former patience), or max_iter.
        # Display of the objective at each iteration (report_pso_iteration)
        self.pso_verbose = verbose
        self.pso_iteration = 0
        self.pso_best_obj = np.inf
        self.pso_best_eta = None
        self.pso_best_penalty = None
        self.pso_bar_mode = True           # 2026-12-17k: status in the bar, last one printed at the end
        self.pso_status_short = None

        optimizer.optimize(objective_wrapper, iters=max_iter, verbose=False)
        if verbose and getattr(self, 'pso_status_text', None):
            print(self.pso_status_text)

        best_pos = np.copy(optimizer.swarm.best_pos)
        best_pos[fixed] = x_fixed   # 2026-12-17j
        
        self.allowable_positions.sort(key=lambda x: x[0])

        # T22 (2026-12-15): final design = the first allowable design (sorted by objective) with
        # eta_is < 1 AND penalty 0 (the former loop stopped when ONE condition was met, and raised an
        # IndexError when the list ended). If there is none: the swarm best position, with a warning.
        found = False
        # 2026-12-22: loop on a copy: design_system appends each replayed design to
        # allowable_positions -> endless loop when no record has eta_is < 1 and penalty 0
        for record in list(self.allowable_positions):
            self.design_system(np.asarray(record[3:], dtype=float))
            if self.eta_is < 1 and self.penalty == 0:
                found = True
                break
        if not found:
            warnings.warn("design_parallel: no allowable design with eta_is < 1 and penalty 0; "
                          "the swarm best position is used")
            self.design_system(best_pos)

        self.cost_estimation()

        if __name__ == "__main__":
            print("\n")
            print(f"Best Position")
            print(f"-------------")
            print(f"Work Coef : {round(self.psi,3)} [-]")
            print(f"Flow Coef : {round(self.phi,3)} [-]")
            print(f"Reaction : {round(self.R,3)} [-]")
            print(f"Re : {round(self.params['Re_min'])} [-]")
            print(f"Re rotor : {round(self.params['Re_min_R'])} [-]")
            print(f"r_m  : {round(self.r_m,3)} [m]")
            print(f"M_1st  : {round(self.params['M_1_st'],3)} [-]")
        
            print("\n")
            print(f"Results")
            print(f"-------------")
            print(f"P_in : {round(self.stages[0].get_static_prop('P',1),2)} [Pa]")
            print(f"P_out: {round(self.stages[-1].get_static_prop('P',2),2)} [Pa]")
            print(f"Omega: {round(self.params['Omega'])} [RPM]")
            print(f"eta_is: {round(self.eta_is,3)} [-]")
            print(f"W_dot : {round(self.W_dot,2)} [W]")
            self.choking_margin()   # 2026-12-23
        return best_pos

#%%

if __name__ == "__main__":

    case_study = "Salah_Case"
    
    Turb = AxialTurbineMeanLineDesign('Cyclopentane')
    
    if case_study == 'TCO2_ORC':
    
        Turb = AxialTurbineMeanLineDesign('CO2')

        Turb.set_inputs(
            mdot = 318.437021666738, # kg/s
            W_dot = 15*1e6, # W : 
            p0_su = 15309670.5, # Pa 
            T0_su = 406.4, # K
            p_ex = 5220928, # 5742510, # Pa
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
            # Omega_choices = [500,750,1000,1500,3000], # [RPM] : [500,750,1000,1500,3000]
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
    
        Turb = AxialTurbineMeanLineDesign('CO2')
    
        Turb.set_inputs(
            mdot = 655.18, # kg/s
            W_dot = 100*1e6, # W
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
            M_1st_bounds = [0.4,0.7], #0.3, # [-]
            damping = 0.2, # [-]
            delta_tip = 0.4*1e-3, # [m] : tip clearance
            N_lw = 0, # [-] : Number of lashing wires
            D_lw = 0, # [m] : Diameter of lashing wires
            e_blade = 0.002*1e-3, # [m] : blade roughness
            t_TE_o = 0.05, # [-] : trailing edge to throat opening ratio
            t_TE_min = 5*1e-4, # [m]
            )

    # profiling mode switch
    PROFILE = True  # set False for normal runs
    
    if PROFILE:
        os.environ["OMP_NUM_THREADS"] = "1"
        os.environ["MKL_NUM_THREADS"] = "1"
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        os.environ["NUMEXPR_MAX_THREADS"] = "1"
    
    import time
    time_1 = []
    
    # for i in range(10):
    t0 = time.perf_counter()
    
    # best_pos = Turb.design()
    best_pos = Turb.design_parallel(n_jobs=-1)
    
    elapsed = time.perf_counter() - t0
    print(f"Optimization completed in {elapsed:.2f} s")
    time_1.append(elapsed)
    
    
    Turb.plot_geometry()
    Turb.plot_n_blade()
    Turb.plot_radius_verif()
    Turb.plot_Mollier()
    
    # (1.4528688807250987, 0.4939933148314975, 0.42406128096733176, 6364578.748939947, 0.4557043394023795)
