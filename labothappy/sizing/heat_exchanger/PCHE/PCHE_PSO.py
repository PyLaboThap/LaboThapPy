"""
Author : Basile Chaudoir
"""

import os
# os.environ.setdefault("OMP_NUM_THREADS", "1")
# os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
# os.environ.setdefault("MKL_NUM_THREADS", "1")
# os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
# os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

from labothappy.component.base_component import BaseComponent
from labothappy.component.heat_exchanger.hex_MB import HexMB

from labothappy.toolbox.heat_exchangers.PCHE.thicknesses import PCHE_thicknesses
from labothappy.toolbox.economics.cpi_data import actualize_price

import pyswarms as ps
import numpy as np
import warnings

#%%

# ---- joblib worker (process-based) ----
import os, numpy as np
from joblib import Parallel, delayed

from contextlib import contextmanager
from tqdm import tqdm
import joblib
from joblib.parallel import BatchCompletionCallBack

warnings.filterwarnings('ignore')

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

#%%

class PCHESizingOpt(BaseComponent):
    
    def __init__(self):
        super().__init__()
        
        self.HX = HexMB('PCHE')
        self.bounds = {}
        
        return

    #%%

    def set_corr(self, H_Corr=None, C_Corr=None, H_DP=None, C_DP=None, htc_type="Correlation", DP_type="Correlation", UD_H_HTC=None, UD_C_HTC=None, UD_H_DP=None, UD_C_DP=None):
    
        # Sauvegarder pour réutilisation dans simulate_HX
        self.corr_params = {
            'H_Corr': H_Corr, 'C_Corr': C_Corr,
            'H_DP': H_DP, 'C_DP': C_DP,
            'htc_type': htc_type, 'DP_type': DP_type,
            'UD_H_HTC': UD_H_HTC, 'UD_C_HTC': UD_C_HTC,
            'UD_H_DP': UD_H_DP, 'UD_C_DP': UD_C_DP,
        }
    
        self._apply_corr(self.HX)
    
    def _apply_corr(self, HX):
        """Applique les corrélations sauvegardées sur n'importe quel objet HX."""
        c = self.corr_params
    
        if c['htc_type'] == "Correlation":
            HX.set_htc(Corr_H=c['H_Corr'], Corr_C=c['C_Corr'])
        else:
            HX.set_htc(htc_type='User-Defined', UD_H_HTC=c['UD_H_HTC'], UD_C_HTC=c['UD_C_HTC'])
    
        HX.params['H_DP_ON'] = self.params['H_DP_ON']
        HX.params['C_DP_ON'] = self.params['C_DP_ON']
    
        if c['DP_type'] == "Correlation":
            HX.set_DP(DP_type='Correlation_Disc', Corr_H=c['H_DP'], Corr_C=c['C_DP'])
        else:
            HX.set_DP(DP_type='User-Defined', UD_H_DP=c['UD_H_DP'], UD_C_DP=c['UD_C_DP'])


    def set_bounds(self, **bounds):
        for key, value in bounds.items():
            self.bounds[key] = value

    def set_constraints(self, Q_dot = None, DP_h = None, DP_c = None):
        
        self.Q_dot_constr = Q_dot 
        self.DP_h_constr = DP_h
        self.DP_c_constr = DP_c
        
        return

    #%%
    def export_params_dict(self):
        
        return {
            "type": "PCHE",
            "type_channel": "Zigzag",
            "Flow_Type": self.params["Flow_Type"],
            
            "Q_dot": self.HX.Q.Q_dot,
            "DP_h": self.HX.DP_h,
            "DP_c": self.HX.DP_c,
            
            "fluid_H": self.inputs['fluid_H'],            
            "m_dot_H": self.inputs['m_dot_H'],
            "T_su_H": self.inputs['T_su_H'],
            "P_su_H": self.inputs['P_su_H'],
            
            "fluid_C": self.inputs['fluid_C'],            
            "m_dot_C": self.inputs['m_dot_C'],
            "T_su_C": self.inputs['T_su_C'],
            "P_su_C": self.inputs['P_su_C'],

            "alpha": self.params["alpha"],
            "D_ch": self.params["D_ch"],
            "k_wall": self.params["k_wall"],
            "L_ch": self.params["L_ch"],            
            "n_ch_p": self.params["n_ch_p"],
            "n_p": self.params["n_p"],
            "R_p": self.params["R_p"],
            "t_2": self.params["t_2"],
            "t_3": self.params["t_3"],
            "L_x": self.params["L_x"],
            "L_y": self.params["L_y"],
            "L_z": self.params["L_z"],
            
            "CAPEX": self.CAPEX,
        } 

    #%%

    def compute_geom(self):
        
        P_max = max(self.inputs['P_su_H'], self.inputs['P_su_C'])*1.5
        T_max = max(self.inputs['T_su_H'], self.inputs['T_su_C'])*1.2
        
        # Wang et al. (2022): t1 = wall above / below a channel, t2 = ridge between channels.
        # LaboThapPy: t_2 = ridge (channel pitch D_ch + t_2), t_3 = solid between two stacked layers = 2 t1
        # (plate thickness D_ch/2 + t_3)
        t1, t2 = PCHE_thicknesses(self.params['D_ch'], P_max, T_max)
        self.params['t_2'], self.params['t_3'] = t_2, t_3 = t2, 2 * t1
        self.params['L_ch'] = L_ch = self.params['L_x']/np.cos(np.pi*self.params['alpha']/180)
        
        self.params['n_p'] = n_p = np.floor((self.params['L_y']-t_3)/(self.params['D_ch']/2 + t_3))
        self.params['n_ch_p'] = n_ch_p = np.floor((self.params['L_z']-t_2)/(self.params['D_ch'] + t_2))
        
        V_channel = np.pi*self.params['D_ch']**2 / 8 * L_ch
        
        self.params['C_V_tot'] = 1/(1+self.params['R_p']) * n_p * n_ch_p * V_channel
        self.params['H_V_tot'] = self.params['R_p']/(1+self.params['R_p']) * n_p * n_ch_p * V_channel
        
        return

    #%%
    
    def compute_score(self):
        
        PF = 10
        
        # Objective Function : HX Mass
        rho_mat = 7850 # kg/m^3
        self.m_HX = self.params['n_parallel']*rho_mat*(self.params['L_x'] * self.params['L_y'] * self.params['L_z'] - (self.params['C_V_tot'] + self.params['H_V_tot']))
        
        # Penalties 
        if self.Q_dot_constr:
            self.pen_Q = pen_Q = max(self.Q_dot_constr - self.HX.Q.Q_dot,0)
        else:
            pen_Q = 0
        
        if self.DP_h_constr:
            self.pen_DP_h = pen_DP_h = max(self.HX.DP_h - self.DP_h_constr,0)
        else:
            pen_DP_h = 0
            
        if self.DP_c_constr:
            self.pen_DP_c = pen_DP_c = max(self.HX.DP_c - self.DP_c_constr,0)
        else:
            pen_DP_c = 0
        
        self.penalty = PF*(abs(pen_DP_c) + abs(pen_DP_h) + abs(pen_Q))
        
        self.score = self.m_HX + self.penalty
        
        return self.score
    
    def cost_estimation(self):
        """
        Analysis of Supercritical CO2 Brayton Cycle Recuperative Heat Exchanger Size and Capital Cost
        with Variation of Layout Design (2018)
        
        Kyle R. Zada, Ryan Kim, Aaron Wildberger, Carl P. Schalansky
        """
        
        C_m = 40 # €/kg : Cost per kg 
        # Value from Evaluation of thermal-hydraulic performance and economics of
        # Printed Circuit Heat Exchanger (PCHE) for recuperators of Sodiumcooled Fast Reactors 
        # (SFRs) using CO2 and N2 as working fluids (2022)
        # Su Won Lee, Seong Min Shin, SungKun Chung, HangJin Jo
        
        C_UA = 1.77 # $/UA : 
        
        self.U = sum((self.HX.Qvec_h/self.HX.LMTD)*self.HX.w)
        self.UA = self.U*(1/(1/self.HX.A_h + 1/self.HX.A_c))
        
        self.CAPEX_alt = 49.45*self.UA**0.7544
        
        self.CAPEX = {"HX" : actualize_price(C_m*self.m_HX, 2022, "USD"),
                      "Currency" : "USD"}
        
        self.CAPEX["Install"] = self.CAPEX["HX"]*0.35
        self.CAPEX["Total"] = self.CAPEX["HX"] + self.CAPEX["Install"]
        
        return
    
    #%%
    
    def simulate_HX(self, x):
        warnings.filterwarnings('ignore')
    
        alpha      = x[0]
        D_ch        = x[1]
        L_x        = x[2]
        L_y        = x[3]
        L_z        = x[4]
        n_parallel = np.round(x[5])
    
        # ---- local geometry ----
        P_max = max(self.inputs['P_su_H'], self.inputs['P_su_C']) * 1.5
        T_max = max(self.inputs['T_su_H'], self.inputs['T_su_C']) * 1.2
    
        t1, t2 = PCHE_thicknesses(D_ch, P_max, T_max)
        t_2, t_3 = t2, 2 * t1          # ridge; solid between two stacked layers (Wang et al. 2022, Fig. 3)
        L_ch = L_x / np.cos(np.pi * alpha / 180)
        n_p = int(np.floor((L_y - t_3) / (D_ch / 2 + t_3)))
        n_ch_p = int(np.floor((L_z - t_2) / (D_ch + t_2)))
    
        V_channel = np.pi * D_ch**2 / 8 * L_ch
        R_p = self.params['R_p']
        C_V_tot = 1 / (1 + R_p) * n_p * n_ch_p * V_channel
        H_V_tot = R_p / (1 + R_p) * n_p * n_ch_p * V_channel
    
        # ---- feasibility ----
        V_block = L_x * L_y * L_z
        if (C_V_tot + H_V_tot) >= V_block:
            return 1e6
    
        # ---- build local param dict ----
        local_params = {
            **self.params,
            'alpha': alpha, 'D_ch': D_ch, 'L_x': L_x, 'L_y': L_y, 'L_z': L_z,
            'n_parallel': n_parallel,
            't_2': t_2, 't_3': t_3, 'L_ch': L_ch,
            'n_p': n_p, 'n_ch_p': n_ch_p,
            'C_V_tot': C_V_tot, 'H_V_tot': H_V_tot,
        }
    
        # ---- simulate ----
        HX = HexMB('PCHE')
        HX.set_inputs(**self.inputs)
        self._apply_corr(HX)
        HX.set_parameters(**local_params)
    
        try:
            HX.solve()
        except Exception:
            return 1e6
    
        # ---- score (fully local, no self writes) ----
        rho_mat = 7850
        m_HX = n_parallel * rho_mat * (V_block - C_V_tot - H_V_tot)
    
        PF = 10
        pen_Q    = max(self.Q_dot_constr - HX.Q.Q_dot, 0) if self.Q_dot_constr else 0
        pen_DP_h = max(HX.DP_h - self.DP_h_constr,    0) if self.DP_h_constr  else 0
        pen_DP_c = max(HX.DP_c - self.DP_c_constr,    0) if self.DP_c_constr  else 0
    
        score = m_HX + PF * (pen_Q + pen_DP_h + pen_DP_c)
    
        return score
    
    #%%
    
    def design(self):
        
        # Choose a fixed order for variables
        ORDER = ['alpha', 'D_ch', 'L_x', 'L_y', 'L_z']
        
        def bounds_dict_to_arrays(bounds_dict, order=ORDER):
            lb = np.array([bounds_dict[k][0] for k in order], dtype=float)
            ub = np.array([bounds_dict[k][1] for k in order], dtype=float)
            if np.any(lb > ub):
                raise ValueError("Lower bound > upper bound for at least one variable.")
            return lb, ub
        
        lb, ub = bounds_dict_to_arrays(self.bounds, ORDER)
        D = lb.size
                
        def objective_wrapper(X):
        # X shape: (n_particles, D)
            costs = np.empty(X.shape[0], dtype=float)
            for i, xi in enumerate(X):
                # clip to bounds (safety), then snap alpha to discrete set
                xi = np.clip(xi, lb, ub)
                # if your simulateHX expects a dict, convert here:
                # params = vector_to_params(xi, ORDER)
                # c = self.simulateHX(params)
                c = self.simulate_HX(xi)  # if your simulateHX already accepts vector
                costs[i] = float(c)
            return costs

        optimizer = ps.single.GlobalBestPSO(
            n_particles=40,
            dimensions=D,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=(lb, ub)
        )
    
        patience, tol, max_iter = 5, 1e-3, 40
        no_improve, best_cost = 0, np.inf
    
        for _ in range(max_iter):
            optimizer.optimize(objective_wrapper, iters=1, verbose=False)
            current_best = optimizer.swarm.best_cost
            if current_best < best_cost - tol:
                best_cost = current_best
                no_improve = 0
            else:
                no_improve += 1
            if no_improve >= patience:
                print("Stopping early due to stagnation.")
                break
    
        self.best_pos = best_pos = optimizer.swarm.best_pos
    
        # Final evaluation
        self.simulate_HX(best_pos)  # or best_params if simulateHX expects dict
    
        self.cost_estimation()
    
        return best_pos  # or return best_params
    
    #%%
    
    def design_parallel(self, n_jobs=-1, backend="threading", chunksize="auto", n_particles = 30, max_iter = None, patience = 10):
        # ---- fixed order + bounds ----
        ORDER = ['alpha', 'D_ch', 'L_x', 'L_y', 'L_z', 'n_parallel']
        def bounds_dict_to_arrays(bounds_dict, order=ORDER):
            lb = np.array([bounds_dict[k][0] for k in order], dtype=float)
            ub = np.array([bounds_dict[k][1] for k in order], dtype=float)
            if np.any(lb > ub):
                raise ValueError("Lower bound > upper bound for at least one variable.")
            return lb, ub
    
        lb, ub = bounds_dict_to_arrays(self.bounds, ORDER)   # <-- pass ORDER
        D = lb.size
    
        optimizer = ps.single.GlobalBestPSO(
            n_particles=n_particles, dimensions=D,
            options={'c1': 1.5, 'c2': 2.0, 'w': 0.7},
            bounds=(lb, ub)
        )
    
        tol = 1e-3
        
        if max_iter is None:
            max_iter = patience * 10

        # after creating `optimizer`
        try:
            n_particles = int(optimizer.swarm.n_particles)
        except AttributeError:
            # fallback if API differs
            n_particles = int(getattr(optimizer, "n_particles", len(optimizer.swarm.position)))
        
        total_evals = n_particles * int(max_iter)
        # pbar = tqdm(total=total_evals, desc="Function evaluations", unit="eval")
    
        def objective_wrapper(X):
            Xp = [np.clip(xi, lb, ub) for xi in np.asarray(X)]
            costs = Parallel(n_jobs=n_jobs, backend=backend, batch_size=chunksize)(
                delayed(self.simulate_HX)(xi) for xi in Xp
            )
            # one update per PSO iteration
            pbar.update(len(Xp))
            return np.asarray(costs, dtype=float)
    
        no_improve, best_cost = 0, np.inf
    
        pbar = tqdm(total=total_evals, unit="eval", dynamic_ncols=True, desc='PCHE')

        for i in range(max_iter):
            optimizer.optimize(objective_wrapper, iters=1, verbose=False)
            curr = optimizer.swarm.best_cost
        
            pbar.clear()   # remove previous bar
            pbar.set_description(f"Iter {i+1} | Best: {curr:.3f}")
            pbar.refresh()
        
            if curr < best_cost - tol:
                best_cost = curr
                no_improve = 0
            else:
                no_improve += 1
        
            if no_improve >= patience:
                break
        
        best_pos = optimizer.swarm.best_pos
        self.score = optimizer.swarm.best_cost
        
        # Safe single-threaded final eval — write results to self
        self.params.update({
            'alpha': best_pos[0], 'D_ch': best_pos[1],
            'L_x': best_pos[2],   'L_y': best_pos[3], 'L_z': best_pos[4],
            'n_parallel': np.round(best_pos[5]),
        })
        self.compute_geom()
        
        self.HX = HexMB('PCHE')
        self.HX.set_inputs(**self.inputs)
        self._apply_corr(self.HX)
        self.HX.set_parameters(**self.params)
        self.HX.solve()
        
        self.m_HX = np.round(best_pos[5]) * 7850 * (
            self.params['L_x'] * self.params['L_y'] * self.params['L_z']
            - self.params['C_V_tot'] - self.params['H_V_tot']
        )
        
        self.cost_estimation()
    
        pbar.close()
    
        # self.HX.plot_cells()
        
        if __name__ == "__main__":
            print("\nBest Position")
            print("-------------")
            print(f"alpha : {round(self.params['alpha'],2)} [°]")
            print(f"D_ch : {round(self.params['D_ch']*1e3,2)} [mm]")
            print(f"L_x : {round(self.params['L_x'],3)} [m]")
            print(f"L_y : {round(self.params['L_y'],3)} [m]")
            print(f"L_z : {round(self.params['L_z'],3)} [m]")
            print(f"n_parallel : {self.params['n_parallel']} [-]")
        
            print("\nResults")
            print("-------------")
            print(f"A_h : {round(self.HX.A_h,2)} [m^2]")
            print(f"A_c : {round(self.HX.A_c,2)} [m^2]")
            print(f"Q_dot : {round(self.HX.Q.Q_dot,1)} [W]")
            print(f"DP_c : {round(self.HX.DP_c,1)} [Pa]")
            print(f"DP_h : {round(self.HX.DP_h,1)} [Pa]")
            print(f"m_HX : {round(self.m_HX,1)} [kg]")
            print(f"CAPEX est. : {round(self.CAPEX['Total'],1)} [$ (2025)]")
    
        return best_pos

#%%

if __name__ == "__main__":
    HX_opt = PCHESizingOpt()

    case_study = 'REC'

    if case_study == "Reference": 
        HX_opt.set_inputs(
            # First fluid
            fluid_H = 'CO2',
            T_su_H = 249 + 273.15, # K
            P_su_H = 96.4*1e5, # Pa
            m_dot_H = 5.35, # kg/s
    
            # Second fluid
            fluid_C = 'CO2',
            T_su_C = 52.77 + 273.15, # K
            P_su_C = 165.4*1e5, # Pa
            m_dot_C = 5.35, # kg/s  # Make sure to include fluid information
         )
        
    elif case_study == "REC":
        HX_opt.set_inputs(
            # First fluid
            fluid_H = 'CO2',
            T_su_H = 298.26, # K
            P_su_H = 4292504, # Pa
            m_dot_H = 298.27, # kg/s
    
            # Second fluid
            fluid_C = 'CO2',
            T_su_C = 286.1, # K
            P_su_C = 15561277, # Pa
            m_dot_C = 298.27, # kg/s  # Make sure to include fluid information
         )
        
    HX_opt.set_parameters(
        k_wall = 60, # plate conductivity
        R_p = 1, # n_hot_channel_row / n_cold_channel_row
        
        n_disc = 50,
        
        Flow_Type = 'CounterFlow', 
        H_DP_ON = True, 
        C_DP_ON = True,
        
        # AS_Type = "HEOS"
        )

    H_Corr = {"1P" : "Gnielinski", "SC" : "Gnielinski"}
    C_Corr = {"1P" : "Gnielinski", "SC" : "Gnielinski"}
    
    H_DP = {"1P" : "Petukhov", "SC" : "Petukhov"}
    C_DP = {"1P" : "Petukhov", "SC" : "Petukhov"}
    
    HX_opt.set_corr(H_Corr, C_Corr, H_DP, C_DP)
    
    # Source for bounds
    # Design and Dynamic Modeling of Printed Circuit Heat Exchangers for Supercritical Carbon Dioxide Brayton Power Cycles
    # Yuan Jiang, Eric Liese, Stephen E. Zitney, Debangsu Bhattacharyya
    
    HX_opt.set_bounds(
        alpha = [10,40], # [°]
        D_ch = [1*1e-3, 3*1e-3], # [m]
        L_x = [0.2, 1.5], # [m] : 0.6 limit fixed by Heatric (PCHE manufacturer) : Fluid direction
        L_y = [0.3, 2.3], # [m] : 2.3 limit for shipping requirements : Vertical direction
        L_z = [0.2, 0.6], # [m] : 1.5 limit fixed by Heatric (PCHE manufacturer) : Width
        n_parallel = [8,10]
        )
    
    Q_dot_cstr = 3*1e6
    DP_c_cstr = 2*1e5
    DP_h_cstr = 4*1e5
    
    HX_opt.set_constraints(Q_dot = Q_dot_cstr, DP_h = DP_h_cstr, DP_c = DP_c_cstr)

    best_pos = HX_opt.design_parallel()
    
    