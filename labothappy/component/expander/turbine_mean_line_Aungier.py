from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.work_connector import WorkConnector

from labothappy.correlations.turbomachinery.loss_models.aungier_axial_turbine import aungier_loss_model
from labothappy.correlations.turbomachinery.loss_models.cascade_off_design import off_design_profile_loss
from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector
from labothappy.toolbox.turbomachinery.mean_line_axial_turbine_mapping import map_plot, map_plot_clean, plot_power_eta_vs_mdot, filter_sparse_by_proximity

from CoolProp.CoolProp import PropsSI
from scipy.optimize import brentq, fsolve, minimize, minimize_scalar, differential_evolution
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator, RBFInterpolator, PchipInterpolator
from scipy.spatial import Delaunay
import pyswarms as ps

import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pickle
import warnings

warnings.filterwarnings("ignore")


class MapInterpolationError(RuntimeError):
    """Raised when map-based interpolation cannot produce a valid result."""


class TurbineChokedError(RuntimeError):
    """
    A blade row cannot pass the mass flow (2026-12-23). Attributes: stage (1, 2, ...), row ('S' / 'R'),
    m_dot_max [kg/s] (largest flow of this row for its inlet state), M_crit [-], where ('exit' / 'throat'),
    cause: 'sonic' (choking) or 'two-phase' (the outlet reaches the two-phase region, not covered by the model: the row
    could pass more).
    """

    def __init__(self, stage, row, m_dot, limit):
        self.stage, self.row, self.m_dot = stage, row, m_dot
        self.m_dot_max, self.M_crit, self.where = limit['m_dot'], limit['M'], limit['where']
        self.cause = limit.get('cause', 'sonic')
        what = "choked" if self.cause == 'sonic' else "at the two-phase limit of the model"
        super().__init__(f"{'stator' if row == 'S' else 'rotor'} of stage {stage} {what} at {m_dot:.2f} kg/s: it passes at most "
                         f"{100*self.m_dot_max/m_dot:.1f} % of it for its inlet state (M = {self.M_crit:.2f}, "
                         f"{self.where}). Largest flow of the turbine: max_mass_flow()")


class TwoPhaseOutletError(ValueError):
    """Outlet of a row in the two-phase region, no speed of sound (2026-12-23)."""


class LastStatorError(RuntimeError):
    """No solution for the last (de-swirl) stator (2026-12-23). Attribute: D_eq (Lieblein)."""

    def __init__(self, D_eq, error):
        self.D_eq = D_eq
        super().__init__(f"last stator: no solution, D_eq = {D_eq:.2f} (Lieblein: stall above about 2) "
                         f"[{type(error).__name__}: {error}]")


class InletStateMap:
    """
    Turbine map at several inlet states (2026-12-23): one 2D map per (P_su, T_su), all the pairs of the levels needed.
    Reading: in each map along the speed lines (PCHIP in the expansion x = 1 - P_ex/P_su, then in N_rot), then linear in
    P_su and T_su at the same N_rot and x. m_dot and eta_is are read; no corrected variables (checked against the rows
    solved: less accurate, above all close to choking).
    Outside the levels: nearest level, m_dot scaled by rho a of the inlet; the variables outside are returned.
    """

    def __init__(self, df):
        ok = df[(df["converged"] == True)].dropna(subset=["m_dot", "N_rot", "P_ex_calc", "eta_is"])
        self.P = np.array(sorted(df["P_su"].unique()), dtype=float)
        self.T = np.array(sorted(df["T_su"].unique()), dtype=float)
        self.maps, self.n_points, self.left_out = {}, len(ok), []   # left_out: (P_su, T_su, N_rot) without a speed line
        for i, P in enumerate(self.P):
            for j, T in enumerate(self.T):
                lines = []
                here  = ok[(ok["P_su"] == P) & (ok["T_su"] == T)]
                for N in sorted(df["N_rot"].unique()):
                    g = here[here["N_rot"] == N].sort_values("m_dot")
                    if not g["choke_point"].any():     # line without its limit: left out
                        self.left_out.append((float(P), float(T), float(N)))
                        continue
                    x, m, eta = 1 - g["P_ex_calc"].to_numpy(float) / P, g["m_dot"].to_numpy(float), g["eta_is"].to_numpy(float)
                    keep = np.r_[True, np.diff(np.maximum.accumulate(x)) > 1e-9]
                    if keep.sum() < 4:
                        self.left_out.append((float(P), float(T), float(N)))
                        continue
                    x, m, eta = x[keep], m[keep], eta[keep]
                    c = g[g["choke_point"] == True].iloc[0]
                    lines.append(dict(N=float(N), x=(x[0], x[-1]), m=PchipInterpolator(x, m), eta=PchipInterpolator(x, eta),
                                      row=str(c["choked_row"]), limit=str(c["flow_limit"])))
                self.maps[i, j] = lines

    @staticmethod
    def _weights(levels, v):
        v = min(max(v, levels[0]), levels[-1])
        if len(levels) == 1:
            return [(0, 1.0)]
        k = min(int(np.searchsorted(levels, v, side="right")) - 1, len(levels) - 2)
        b = (v - levels[k]) / (levels[k + 1] - levels[k])
        return [(q, w) for q, w in ((k, 1 - b), (k + 1, b)) if w > 0]

    def N_range(self, P, T):
        """Speeds covered by all the maps used at (P, T)."""
        used = [(i, j) for i, _ in self._weights(self.P, P) for j, _ in self._weights(self.T, T)]
        for i, j in used:
            if len(self.maps[i, j]) < 2:
                raise MapInterpolationError(f"map at P_su = {self.P[i]/1e5:.1f} bar, T_su = {self.T[j]:.1f} K: "
                                            "less than 2 usable speeds")
        return max(self.maps[k][0]["N"] for k in used), min(self.maps[k][-1]["N"] for k in used)

    def _mix(self, P, T, f):
        """Linear in P_su and T_su of f(lines of one map)."""
        return sum(wp * wt * np.asarray(f(self.maps[i, j]), dtype=float)
                   for i, wp in self._weights(self.P, P) for j, wt in self._weights(self.T, T))

    @staticmethod
    def _along_N(lines, N, values):
        n = np.array([l["N"] for l in lines])
        return PchipInterpolator(n, np.array(values))(min(max(N, n[0]), n[-1]))

    def limits(self, P, T, N):
        """Expansion x = 1 - P_ex/P_su at the smallest mass flow and at the largest one (choking)."""
        return self._mix(P, T, lambda q: self._along_N(q, N, [l["x"] for l in q]))

    def read(self, P, T, N, x):
        """(m_dot, eta_is) at the expansion x."""
        def one(q):
            v = [np.clip(x, *l["x"]) for l in q]
            return self._along_N(q, N, [(l["m"](u), l["eta"](u)) for l, u in zip(q, v)])
        return self._mix(P, T, one)

    def limit(self, P, T, N):
        """(row, cause) of the largest mass flow, at the nearest speed: cause 'sonic or two-phase' when the levels around
        (P, T) do not agree; row of the level with the largest weight."""
        near = [(wp * wt, min(self.maps[i, j], key=lambda l: abs(l["N"] - N)))
                for i, wp in self._weights(self.P, P) for j, wt in self._weights(self.T, T)]
        causes = {l["limit"] for _, l in near}
        return max(near, key=lambda q: q[0])[1]["row"], causes.pop() if len(causes) == 1 else "sonic or two-phase"

    def outside(self, P, T, N=None):
        out = [k for k, v, r in (("P_su", P, self.P), ("T_su", T, self.T))
               if not r[0] * (1 - 1e-6) <= v <= r[-1] * (1 + 1e-6)]
        if N is not None:
            lo, hi = self.N_range(P, T)
            if not lo * (1 - 1e-6) <= N <= hi * (1 + 1e-6):
                out.append("N_rot")
        return out

    def save(self, path):
        with open(path, "wb") as fh:
            pickle.dump(self, fh, protocol=pickle.HIGHEST_PROTOCOL)

    def __repr__(self):
        out = "".join(f"\n    no speed line at {P/1e5:.1f} bar, {T:.1f} K, {N:.0f} rpm" for P, T, N in self.left_out)
        return (f"InletStateMap({self.n_points} pts, P_su {np.round(self.P/1e5, 1).tolist()} bar, T_su "
                f"{np.round(self.T, 1).tolist()} K){out}")


class AxialTurbineMeanLine(BaseComponent):
    """
    Off-design mean line of an axial turbine (Aungier), solved row by row or read from a map (2026-12-23: modes, choking).

    Parameter 'mode' (as expander_semi_empirical; 'map_mode' is still read when 'mode' is not given):
      'M_N' : m_dot and N_rot given, P_ex computed (default)
      'P_N' : P_ex and N_rot given, m_dot computed by the turbine
      'P_M' : P_ex and m_dot given, N_rot computed (map only)
    get_required_inputs() follows the mode. Parameter 'solve_type': 'map', else the rows are solved.

    Parameter 'choking':
      'limit' : (default) a choked turbine passes its largest mass flow.
                M_N: m_dot (inputs, su, ex) is reduced to it, P_ex = choking pressure.
                P_N: below the choking pressure m_dot, W_dot and the outlet enthalpy keep their choking values.
      'error' : TurbineChokedError in both modes.
    Results: choked, m_dot_requested (M_N, before the reduction), m_dot_max and P_ex_choke (when limited).
    flow_limit: '' (not limited), 'sonic' (choked = True) or 'two-phase': a row outlet reaches the two-phase region, which the
    model does not cover; the flow is limited in the same way but choked stays False (the real turbine could pass more).
    'sonic or two-phase' (choked False): map read between levels with different causes.

    Map at several inlet states (generate_map_processes with P_su_levels, T_su_levels): read by InletStateMap at the
    present su.p and su.T. map_outside: variables out of the range of the map at the last solve ('P_su', 'T_su', 'N_rot',
    'P_ex', 'm_dot'), empty when inside.
    With a map the limit needs the choking points of generate_map_processes (column choke_point); a map without them
    behaves as before. P_M on a map: no limit.
    """

    def __init__(self, fluid):
        super().__init__()
        self.inputs  = {}
        self.params  = {}
        self.fluid   = fluid
        self.AS      = CP.AbstractState('HEOS', fluid)
        self.stages  = []
        self.Vel_Tri_Last_Stage = {}

        self.su = MassConnector()
        self.ex = MassConnector()
        self.W  = WorkConnector()

        self.Dh0_stage_guess  = 0
        self.map_interpolator = None
        self._reset_choking()

    # =========================================================================
    #  Inner class: stage
    # =========================================================================

    class stage:

        _STATE_KEYS = ('H', 'S', 'P', 'D', 'A', 'V')

        def __init__(self, fluid):
            self.AS = CP.AbstractState('HEOS', fluid)

            self.total_states  = {
                1: dict.fromkeys(self._STATE_KEYS, np.nan),
                2: dict.fromkeys(self._STATE_KEYS, np.nan),
                3: dict.fromkeys(self._STATE_KEYS, np.nan),
            }
            self.static_states = {
                1: dict.fromkeys(self._STATE_KEYS, np.nan),
                2: dict.fromkeys(self._STATE_KEYS, np.nan),
                3: dict.fromkeys(self._STATE_KEYS, np.nan),
            }

            self.eta_is_R = None
            self.eta_is_S = None
            self.A_flow_S = None
            self.A_flow_R = None
            self.h_blade_S = None
            self.h_blade_R = None
            self.chord_S   = None
            self.chord_R   = None
            self.stage     = None
            self.AR        = None
            self.xhi_S1    = None
            self.xhi_S2    = None
            self.xhi_R1    = None
            self.xhi_R2    = None
            self.Vel_Tri_R = {}
            self.Vel_Tri_S = {}

        def _write_state(self, target_dict, position):
            d = target_dict[position]
            d['H'] = self.AS.hmass()
            d['S'] = self.AS.smass()
            d['P'] = self.AS.p()
            d['D'] = self.AS.rhomass()
            try:
                d['A'] = self.AS.speed_sound()
            except Exception:
                d['A'] = -1.0
            d['V'] = self.AS.viscosity()

        def update_total_AS(self, CP_INPUTS, input_1, input_2, position):
            self.AS.update(CP_INPUTS, input_1, input_2)
            self._write_state(self.total_states, position)

        def update_static_AS(self, CP_INPUTS, input_1, input_2, position):
            self.AS.update(CP_INPUTS, input_1, input_2)
            self._write_state(self.static_states, position)

    # =========================================================================
    #  Inner class: MapInterpolator
    # =========================================================================

    class MapInterpolator:
        _DEFAULT_TARGETS = ["W_dot", "eta_is", "P_ex_calc"]

        def __init__(
            self,
            df,
            *,
            method             = "linear",
            m_dot_col          = "m_dot",
            N_rot_col          = "N_rot",
            targets            = None,
            normalize          = True,
            fallback_nn        = True,
            min_converged_frac = 0.2,
        ):
            if method not in ("linear", "rbf", "nearest"):
                raise ValueError(f"method must be 'linear', 'rbf', or 'nearest'; got {method!r}")

            self.method       = method
            self.m_dot_col    = m_dot_col
            self.N_rot_col    = N_rot_col
            self.targets      = targets if targets is not None else list(self._DEFAULT_TARGETS)
            self.normalize    = normalize
            self.fallback_nn  = fallback_nn

            conv_col = df.get("converged", pd.Series(True, index=df.index))
            df_ok    = df[conv_col == True].copy()
            frac     = len(df_ok) / max(len(df), 1)

            if frac < min_converged_frac:
                raise MapInterpolationError(
                    f"Only {frac:.1%} of map points converged "
                    f"(threshold {min_converged_frac:.1%})."
                )

            df_ok = df_ok.dropna(subset=[m_dot_col, N_rot_col] + self.targets)
            if len(df_ok) < 4:
                raise MapInterpolationError(
                    f"Only {len(df_ok)} usable points after filtering – need at least 4."
                )

            m_raw = df_ok[m_dot_col].to_numpy(dtype=float)
            N_raw = df_ok[N_rot_col].to_numpy(dtype=float)

            self._m_scale = (float(m_raw.min()), float(m_raw.max()))
            self._N_scale = (float(N_raw.min()), float(N_raw.max()))

            # ---- forward interpolants: (m_dot, N_rot) -> targets ------------
            pts_fwd = self._normalize_2d(m_raw, N_raw, self._m_scale, self._N_scale)

            self._primary = {}
            self._nn      = {}

            for col in self.targets:
                if col not in df_ok.columns:
                    warnings.warn(f"MapInterpolator: target column {col!r} not found – skipping.")
                    continue
                vals = df_ok[col].to_numpy(dtype=float)
                self._primary[col] = self._build_interp(method, pts_fwd, vals)
                self._nn[col]      = NearestNDInterpolator(pts_fwd, vals)

            try:
                self._hull = Delaunay(pts_fwd)
            except Exception:
                self._hull = None

            # ---- inverse interpolants for P_N and P_M modes -----------------
            self._inv_primary = {}
            self._inv_nn      = {}
            self._inv_hull    = {}

            if "P_ex_calc" in df_ok.columns:
                P_raw         = df_ok["P_ex_calc"].to_numpy(dtype=float)
                self._P_scale = (float(P_raw.min()), float(P_raw.max()))

                # P_N mode: (N_rot, DP=P_su-P_ex) -> m_dot  [DP replaces P_ex as input]
                if "DP_calc" in df_ok.columns:
                    DP_raw         = df_ok["DP_calc"].to_numpy(dtype=float)
                    self._DP_scale = (float(DP_raw.min()), float(DP_raw.max()))
                else:
                    DP_raw         = df_ok["P_su"].to_numpy(dtype=float) - P_raw
                    self._DP_scale = (float(DP_raw.min()), float(DP_raw.max()))

                pts_PN = self._normalize_2d(N_raw, DP_raw, self._N_scale, self._DP_scale)
                self._inv_primary["PN_to_m"] = self._build_interp(method, pts_PN, m_raw)
                self._inv_nn["PN_to_m"]      = NearestNDInterpolator(pts_PN, m_raw)
                try:    self._inv_hull["PN"] = Delaunay(pts_PN)
                except: self._inv_hull["PN"] = None

                # P_M mode unchanged: (m_dot, P_ex) -> N_rot
                pts_PM = self._normalize_2d(m_raw, P_raw, self._m_scale, self._P_scale)
                self._inv_primary["PM_to_N"] = self._build_interp(method, pts_PM, N_raw)
                self._inv_nn["PM_to_N"]      = NearestNDInterpolator(pts_PM, N_raw)
                try:    self._inv_hull["PM"] = Delaunay(pts_PM)
                except: self._inv_hull["PM"] = None

            else:
                self._P_scale  = (0.0, 1.0)
                self._DP_scale = (0.0, 1.0)

            # 2026-12-23: choking point of each speed (generate_map_processes)
            self._choke = None
            if "choke_point" in df_ok.columns:
                c = df_ok[df_ok["choke_point"] == True].sort_values(N_rot_col)
                if len(c) >= 2:
                    self._choke = {k: c[col].to_numpy(dtype=float) for k, col in
                                   (("N", N_rot_col), ("m_dot", m_dot_col), ("P_ex_calc", "P_ex_calc"), ("P_su", "P_su"),
                                    ("eta_is", "eta_is"), ("W_dot", "W_dot"))}
                    self._choke["row"]   = c["choked_row"].astype(str).tolist()
                    self._choke["limit"] = (c["flow_limit"].astype(str).tolist() if "flow_limit" in c.columns
                                            else ["sonic"] * len(c))

            self._pts_raw = np.column_stack([m_raw, N_raw])
            self.n_points = len(df_ok)
            self.m_range  = self._m_scale
            self.N_range  = self._N_scale
            self.P_range  = self._P_scale
            self.DP_range = self._DP_scale

        # ------------------------------------------------------------------
        #  Private helpers
        # ------------------------------------------------------------------

        @staticmethod
        def _build_interp(method, pts, vals):
            if method == "linear":
                return LinearNDInterpolator(pts, vals)
            elif method == "rbf":
                return RBFInterpolator(pts, vals, kernel="thin_plate_spline", smoothing=0.0)
            else:
                return NearestNDInterpolator(pts, vals)

        @staticmethod
        def _normalize_2d(a, b, scale_a, scale_b):
            a = np.asarray(a, float)
            b = np.asarray(b, float)
            a_n = (a - scale_a[0]) / max(scale_a[1] - scale_a[0], 1e-12)
            b_n = (b - scale_b[0]) / max(scale_b[1] - scale_b[0], 1e-12)
            return np.column_stack([a_n, b_n])

        def _normalize(self, m, N):
            return self._normalize_2d(m, N, self._m_scale, self._N_scale)

        def _query_interp(self, primary, nn, pts):
            vals     = np.asarray(primary(pts), dtype=float).ravel()
            nan_mask = ~np.isfinite(vals)
            if nan_mask.any():
                if self.fallback_nn:
                    vals[nan_mask] = nn(pts[nan_mask]).ravel()
                else:
                    raise MapInterpolationError("Query point(s) outside hull.")
            return vals

        # ------------------------------------------------------------------
        #  Public query API
        # ------------------------------------------------------------------

        def hull_mask(self, m_arr, N_arr):
            pts = self._normalize(np.asarray(m_arr, float), np.asarray(N_arr, float))
            if self._hull is None:
                return np.ones(len(pts), dtype=bool)
            return self._hull.find_simplex(pts) >= 0

        def query_choke(self, N_rot):
            """Choking point at N_rot (linear between the speeds of the map): dict(m_dot, DP, P_ex_calc, eta_is, W_dot, row).
            None without choking points or outside their speeds."""
            c = getattr(self, "_choke", None)      # maps pickled before 2026-12-23
            if c is None or not c["N"][0] <= N_rot <= c["N"][-1]:
                return None
            out = {k: float(np.interp(N_rot, c["N"], c[k])) for k in ("m_dot", "P_ex_calc", "eta_is", "W_dot")}
            out["DP"]  = float(np.interp(N_rot, c["N"], c["P_su"] - c["P_ex_calc"]))
            k = int(np.argmin(np.abs(c["N"] - N_rot)))
            out["row"], out["limit"] = c["row"][k], c.get("limit", ["sonic"] * len(c["N"]))[k]
            return out

        def query(self, m_dot, N_rot):
            """M_N mode: (m_dot, N_rot) -> all targets."""
            res = self.query_batch(np.array([m_dot], float), np.array([N_rot], float))
            return {k: float(v[0]) for k, v in res.items()}

        def query_batch(self, m_arr, N_arr):
            """M_N mode vectorised."""
            pts = self._normalize(np.asarray(m_arr, float), np.asarray(N_arr, float))
            out = {}
            for col, interp in self._primary.items():
                out[col] = self._query_interp(interp, self._nn[col], pts)
            return out

        def query_PN(self, N_rot, P_ex, P_su):
            """P_N mode: (N_rot, P_ex) -> m_dot, W_dot, eta_is.
            Internally uses DP = P_su - P_ex as the interpolation coordinate.
            """
            DP    = P_su - P_ex
            pts   = self._normalize_2d(
                np.array([N_rot], float), np.array([DP], float),
                self._N_scale, self._DP_scale,
            )
            m_dot = float(self._query_interp(
                self._inv_primary["PN_to_m"], self._inv_nn["PN_to_m"], pts
            )[0])
            fwd = self.query(m_dot, N_rot)
            return {"m_dot": m_dot, "W_dot": fwd["W_dot"],
                    "eta_is": fwd["eta_is"], "P_ex_calc": P_ex}

        def query_PM(self, m_dot, P_ex):
            """P_M mode: (m_dot, P_ex) -> N_rot, W_dot, eta_is."""
            pts   = self._normalize_2d(
                np.array([m_dot], float), np.array([P_ex], float),
                self._m_scale, self._P_scale,
            )
            N_rot = float(self._query_interp(
                self._inv_primary["PM_to_N"], self._inv_nn["PM_to_N"], pts
            )[0])
            fwd = self.query(m_dot, N_rot)
            return {"N_rot": N_rot, "W_dot": fwd["W_dot"],
                    "eta_is": fwd["eta_is"], "P_ex_calc": P_ex}

        # ------------------------------------------------------------------
        #  Persistence
        # ------------------------------------------------------------------

        def save(self, path):
            with open(path, "wb") as fh:
                pickle.dump(self, fh, protocol=pickle.HIGHEST_PROTOCOL)
            print(f"[MapInterpolator] Saved to {path}  ({self.n_points} pts)")

        @staticmethod
        def load(path):
            with open(path, "rb") as fh:
                obj = pickle.load(fh)
            if not (hasattr(obj, "_primary") or isinstance(obj, InletStateMap)):
                raise TypeError(f"Expected MapInterpolator, got {type(obj)}")
            return obj

        def plot_coverage(self, ax=None, color="steelblue", alpha=0.55):
            if ax is None:
                _, ax = plt.subplots(figsize=(6, 4))
            ax.scatter(self._pts_raw[:, 0], self._pts_raw[:, 1],
                       s=14, c=color, alpha=alpha, label=f"{self.n_points} pts")
            ax.set_xlabel(f"{self.m_dot_col} [kg/s]")
            ax.set_ylabel(f"{self.N_rot_col} [rpm]")
            ax.set_title(
                f"MapInterpolator  –  method={self.method!r}  |  "
                f"m ∈ [{self.m_range[0]:.1f}, {self.m_range[1]:.1f}]  "
                f"N ∈ [{self.N_range[0]:.0f}, {self.N_range[1]:.0f}]"
            )
            ax.legend(fontsize=8)
            return ax

        def __repr__(self):
            return (
                f"MapInterpolator(method={self.method!r}, "
                f"n_points={self.n_points}, "
                f"m_range={self.m_range}, "
                f"N_range={self.N_range}, "
                f"P_range={self.P_range}, "
                f"targets={self.targets})"
            )

    # =========================================================================
    #  Data Handling
    # =========================================================================

    def _mode(self):
        mode = self.params.get('mode') or self.params.get('map_mode') or 'M_N'
        if mode not in ('M_N', 'P_N', 'P_M'):
            raise ValueError(f"mode must be 'M_N', 'P_N' or 'P_M'; got {mode!r}")
        return mode

    def _choking_error(self):
        choking = self.params.get('choking', 'limit')
        if choking not in ('limit', 'error'):
            raise ValueError(f"choking must be 'limit' or 'error'; got {choking!r}")
        return choking == 'error'

    def _reset_choking(self):
        self.choked, self.choked_row, self.flow_limit = False, "", ""
        self.map_outside = []
        self.m_dot_requested = self.m_dot_max = self.P_ex_choke = np.nan

    def set_inputs(self, **kwargs):
        """
        2026-12-23: check_calculable copies su.h and su.x (and su.T) in self.inputs and BaseComponent.set_inputs applies all
        self.inputs again: after a change of P_su or T_su the old enthalpy came back (wrong W_dot on the map). The inlet is
        P_su with T_su, or P_su with h_su when h_su is given.
        """
        if kwargs.get('h_su') is not None and kwargs.get('T_su') is None:
            drop = ('T_su', 'x_su')
        elif {'P_su', 'T_su'} <= set(self.inputs) | set(kwargs):
            drop = ('h_su', 'x_su')
        else:
            drop = ()
        for k in drop:
            if k not in kwargs:
                self.inputs.pop(k, None)
        super().set_inputs(**kwargs)

    def get_required_inputs(self):
        """2026-12-23: inputs of the mode; the third variable is computed by the turbine."""
        return ['P_su', 'T_su', 'fluid'] + {'M_N': ['m_dot', 'N_rot'], 'P_N': ['P_ex', 'N_rot'],
                                            'P_M': ['m_dot', 'P_ex']}[self._mode()]

    def set_stage_parameters(self, **parameters):
        n_stages = max(len(arr) for arr in parameters.values())
        if not hasattr(self, "stages"):
            self.stages = []
        while len(self.stages) < n_stages:
            self.stages.append(self.stage(self.fluid))
        for key, array in parameters.items():
            for i in range(len(array)):
                setattr(self.stages[i], key, array[i])

    def _suction_back_radius(self, stage, row):
        """
        2026-12-22 (Basile: "Utilise s/e dans Km comme pour le col"): radius of the Aungier K_M
        term = e of the rear suction surface, as the 1D design (axial_ML_design
        .suction_back_radius):
        stage e_S / e_R if given (exported by the design), else pitch / params['s_e_ratio']
        (scalar or {'S': , 'R': }, default 0.4). Was R_c_S / R_c_R (circular arc of the camber).
        """
        e = getattr(stage, 'e_' + row, None)
        if e is not None:
            return e
        s_e = self.params.get('s_e_ratio', 0.4)
        if isinstance(s_e, dict):
            s_e = s_e[row]
        return getattr(stage, 'pitch_' + row)/s_e if s_e > 0 else np.inf

    def _snapshot_from_machine(self):
        base_inputs = dict(
            P_su  = float(self.inputs['P_su']),
            T_su  = float(self.inputs['T_su']),
            P_ex  = float(self.inputs.get('P_ex') or np.nan),       # 2026-12-23: not an input of M_N
            m_dot = float(self.inputs.get('m_dot') or self._mass_flow_guess()),   # nor m_dot of P_N
            N_rot = float(self.inputs['N_rot']),
            fluid = self.fluid,
        )
        base_params  = dict(self.params)
        stage_params = {}
        import numbers
        def _ok(v): return (v is None) or isinstance(v, (numbers.Number, np.floating, np.integer))
        if self.stages:
            keys      = set().union(*(vars(st).keys() for st in self.stages))
            blacklist = {
                'AS', 'total_states', 'static_states',
                'Vel_Tri_S', 'Vel_Tri_R',
                'eta_is_R', 'eta_is_S',
                'M1_S', 'M2_S', 'M2_R', 'M3_R',
                'Y_vec_S', 'Y_vec_R',
                'delta_S', 'delta_R',
                'beta_g_S', 'beta_g_R',
            }
            for k in sorted(keys - blacklist):
                vals = [getattr(st, k, None) for st in self.stages]
                if any(_ok(v) for v in vals) and all(_ok(v) for v in vals):
                    stage_params[k] = vals
        return base_inputs, base_params, stage_params

    # =========================================================================
    #  Stage solving
    # =========================================================================

    def _wegstein_solve(self, f, x0, tol=1e-6, max_iter=100, q_min=-5.0, q_max=0.0):
        x_in       = np.array(x0, dtype=float)
        x_out_prev = None
        x_in_prev  = None

        for c in range(max_iter):
            x_out = np.array(f(x_in), dtype=float)
            res   = np.sum(np.abs((x_in - x_out) / np.where(np.abs(x_out) > 1e-30, x_out, 1.0)))

            if res < tol:
                f(x_out)
                return x_out

            if x_in_prev is None:
                x_new = (1.0 - self.params['damping']) * x_in + self.params['damping'] * x_out
            else:
                dx   = x_in  - x_in_prev
                df_  = x_out - x_out_prev
                mask = np.abs(dx) > 1e-30
                q    = np.where(mask, np.divide(df_, dx, where=mask, out=np.zeros_like(dx)), 0.0)
                q    = np.clip(q, q_min, q_max)
                w    = np.where(mask, q / (q - 1.0), self.params['damping'])
                x_new = w * x_in + (1.0 - w) * x_out

            x_in_prev  = x_in.copy()
            x_out_prev = x_out.copy()
            x_in       = x_new

        raise RuntimeError(
            f"Wegstein failed to converge after {max_iter} iterations "
            f"(final residual: {res:.3e})"
        )

    # =========================================================================
    #  Map interface
    # =========================================================================

    def load_map(self, df, *, method="linear", targets=None, normalize=True,
                 fallback_nn=True, min_converged_frac=0.2, verbose=True):
        if len(df[["P_su", "T_su"]].drop_duplicates()) > 1:   # 2026-12-23: several inlet states
            self.map_interpolator = InletStateMap(df)
            if verbose:
                print(f"[load_map] {self.map_interpolator}")
            return self.map_interpolator
        self.map_interpolator = self.MapInterpolator(
            df, method=method, targets=targets, normalize=normalize,
            fallback_nn=fallback_nn, min_converged_frac=min_converged_frac,
        )
        if verbose:
            print(
                f"[load_map] {self.map_interpolator.n_points} pts loaded  "
                f"| method={method!r}  "
                f"| m in [{self.map_interpolator.m_range[0]:.1f}, "
                f"{self.map_interpolator.m_range[1]:.1f}] kg/s  "
                f"| N in [{self.map_interpolator.N_range[0]:.0f}, "
                f"{self.map_interpolator.N_range[1]:.0f}] rpm  "
                f"| P in [{self.map_interpolator.P_range[0]/1e5:.2f}, "
                f"{self.map_interpolator.P_range[1]/1e5:.2f}] bar"
            )
        return self.map_interpolator

    def load_map_from_file(self, path, verbose=True):
        self.map_interpolator = self.MapInterpolator.load(path)
        if verbose:
            print(f"[load_map_from_file] Loaded {self.map_interpolator}")
        return self.map_interpolator

    def save_map_df(self, path, df, fmt="parquet"):
        from pathlib import Path as _Path
        p = _Path(path)
        if not p.suffix:
            p = p.with_suffix("." + fmt)
        fmt = fmt.lower()
        if fmt == "parquet":
            df.to_parquet(p, index=False)
        elif fmt == "csv":
            df.to_csv(p, index=False)
        else:
            raise ValueError(f"fmt must be 'parquet' or 'csv'; got {fmt!r}")
        print(f"[save_map_df] {len(df)} rows saved to '{p}'  (fmt={fmt!r})")

    def load_map_df(self, path, fmt="auto"):
        from pathlib import Path as _Path
        p = _Path(path)
        if fmt == "auto":
            fmt = p.suffix.lstrip(".").lower()
            if fmt not in ("parquet", "csv"):
                raise ValueError(f"Cannot infer format from extension {p.suffix!r}.")
        if fmt == "parquet":
            df = pd.read_parquet(p)
        elif fmt == "csv":
            df = pd.read_csv(p)
            if "converged" in df.columns:
                df["converged"] = df["converged"].astype(bool)
        else:
            raise ValueError(f"fmt must be 'parquet' or 'csv'; got {fmt!r}")
        print(f"[load_map_df] {len(df)} rows loaded from '{p}'")
        self.load_map(df, verbose=True)
        return df

    def solve_from_map(self, m_dot=None, N_rot=None, P_ex=None, *,
                       mode="M_N", strict_hull=False):
        """
        Resolve turbine from interpolated performance map.

        Modes
        -----
        M_N : (m_dot, N_rot) → P_ex, W_dot, eta_is   [default]
        P_N : (N_rot, P_ex)  → m_dot, W_dot, eta_is
        P_M : (m_dot, P_ex)  → N_rot, W_dot, eta_is
        """
        if self.map_interpolator is None:
            raise MapInterpolationError(
                "No performance map loaded. Call turbine.load_map(df_map) first."
            )

        self._reset_choking()
        P_below = None
        if isinstance(self.map_interpolator, InletStateMap):
            return self._solve_from_inlet_map(mode, m_dot, N_rot, P_ex)

        if mode == "M_N":
            _m = float(m_dot if m_dot is not None else self.inputs["m_dot"])
            _N = float(N_rot if N_rot is not None else self.inputs["N_rot"])
            if strict_hull:
                inside = self.map_interpolator.hull_mask(np.array([_m]), np.array([_N]))[0]
                if not inside:
                    raise MapInterpolationError(
                        f"Operating point (m_dot={_m:.3f}, N_rot={_N:.1f}) outside hull."
                    )
            choke = self.map_interpolator.query_choke(_N)
            if choke is not None and _m > choke["m_dot"]:            # 2026-12-23
                self._map_choked(choke, _m)
                self.m_dot_requested, _m = _m, choke["m_dot"]
                self.su.set_m_dot(_m)
                result = dict(choke)
            else:
                result = self.map_interpolator.query(_m, _N)
            
            self.inputs["m_dot"] = _m
            self.inputs["N_rot"] = _N
            self.m_dot_ex = _m
            
        elif mode == "P_N":
            _N   = float(N_rot if N_rot is not None else self.inputs["N_rot"])
            _P   = float(P_ex  if P_ex  is not None else self.inputs.get("P_ex", float("nan")))
            _Psu = float(self.inputs.get("P_su", float("nan")))
            choke = self.map_interpolator.query_choke(_N)
            if choke is not None and _Psu - _P > choke["DP"]:        # 2026-12-23: below the choking pressure
                self._map_choked(choke, choke["m_dot"], _Psu - choke["DP"])
                result  = dict(choke, P_ex_calc=self.P_ex_choke)
                P_below = _P
            else:
                result = self.map_interpolator.query_PN(_N, _P, _Psu)   # <-- add _Psu
            
            self.inputs["N_rot"] = _N
            self.m_dot_ex = result["m_dot"]
            self.inputs["m_dot"] = self.m_dot_ex                     # 2026-12-23
            
        elif mode == "P_M":
            _m = float(m_dot if m_dot is not None else self.inputs["m_dot"])
            _P = float(P_ex  if P_ex  is not None else self.inputs.get("P_ex", float("nan")))
            result = self.map_interpolator.query_PM(_m, _P)

            self.inputs["m_dot"] = _m
            self.W.set_N_rot(result["N_rot"])
            self.m_dot_ex = _m
            
        else:
            raise ValueError(f"mode must be 'M_N', 'P_N', or 'P_M'; got {mode!r}")

        self.eta_is    = result.get("eta_is",    float("nan"))
        # 2026-12-22: eta_is_tt is not a map target (nan in the map modes; solve() computes it)
        self.eta_is_tt = result.get("eta_is_tt", float("nan"))
        self.P_ex_calc = result.get("P_ex_calc", float("nan"))

        if self.ex is not None:
            try:
                self.ex.p = self.P_ex_calc
            except AttributeError:
                pass

        self._from_map = True
        self.AS.update(CP.PSmass_INPUTS, self.P_ex_calc, self.su.s)
        h_ex_is   = self.AS.hmass()
        self.h_ex = self.su.h - self.eta_is * (self.su.h - h_ex_is)
        if P_below is not None:   # 2026-12-23: work of the choking point, expansion down to P_ex without work
            self.P_ex_calc = P_below
            self.AS.update(CP.PSmass_INPUTS, P_below, self.su.s)
            self.eta_is = (self.su.h - self.h_ex) / (self.su.h - self.AS.hmass())
            if self.ex is not None:
                self.ex.p = P_below
        self.W_dot     = self.m_dot_ex * (self.su.h - self.h_ex)
        
        self.solved = True
        self.update_connectors(self.P_ex_calc, self.h_ex, self.m_dot_ex)

    def _solve_from_inlet_map(self, mode, m_dot, N_rot, P_ex):
        """solve_from_map for a map at several inlet states: read at su.p, su.T."""
        given = lambda v, k: float(v if v is not None else self.inputs[k])
        M, P, T = self.map_interpolator, self.su.p, self.su.T
        scale   = 1.0
        self.map_outside = M.outside(P, T)
        if self.map_outside:                       # nearest level, mass flow with rho a of the inlet
            Pc, Tc = min(max(P, M.P[0]), M.P[-1]), min(max(T, M.T[0]), M.T[-1])
            flux   = []
            for p, q in ((P, T), (Pc, Tc)):
                self.AS.update(CP.PT_INPUTS, p, q)
                flux.append(self.AS.rhomass() * self.AS.speed_sound())
            scale = flux[0] / flux[1]
        flow = lambda N, x: scale * float(M.read(P, T, N, x)[0])

        if mode == "P_M":
            m, x = given(m_dot, "m_dot"), 1 - given(P_ex, "P_ex") / P
            Ns   = np.linspace(*M.N_range(P, T), 15)
            f    = np.array([flow(N, x) - m for N in Ns])
            k    = np.nonzero(f[:-1] * f[1:] <= 0)[0]
            if len(k) == 0:
                raise MapInterpolationError(f"no speed of the map passes {m:.2f} kg/s at P_ex = {(1 - x)*P/1e5:.2f} bar "
                                            f"({m + f.min():.2f} to {m + f.max():.2f} kg/s)")
            N = brentq(lambda n: flow(n, x) - m, Ns[k[0]], Ns[k[0] + 1], xtol=1e-6)
            self.W.set_N_rot(N)
        else:
            N = given(N_rot, "N_rot")
            self.map_outside = M.outside(P, T, N)
        x_min, x_max = M.limits(P, T, N)
        limited = False
        if mode == "P_N":
            x       = 1 - given(P_ex, "P_ex") / P
            limited = x > x_max
            if x < x_min:
                self.map_outside.append("P_ex")
        elif mode == "M_N":
            m = given(m_dot, "m_dot")
            if m >= flow(N, x_max):
                x, limited = x_max, m > flow(N, x_max) * (1 + 1e-9)
            elif m <= flow(N, x_min):
                x = x_min
                self.map_outside.append("m_dot")
            else:
                x = brentq(lambda u: flow(N, u) - m, x_min, x_max, xtol=1e-10)
        else:
            limited = x > x_max
            if x < x_min:
                self.map_outside.append("P_ex")

        x_work = min(x, x_max)                     # below the limit: no more work
        value  = M.read(P, T, N, x_work)
        m_map, eta = scale * float(value[0]), float(value[1])
        if limited:
            row, cause = M.limit(P, T, N)
            self._map_choked(dict(m_dot=m_map, row=row, limit=cause, P_ex_calc=(1 - x_max) * P),
                             m if mode == "M_N" else m_map)
            if mode == "M_N":
                self.m_dot_requested, m = m, m_map
                self.su.set_m_dot(m)
        self.m_dot_ex  = m_map if mode == "P_N" else m
        if mode == "P_N":
            self.su.set_m_dot(m_map)
        self.P_ex_calc = (1 - x) * P
        self.inputs["m_dot"], self.inputs["N_rot"] = self.m_dot_ex, N

        def dh_is(p):
            self.AS.update(CP.PSmass_INPUTS, p, self.su.s)
            return self.su.h - self.AS.hmass()

        work           = eta * dh_is((1 - x_work) * P)
        self.eta_is    = work / dh_is(self.P_ex_calc)
        self.eta_is_tt = np.nan
        self.h_ex      = self.su.h - work
        self.W_dot     = self.m_dot_ex * work
        self._from_map = self.solved = True
        self.update_connectors(self.P_ex_calc, self.h_ex, self.m_dot_ex)

    def _map_choked(self, choke, m_dot, P_ex_choke=None):
        """State of a choked turbine read on the map; TurbineChokedError with choking = 'error'."""
        if self._choking_error():
            raise TurbineChokedError(int(choke["row"][1:]), choke["row"][0], m_dot,
                                     dict(m_dot=choke["m_dot"], M=np.nan, where='map',
                                          cause=choke.get("limit", "sonic")))
        self.flow_limit = choke.get("limit", "sonic")
        self.choked, self.choked_row, self.m_dot_max = self.flow_limit == "sonic", choke["row"], choke["m_dot"]
        self.P_ex_choke = choke["P_ex_calc"] if P_ex_choke is None else P_ex_choke

    # =========================================================================
    #  Loss Models
    # =========================================================================

    def _row_loss(self, stage, row, a_in, a_out, M_in, M_out, D, V, vm, v_out):
        """Aungier loss coefficients of a repeating row (angles of the loss model: rotor signs reversed)."""
        xhi_in = stage.xhi_S1 if row == 'S' else -stage.xhi_R1
        g = lambda name: getattr(stage, name + '_' + row)
        return aungier_loss_model(
            a_in, a_out, g('beta_g') * 180 / np.pi, xhi_in, g('chord'),
            0 if row == 'S' else self.params['delta_tip'], self.params['D_lw'], self.params['e_blade'],
            g('h_blade'), V, M_in, M_out, self.params['N_lw'],
            self._suction_back_radius(stage, row), D, g('pitch'),   # 2026-12-22
            g('t_blade'), g('t_TE'), vm, v_out, 1,
        )

    # ------------------------------------------------------------------
    #  Choking (2026-12-23)
    # ------------------------------------------------------------------

    def _row_exit(self, stage, row, v):
        """
        Outlet state of a repeating row for an imposed outlet velocity v [m/s] (relative for a rotor) and the
        inlet state of the row, with the loss and deviation of the solver: m_dot(v) is the mass flow for which
        the row system has this solution. The inlet total state and inlet angles must be set.
        Returns dict(v, h, p, M, m_exit, m_throat):
          m_exit   = rho v cos(outlet angle) A            (equation of the row system)
          m_throat = rho v A o/s : flow normal to the throat opening, Anderson et al. 2024 (J. Turbomach. 147(4)
                     041002), eq. 5 and 23, loss of the whole row included.
        ValueError if the outlet is supersonic or two-phase (no speed of sound).
        """
        inlet = stage.total_states[1 if row == 'S' else 2]
        h0, p0 = inlet['H'], inlet['P']
        A   = getattr(stage, 'h_blade_' + row) * 2 * np.pi * self.params['r_m']
        o_s = getattr(stage, 'o_' + row) / getattr(stage, 'pitch_' + row)
        h   = h0 - v**2 / 2
        self.AS.update(CP.HmassSmass_INPUTS, h, inlet['S'])
        p = self.AS.p()
        for _ in range(60):
            self.AS.update(CP.HmassP_INPUTS, h, p)
            if self.AS.phase() == CP.iphase_twophase:
                raise TwoPhaseOutletError("two-phase outlet")
            D, a, V = self.AS.rhomass(), self.AS.speed_sound(), self.AS.viscosity()
            M = v / a
            if M > 1:   # critical M < 1 with losses; the loss model is discontinuous at M = 1 (K_M)
                raise ValueError("supersonic outlet")
            if row == 'S':
                stage.M2_S = M
                self.compute_deviation_stator(stage)
                a_out = stage.xhi_S2 + stage.delta_S
                a_in, M_in = stage.Vel_Tri_S['alpha1'], stage.M1_S
            else:
                stage.M3_R = M
                self.compute_deviation_rotor(stage)
                a_out = -(stage.xhi_R2 + stage.delta_R)
                a_in, M_in = -stage.Vel_Tri_R['beta2'], stage.M2_R
            vm = v * np.cos(a_out)
            Y  = self._row_loss(stage, row, a_in, a_out, M_in, M, D, V, vm, v)['Y_tot']
            self.AS.update(CP.HmassP_INPUTS, h0, (p0 + Y * p) / (1 + Y))
            self.AS.update(CP.HmassSmass_INPUTS, h, self.AS.smass())
            p_new = self.AS.p()
            done  = abs(p_new - p) < 1e-9 * p
            p     = p_new
            if done:
                break
        return dict(v=v, h=h, p=p, M=M, m_exit=D * vm * A, m_throat=D * v * A * o_s)

    def row_choking(self, stage_index, row):
        """
        Largest mass flow of a repeating row for its present inlet state: maximum over the outlet velocity WITH
        the losses (Anderson et al. 2024: M = 1 is not the choking condition of a row with losses). Smaller of
        the outlet and throat maxima (o/s and the metal angle come from two correlations, a few % apart).
        Returns dict(m_dot [kg/s], M [-] at the maximum, where ('exit' / 'throat'), v_exit: velocity of the
        outlet maximum [m/s], cause: 'sonic', or 'two-phase' when the flow still increases where the outlet becomes
        two-phase).
        """
        stage = self.stages[stage_index]
        inlet = stage.total_states[1 if row == 'S' else 2]
        self.AS.update(CP.HmassSmass_INPUTS, inlet['H'], inlet['S'])
        a0, cache, two_phase = self.AS.speed_sound(), {}, []

        def flow(v, key):
            if v not in cache:
                try:
                    cache[v] = self._row_exit(stage, row, v)
                except TwoPhaseOutletError:
                    cache[v] = None
                    two_phase.append(v)
                except ValueError:   # M > 1, two-phase outlet or state out of range
                    cache[v] = None
            return -np.inf if cache[v] is None else cache[v][key]

        out, grid = {}, np.linspace(0.4, 1.2, 13) * a0
        for key in ('m_exit', 'm_throat'):
            k = int(np.argmax([flow(v, key) for v in grid]))
            if cache[grid[k]] is None:
                raise ValueError("row_choking: no outlet state")
            res = minimize_scalar(lambda v: -flow(v, key) if np.isfinite(flow(v, key)) else 1e30, method='bounded',
                                  bounds=(grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]),
                                  options={'xatol': 1e-4 * a0})
            out[key] = cache[max((v for v in cache if cache[v]), key=lambda v: cache[v][key])]
        where = 'exit' if out['m_exit']['m_exit'] <= out['m_throat']['m_throat'] else 'throat'
        best  = out['m_' + where]
        beyond = [v for v in cache if v > best['v']]
        cause  = 'two-phase' if beyond and min(beyond) in two_phase else 'sonic'
        return dict(m_dot=best['m_' + where], M=best['M'], where=where, v_exit=out['m_exit']['v'], cause=cause)

    def _row_near_choking(self, stage_index, row, system, error):
        """
        Row for which the fixed point failed: TurbineChokedError if it cannot pass the mass flow, else the
        subsonic solution by a root search on the outlet velocity (the fixed point diverges close to choking).
        """
        stage, m = self.stages[stage_index], self.inputs['m_dot']
        try:
            limit = self.row_choking(stage_index, row)
        except (ValueError, KeyError, TypeError):
            raise error
        if limit['m_dot'] < m:
            raise TurbineChokedError(stage_index + 1, row, m, limit) from error
        try:
            v = brentq(lambda v: self._row_exit(stage, row, v)['m_exit'] - m, 0.05 * limit['v_exit'],
                       limit['v_exit'], xtol=1e-9, rtol=1e-12)
        except ValueError:
            raise error
        e = self._row_exit(stage, row, v)
        x = np.array([e['h'], e['p']]) * 1e-5
        if np.sum(np.abs(np.asarray(system(x)) / x - 1)) > 1e-4:
            raise error

    def max_mass_flow(self, rtol=1e-3):
        """
        Mass flow at which the turbine chokes [kg/s], for the inlet total state and speed of the inputs, on the
        repeating stages (the last stator is not solved). Returns (m_dot, TurbineChokedError), m_dot at rtol below
        choking.
        """
        m_in, was_solved = self.inputs.get('m_dot'), getattr(self, 'solved', False)
        try:
            return self._choking_flow(m_in or self._mass_flow_guess(), rtol)
        finally:
            self.inputs['m_dot'] = m_in
            if was_solved and m_in is not None:
                self._solve_rows()                 # states of the operating point back

    def _mass_flow_guess(self):
        """First mass flow when none is given: rated one, else 0.3 rho a (inlet) times the throat area of the first stator
        (0.79 to 0.89 of the design flow of the three CO2 turbines checked)."""
        if self.params.get('mdot_rated'):
            return self.params['mdot_rated']
        s = self.stages[0]
        self.AS.update(CP.PT_INPUTS, self.su.p, self.su.T)
        return (0.3 * self.AS.rhomass() * self.AS.speed_sound() * s.o_S / s.pitch_S
                * s.h_blade_S * 2 * np.pi * self.params['r_m'])

    def _choking_flow(self, m_start, rtol):
        """Search of max_mass_flow; inputs['m_dot'] and the states are left at the last flow tried."""

        def choked(m):
            self.inputs['m_dot'] = m
            try:
                self._set_inlet()
                self.computeRepeatingStages()
            except TurbineChokedError as e:
                return e
            return None

        # bracket of 1 %, then the exact limit of the row that chokes there
        lo, hi, step = m_start, None, 0.01
        for x in (1.0,) + self.START_FACTORS:
            lo = m_start * x
            try:
                err = choked(lo)
                break
            except ValueError as error:            # out of range of the loss models
                failed = error
        else:
            raise failed
        while err is not None:
            hi, last = lo, err
            lo  *= 1 - step
            step = min(2 * step, 0.2)
            err  = choked(lo)
        step = 0.01
        while hi is None:
            m = lo * (1 + step)
            try:
                err = choked(m)
            except ValueError:
                step /= 4
                if step < 1e-5:
                    raise
                continue
            if err is None:
                lo, step = m, min(1.6 * step, 0.2)
            else:
                hi, last = m, err
        while hi / lo - 1 > 0.01:
            m   = 0.5 * (lo + hi)
            err = choked(m)
            if err is None:
                lo = m
            else:
                hi, last = m, err
        for _ in range(4 * int(self.params['nStages'])):
            m   = self._row_choking_flow(last) * (1 - rtol)
            cause, err = self._limit_cause, choked(m)
            if err is None:
                last.cause = cause
                return m, last
            last = err                             # another row chokes first
        raise RuntimeError("choking mass flow not found")

    def _row_choking_flow(self, error):
        """
        Mass flow equal to the largest one of the choked row of error (secant; the rows before it are solved at each
        mass flow, its largest mass flow varies smoothly with it). Moves to a row before it if that one chokes first.
        """
        old, m, limit = None, error.m_dot, error.m_dot_max
        self._limit_cause = error.cause
        for _ in range(40):
            g = limit / m - 1
            if abs(g) < 1e-7:
                break
            if old is None or old[1] == g:
                new = limit
            else:
                new = m - g * (m - old[0]) / (g - old[1])
                new = min(max(new, 0.7 * m), 1.3 * m)
            old, m = (m, g), new
            self.inputs['m_dot'] = m
            self._set_inlet()
            try:
                self.computeRepeatingStages(stop=(error.stage - 1, error.row))
                stage, n = self.stages[error.stage - 1], 2 if error.row == 'S' else 3
                system   = self.stator_blade_row_system if error.row == 'S' else self.rotor_blade_row_system
                self.curr_stage_index = error.stage - 1
                try:                               # inlet of the row, whatever its outlet (last one tried)
                    system(np.array([stage.static_states[n]['H'], stage.static_states[n]['P']]) * 1e-5)
                except ValueError:
                    pass
                lim   = self.row_choking(error.stage - 1, error.row)
                limit, self._limit_cause = lim['m_dot'], lim['cause']
            except TurbineChokedError as e:
                error, old, limit = e, None, e.m_dot_max
                self._limit_cause = e.cause
        return m

    # ------------------------------------------------------------------
    #  Mass flow computed by the turbine (2026-12-23)
    # ------------------------------------------------------------------

    START_FACTORS = (0.9, 1.1, 0.8, 1.2, 0.7, 1.35, 0.6, 1.5)   # other first flows when the rows are not solved
    CHOKING_RTOL = 1e-5   # solve(): distance to the choking mass flow (relative)

    def _solve_rows(self, m_dot=None):
        """All the rows at m_dot (default: the input). Returns the outlet static pressure [Pa]."""
        if m_dot is not None:
            self.inputs['m_dot'] = float(m_dot)
        self._set_inlet()
        self.computeRepeatingStages()
        self.computeLastStage()
        return self.stages[-1].static_states[2]['P']

    def _solve_at_choking(self, error=None):
        """Rows solved at the choking mass flow; choked, choked_row, m_dot_max and P_ex_choke set."""
        m, e = self._choking_flow(self.inputs['m_dot'], self.CHOKING_RTOL)
        self.P_ex_choke = self._solve_rows(m)
        self.flow_limit, self.choked = e.cause, e.cause == 'sonic'
        self.choked_row, self.m_dot_max = f"{e.row}{e.stage}", m
        return e

    def _solve_mass_flow(self, P_ex):
        """
        P_N mode: mass flow giving the outlet static pressure P_ex; the outlet pressure decreases with the mass
        flow at a given speed. Below the choking pressure: choking mass flow.
        """
        m    = float(self.inputs.get('m_dot') or self._mass_flow_guess())
        f    = lambda x: self._solve_rows(x) / P_ex - 1
        lo   = hi = None                           # f(lo) > 0 >= f(hi)
        step = 0.01
        m_first, starts = m, list(self.START_FACTORS)
        for _ in range(60):
            try:
                above = f(m) > 0
            except TurbineChokedError as error:
                choke = self._solve_at_choking()
                if self.P_ex_choke >= P_ex:
                    if self._choking_error():
                        raise choke from error
                    return
                hi = self.m_dot_max
                self._reset_choking()
                if lo is None:
                    m = hi * (1 - step)
                    step *= 1.6
                    continue
                break
            except (RuntimeError, ValueError) as error:   # rows not solved: flow out of range of the loss models
                if lo is not None:                 # smaller step up
                    step /= 4
                    m = lo * (1 + step)
                elif hi is not None:
                    raise ValueError(f"no mass flow gives P_ex = {P_ex/1e5:.2f} bar at {self.inputs['N_rot']:.0f} rpm: "
                                     f"rows not solved below {hi:.2f} kg/s") from error
                else:                              # first flow: others around it
                    if not starts:
                        raise
                    m = m_first * starts.pop(0)
                continue
            if above:
                lo = m
            else:
                hi = m
            if lo is not None and hi is not None:
                break
            m    *= 1 + step if above else 1 - step
            step  = min(1.6 * step, 0.2)
        else:
            raise ValueError(f"no mass flow gives P_ex = {P_ex/1e5:.2f} bar at {self.inputs['N_rot']:.0f} rpm")
        f(brentq(f, lo, hi, xtol=1e-7 * hi, rtol=1e-7))

    def stator_blade_row_system(self, x):
        stage = self.stages[self.curr_stage_index]
        ss    = stage.static_states
        ts    = stage.total_states

        h_static_out = x[0] * 1e5
        p_static_out = x[1] * 1e5

        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 2)

        stage.Vel_Tri_S['u']  = u  = self.u
        A_flow                     = stage.h_blade_S * (2 * np.pi * self.params['r_m'])
        stage.Vel_Tri_S['vm'] = vm = self.inputs['m_dot'] / (ss[2]['D'] * A_flow)

        if self.curr_stage_index == 0:
            vm1 = vm   # first row: inlet area unknown, vm of the outlet (as the design)
            stage.Vel_Tri_S['alpha1'] = alpha1 = stage.xhi_S1
            stage.Vel_Tri_S['vu1']    = vu1    = vm * np.tan(alpha1)
        else:
            # 2026-12-23: inlet velocities with the axial velocity at the outlet of the row before (same station);
            # was vm of this row outlet: equal at the design point only, energy not conserved elsewhere
            vm1 = self.stages[self.curr_stage_index - 1].Vel_Tri_R['vm']
            wu1 = np.tan(stage.Vel_Tri_S['beta1']) * vm1
            stage.Vel_Tri_S['wu1']    = wu1
            stage.Vel_Tri_S['vu1']    = vu1    = wu1 + u
            stage.Vel_Tri_S['alpha1'] = alpha1 = np.arctan(vu1 / vm1)

        stage.Vel_Tri_S['vm1'] = vm1
        stage.Vel_Tri_S['v1'] = v1 = np.sqrt(vm1**2 + vu1**2)
        if self.curr_stage_index == 0:
            # 2026-12-23: supply = total state (set in solve); static inlet h1 = h01 - v1^2/2 at s01
            h0in = ts[1]['H']
            stage.update_static_AS(CP.HmassSmass_INPUTS, h0in - v1**2 / 2, ts[1]['S'], 1)
        else:
            h0in = ss[1]['H'] + v1**2 / 2
            stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, ss[1]['S'], 1)
        stage.M1_S = v1 / ss[1]['A']

        h02 = h0in
        arg_v2 = max(0.0, 2 * (h02 - h_static_out))
        stage.Vel_Tri_S['v2'] = v2 = np.sqrt(arg_v2)
        stage.M2_S = v2 / ss[2]['A']
        stage.Vel_Tri_S['alpha2'] = np.arctan2(np.sqrt(max(0.0, v2**2 - vm**2)), vm)

        stage.Re_s     = stage.chord_S * (ss[2]['D'] * vm) / ss[2]['V']
        stage.AR_S     = stage.h_blade_S / stage.chord_S
        stage.beta_g_S = np.arcsin(stage.o_S / stage.pitch_S)

        stage.Y_vec_S = self._row_loss(stage, 'S', stage.Vel_Tri_S['alpha1'], stage.Vel_Tri_S['alpha2'],
                                       stage.M1_S, stage.M2_S, ss[2]['D'], ss[2]['V'], vm, v2)

        self.compute_deviation_stator(stage)
        alpha2_calc = stage.xhi_S2 + stage.delta_S
        v2_new      = vm / np.cos(alpha2_calc)

        Y      = stage.Y_vec_S['Y_tot']
        p0_out = (ts[1]['P'] + Y * p_static_out) / (1 + Y)
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)

        sout = ts[2]['S']
        hout = ts[2]['H'] - v2_new**2 / 2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 2)

        pout_calc = ss[2]['P']
        self.AS.update(CP.PSmass_INPUTS, pout_calc, ss[1]['S'])
        hout_s    = self.AS.hmass()
        stage.eta_is_S = (ss[1]['H'] - ss[2]['H']) / (ss[1]['H'] - hout_s)

        return np.array([hout, pout_calc]) * 1e-5

    def rotor_blade_row_system(self, x):
        stage = self.stages[self.curr_stage_index]
        ss    = stage.static_states
        ts    = stage.total_states

        h_static_out = x[0] * 1e5
        p_static_out = x[1] * 1e5

        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 3)

        stage.Vel_Tri_R['u']   = u   = self.u
        A_flow                       = stage.h_blade_R * (2 * np.pi * self.params['r_m'])
        stage.Vel_Tri_R['vm']  = vm  = self.inputs['m_dot'] / (ss[3]['D'] * A_flow)
        # 2026-12-23: inlet velocities with the axial velocity at the outlet of the row before (same station);
        # was vm of the rotor outlet
        stage.Vel_Tri_R['vm2'] = vm2 = stage.Vel_Tri_S['vm']
        stage.Vel_Tri_R['vu2'] = vu2 = vm2 * np.tan(stage.Vel_Tri_R['alpha2'])

        wu2 = vu2 - u
        stage.Vel_Tri_R['wu2']  = wu2
        stage.Vel_Tri_R['w2']   = w2 = np.sqrt(wu2**2 + vm2**2)
        stage.M2_R               = w2 / ss[2]['A']
        stage.Vel_Tri_R['beta2'] = np.arctan(wu2 / vm2)

        hin  = ss[2]['H']
        h0in = hin + w2**2 / 2
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, ss[2]['S'], 2)

        h03    = ts[2]['H']
        arg_w3 = max(0.0, 2 * (h03 - h_static_out))
        stage.Vel_Tri_R['w3'] = w3 = np.sqrt(arg_w3)
        stage.M3_R = w3 / ss[3]['A']
        stage.Vel_Tri_R['beta3'] = -np.arccos(np.clip(vm / (w3 + 1e-30), -1.0, 1.0))

        stage.Re_r     = stage.chord_R * (ss[3]['D'] * vm) / ss[3]['V']
        stage.AR_R     = stage.h_blade_R / stage.chord_R
        stage.beta_g_R = np.arcsin(stage.o_R / stage.pitch_R)

        stage.Y_vec_R = self._row_loss(stage, 'R', -stage.Vel_Tri_R['beta2'], -stage.Vel_Tri_R['beta3'],
                                       stage.M2_R, stage.M3_R, ss[3]['D'], ss[3]['V'], vm, w3)

        self.compute_deviation_rotor(stage)
        beta3_calc = stage.xhi_R2 + stage.delta_R
        w3_new     = vm / np.cos(beta3_calc)

        Y      = stage.Y_vec_R['Y_tot']
        p0_out = (ts[2]['P'] + Y * p_static_out) / (1 + Y)
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 3)

        sout = ts[3]['S']
        hout = h0in - w3_new**2 / 2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 3)

        pout_calc = ss[3]['P']
        self.AS.update(CP.PSmass_INPUTS, pout_calc, ss[2]['S'])
        hout_s    = self.AS.hmass()
        stage.eta_is_R = (ss[2]['H'] - ss[3]['H']) / (ss[2]['H'] - hout_s)

        return np.array([hout, pout_calc]) * 1e-5

    @staticmethod
    def deswirl_incidence_term(alpha1, xhi1, a=0.0117, n=1.43):
        """
        Incidence term of Lieblein's D_eq (1959, eq. 14): a (alpha - alpha*)^n, angle of attack in degrees,
        from minimum loss (alpha*) towards positive stall only (2026-12-16p, Basile; was a (alpha1 - xhi1) in
        radians, linear). a = 0.0117 NACA 65(A10), 0.007 C.4 circular arc. alpha1, xhi1 [rad]: inlet flow and
        metal angles; positive incidence = inlet flow angle beyond the metal angle on the turning side,
        i = sign(xhi1) (alpha1 - xhi1) (sign(alpha1) when xhi1 = 0). Negative incidence: 0 (Lieblein gives no
        branch). n = 1.43: exponent of eq. 14 (checked by Basile on the paper, 2026-12-16).
        """
        side = np.sign(xhi1) if xhi1 != 0 else np.sign(alpha1)
        i_deg = np.degrees(side*(alpha1 - xhi1))
        return a*max(i_deg, 0.0)**n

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

    def last_blade_row_system(self, x):
        stage = self.stages[-1]
        ss    = stage.static_states
        ts    = stage.total_states

        h_static_out = x[0] * 1e5
        p_static_out = x[1] * 1e5

        stage.update_static_AS(CP.HmassP_INPUTS, h_static_out, p_static_out, 2)

        stage.Vel_Tri_S['u']  = u  = self.u
        A_flow                     = stage.h_blade_S * (2 * np.pi * self.params['r_m'])
        stage.Vel_Tri_S['vm'] = vm = self.inputs['m_dot'] / (ss[2]['D'] * A_flow)

        # 2026-12-23: inlet velocities with the axial velocity at the outlet of the row before (same station);
        # was vm of this row outlet
        stage.Vel_Tri_S['vm1'] = vm1 = self.stages[-2].Vel_Tri_R['vm']
        wu1 = np.tan(stage.Vel_Tri_S['beta1']) * vm1
        stage.Vel_Tri_S['wu1']    = wu1
        stage.Vel_Tri_S['vu1']    = vu1    = wu1 + u
        stage.Vel_Tri_S['alpha1'] = alpha1 = np.arctan(vu1 / vm1)

        stage.Vel_Tri_S['v1'] = v1 = np.sqrt(vm1**2 + vu1**2)
        stage.M1_S = v1 / ss[1]['A']

        hin  = ss[1]['H']
        h0in = hin + v1**2 / 2
        stage.update_total_AS(CP.HmassSmass_INPUTS, h0in, ss[1]['S'], 1)

        h02    = h0in
        arg_v2 = max(0.0, 2 * (h02 - h_static_out))
        stage.Vel_Tri_S['v2'] = v2 = np.sqrt(arg_v2)
        stage.M2_S = v2 / ss[2]['A']

        # 2026-12-23: outlet angle of the blade (metal angle + deviation), as the other rows and the design.
        # Was the angle of the guessed outlet enthalpy, hout = h0in - v2^2/2 then gave the guess back.
        stage.beta_g_S = np.arcsin(min(stage.o_S / stage.pitch_S, 1.0))
        self.compute_deviation_stator(stage)
        stage.Vel_Tri_S['alpha2'] = alpha2 = stage.xhi_S2 + stage.delta_S
        v2_new   = vm / np.cos(alpha2)
        solidity = stage.chord_S / stage.pitch_S
        a        = 0.0117

        # 2026-12-16n: compressor-type losses of the de-swirl stator checked on the sources (see
        # deswirl_stator_losses): Lieblein D_eq and profile loss, Howell end-wall and secondary losses.
        # 2026-12-23: Lieblein's profile loss at zero incidence only (minimum loss of the blade); versus incidence:
        # Aungier (i > 0) or Ferrer-Vidal 2019 (i < 0), see cascade_off_design. Was Lieblein with D_eq at every
        # incidence: loss diverging above D_eq = 2, no loss of negative incidence. D_eq_S is kept as an indicator.
        AR_S = stage.h_blade_S / stage.chord_S
        stage.D_eq_S, _, Yew, Ys = self.deswirl_stator_losses(alpha1, alpha2, solidity, AR_S,
                                                              incidence_term=self.deswirl_incidence_term(alpha1, stage.xhi_S1, a))   # Lieblein eq. 14 (2026-12-16p)
        side = np.sign(stage.xhi_S1) if stage.xhi_S1 != 0 else np.sign(alpha1)
        stage.i_S = np.degrees(side * (alpha1 - stage.xhi_S1))
        stage.Yp_min_S = self.deswirl_stator_losses(stage.xhi_S1, alpha2, solidity, AR_S)[1]
        stage.Yp_S = Yp = off_design_profile_loss(stage.Yp_min_S, stage.i_S, np.degrees(abs(stage.xhi_S1)),
                                                  np.degrees(abs(stage.xhi_S1 - stage.xhi_S2)),
                                                  np.degrees((stage.xhi_S1 + stage.xhi_S2) / 2), solidity, stage.M1_S)

        DP_loss = (Yp + Yew + Ys) * (v1**2) * ss[1]['D'] / 2
        p0_out  = ts[1]['P'] - DP_loss
        stage.update_total_AS(CP.HmassP_INPUTS, h0in, p0_out, 2)

        sout = ts[2]['S']
        hout = h0in - v2_new**2 / 2
        stage.update_static_AS(CP.HmassSmass_INPUTS, hout, sout, 2)

        pout_calc = ss[2]['P']
        self.AS.update(CP.PSmass_INPUTS, pout_calc, ss[1]['S'])
        hout_s    = self.AS.hmass()
        stage.eta_is_S = (ss[1]['H'] - ss[2]['H']) / (ss[1]['H'] - hout_s)

        return np.array([hout, pout_calc]) * 1e-5

    # =========================================================================
    #  Deviation models
    # =========================================================================

    def compute_deviation_stator(self, stage):
        delta_0S = (
            np.arcsin(
                (stage.o_S / stage.pitch_S)
                * (1 + (1 - stage.o_S / stage.pitch_S) * (2 * stage.beta_g_S / np.pi)**2)
            )
            - stage.beta_g_S
        )
        if stage.M2_S <= 0.5:
            stage.delta_S = delta_0S
        else:
            # T14 (2026-12-17g): blend f = 1 at M = 0.5 to f = 0 at M = 1; X <= 1 (f < 0 above M = 1)
            X = min(2 * stage.M2_S - 1, 1.0)
            stage.delta_S = delta_0S * (1 - 10*X**3 + 15*X**4 - 6*X**5)

    def compute_deviation_rotor(self, stage):
        delta_0R = (
            np.arcsin(
                (stage.o_R / stage.pitch_R)
                * (1 + (1 - stage.o_R / stage.pitch_R) * (2 * stage.beta_g_R / np.pi)**2)
            )
            - abs(stage.beta_g_R)
        )
        if stage.M3_R <= 0.5:
            stage.delta_R = delta_0R
        else:
            # T14 (2026-12-17g): blend f = 1 at M = 0.5 to f = 0 at M = 1; X <= 1 (f < 0 above M = 1)
            X = min(2 * stage.M3_R - 1, 1.0)
            stage.delta_R = delta_0R * (1 - 10*X**3 + 15*X**4 - 6*X**5)

    # =========================================================================
    #  Flow computations
    # =========================================================================

    def computeVelTriangle(self):
        self.Vel_Tri['vu2OverU'] = (2*(1-self.R) + self.psi) / 2
        self.Vel_Tri['vu3OverU'] = (2*(1-self.R) - self.psi) / 2
        self.Vel_Tri['vmOverU']  = self.phi
        self.Vel_Tri['wu2OverU'] = self.Vel_Tri['vu2OverU'] - 1
        self.Vel_Tri['wu3OverU'] = self.Vel_Tri['vu3OverU'] - 1
        self.Vel_Tri['v2OverU']  = np.sqrt(self.Vel_Tri['vu2OverU']**2 + self.Vel_Tri['vmOverU']**2)
        self.Vel_Tri['w2OverU']  = np.sqrt(self.Vel_Tri['wu2OverU']**2 + self.Vel_Tri['vmOverU']**2)
        self.Vel_Tri['v3OverU']  = np.sqrt(self.Vel_Tri['vu3OverU']**2 + self.Vel_Tri['vmOverU']**2)
        self.Vel_Tri['w3OverU']  = np.sqrt(self.Vel_Tri['wu3OverU']**2 + self.Vel_Tri['vmOverU']**2)
        self.Vel_Tri['alpha1']   = self.Vel_Tri['alpha3'] = np.arctan(self.Vel_Tri['vu3OverU'] / self.Vel_Tri['vmOverU'])
        self.Vel_Tri['alpha2']   = np.arctan(self.Vel_Tri['vu2OverU'] / self.Vel_Tri['vmOverU'])
        self.Vel_Tri['beta1']    = self.Vel_Tri['beta3']  = np.arctan(self.Vel_Tri['wu3OverU'] / self.Vel_Tri['vmOverU'])
        self.Vel_Tri['beta2']    = np.arctan(self.Vel_Tri['wu2OverU'] / self.Vel_Tri['vmOverU'])

    def computeVelTriangleLastStage(self):
        self.Vel_Tri_Last_Stage['u']      = self.Vel_Tri['u']
        self.Vel_Tri_Last_Stage['vu2']    = 0
        self.Vel_Tri_Last_Stage['vu1']    = self.Vel_Tri['vu3']
        self.Vel_Tri_Last_Stage['vm']     = self.Vel_Tri['vm']
        self.Vel_Tri_Last_Stage['wu2']    = self.Vel_Tri_Last_Stage['vu2'] - self.Vel_Tri_Last_Stage['u']
        self.Vel_Tri['v2']                = np.sqrt(self.Vel_Tri['vu2']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['w2']                = np.sqrt(self.Vel_Tri['wu2']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri['w3']                = np.sqrt(self.Vel_Tri['wu3']**2 + self.Vel_Tri['vm']**2)
        self.Vel_Tri_Last_Stage['alpha1'] = self.Vel_Tri['alpha3']
        self.Vel_Tri_Last_Stage['alpha2'] = 0
        self.Vel_Tri_Last_Stage['beta1']  = self.Vel_Tri['beta3']
        self.Vel_Tri_Last_Stage['beta2']  = np.arctan(self.Vel_Tri['u'] / self.Vel_Tri['vm'])

    def computeBladeRow(self, stage_index, row_type):
        stage = self.stages[stage_index]
        self.curr_stage_index = stage_index
        ss = stage.static_states

        if 'P_ex' not in self.inputs:
            RP_1_row = 5 ** (1 / (2 * self.nStages))
        else:
            RP_1_row = (self.inputs['P_su'] / self.inputs['P_ex']) ** (1 / (2 * self.nStages))

        if row_type == 'S':
            h_out_guess = (ss[1]['H'] - self.Dh0_stage_guess / 2) if self.Dh0_stage_guess != 0 else ss[1]['H'] * 0.99
            pout_guess  = ss[1]['P'] / RP_1_row
            x0          = np.array([h_out_guess, pout_guess]) * 1e-5
            system, M_out = self.stator_blade_row_system, 'M2_S'
        else:
            h_out_guess = (ss[2]['H'] - self.Dh0_stage_guess / 2) if self.Dh0_stage_guess != 0 else ss[2]['H'] * 0.99
            pout_guess  = ss[2]['P'] / RP_1_row
            x0          = np.array([h_out_guess, pout_guess]) * 1e-5
            system, M_out = self.rotor_blade_row_system, 'M3_R'

        # 2026-12-23: choking. Fixed point failed: choked row or root search. Converged: the throat can still be
        # too small for the flow (checked above M = 0.6 only, far from choking below).
        try:
            system(self._wegstein_solve(system, x0))
        except (RuntimeError, ValueError) as error:
            self._row_near_choking(stage_index, row_type, system, error)
        else:
            if getattr(stage, M_out) > 0.6:
                keep  = dict(vars(stage))
                limit = self.row_choking(stage_index, row_type)
                vars(stage).update(keep)
                if limit['m_dot'] < self.inputs['m_dot']:
                    raise TurbineChokedError(stage_index + 1, row_type, self.inputs['m_dot'], limit)
        if row_type == 'R':
            self.compute_deviation_rotor(stage)

    def computeRepeatingStages(self, stop=None):
        """stop = (stage index, row): only the rows before this one (2026-12-23)."""
        self.nStages = self.params['nStages']

        for i in range(int(self.nStages)):
            if i == 0:
                if stop == (i, 'S'):
                    return
                self.computeBladeRow(i, 'S')
                self.compute_deviation_stator(self.stages[i])
                self.stages[i].Vel_Tri_R['alpha2'] = self.stages[i].Vel_Tri_S['alpha2']
                if stop == (i, 'R'):
                    return
                self.computeBladeRow(i, 'R')
                self.stages[i+1].Vel_Tri_S['beta1'] = self.stages[i].Vel_Tri_R['beta3']
                self.Dh0_stage_guess = (
                    self.stages[i].total_states[1]['H'] - self.stages[i].total_states[3]['H']
                )
            else:
                self.stages[i].static_states[1] = dict(self.stages[i-1].static_states[3])
                if stop == (i, 'S'):
                    return
                self.computeBladeRow(i, 'S')
                self.stages[i].Vel_Tri_R['alpha2'] = self.stages[i].Vel_Tri_S['alpha2']
                if stop == (i, 'R'):
                    return
                self.computeBladeRow(i, 'R')
                self.stages[i+1].Vel_Tri_S['beta1'] = self.stages[i].Vel_Tri_R['beta3']

    def computeLastStage(self):
        stage = self.stages[-1]
        stage.static_states[1] = dict(self.stages[-2].static_states[3])

        if 'P_ex' not in self.inputs:
            RP_1_row = 5 ** (1 / (2 * self.nStages))
        else:
            RP_1_row = (self.inputs['P_su'] / self.inputs['P_ex']) ** (1 / (2 * self.nStages))

        h_out_guess = stage.static_states[1]['H'] - self.Dh0_stage_guess / 2
        pout_guess  = stage.static_states[1]['P'] / RP_1_row
        x0          = np.array([h_out_guess, pout_guess]) * 1e-5

        stage.D_eq_S = np.nan
        try:
            self._wegstein_solve(self.last_blade_row_system, x0)
        except (RuntimeError, ValueError) as error:   # 2026-12-23
            raise LastStatorError(stage.D_eq_S, error) from error
        # 2026-12-23: stalled (positive or negative incidence) = profile loss above twice its minimum (Aungier);
        # was D_eq > 2
        self.last_stator_stalled = bool(stage.Yp_S > 2 * stage.Yp_min_S)

    # =========================================================================
    #  Main solver
    # =========================================================================

    def _set_inlet(self):
        self.omega_rads = 2 * np.pi * self.inputs['N_rot'] / 60
        self.u          = self.omega_rads * self.params['r_m']

        # 2026-12-23: su = TOTAL inlet state, as p0_su / T0_su of the design (was taken as static). The static
        # state (first guess = total) is updated with the inlet velocity in stator_blade_row_system.
        self.stages[0].update_total_AS(CP.PT_INPUTS, self.su.p, self.su.T, 1)
        self.stages[0].static_states[1] = dict(self.stages[0].total_states[1])

    def solve(self, map_case=False):
        """
        2026-12-23: modes and choking, see the class docstring. map_case: the connectors are not updated.
        """
        if not map_case and any(self.inputs.get(k) is None for k in self.get_required_inputs()):
            if not self.check_calculable():        # inputs read from the connectors
                self.solved = False
                return

        if self.params.get('solve_type') == "map":
            self.solve_from_map(mode = self._mode())
            return

        mode, P_ex = self._mode(), None
        self._reset_choking()
        self.solved = False
        if mode == 'P_M':
            raise ValueError("mode 'P_M' (N_rot computed) needs a map: solve_type = 'map'")
        elif mode == 'P_N':
            P_ex = float(self.inputs['P_ex'])
            self._solve_mass_flow(P_ex)
        else:
            m = self.inputs['m_dot']
            try:
                self._solve_rows()
            except TurbineChokedError:
                if self._choking_error():
                    raise
                self._solve_at_choking()
                self.m_dot_requested = m

        # 2026-12-23: outlet TOTAL enthalpy for the work and eta_is (total-to-static), as the design
        # (was the static one: outlet kinetic energy counted as work)
        hin   = self.stages[0].total_states[1]['H']
        h0out = self.stages[-1].total_states[2]['H']

        self.AS.update(
            CP.PSmass_INPUTS,
            self.stages[-1].static_states[2]['P'],
            self.stages[0].static_states[1]['S'],
        )
        hout_s = self.AS.hmass()

        self.W_dot     = self.inputs['m_dot'] * (hin - h0out)
        self.eta_is    = (hin - h0out) / (hin - hout_s)
        # total-to-total (2026-12-22, Basile): outlet total state of the last row,
        # eta_tt = (h01 - h0out) / (h01 - h0out_s), h0out_s = h(p0out, s01)
        self.AS.update(CP.PSmass_INPUTS, self.stages[-1].total_states[2]['P'],
                       self.stages[0].static_states[1]['S'])
        self.eta_is_tt = (hin - h0out) / (hin - self.AS.hmass())
        if P_ex is None:
            P_ex = self.stages[-1].static_states[2]['P']
        elif self.flow_limit:   # 2026-12-23: expansion from the choking pressure to P_ex without work
            self.AS.update(CP.PSmass_INPUTS, P_ex, self.stages[0].static_states[1]['S'])
            self.eta_is    = (hin - h0out) / (hin - self.AS.hmass())
            self.eta_is_tt = np.nan                # outlet total pressure not known
        self._from_map = False
        self.solved    = True

        if not map_case:
            if self.flow_limit or mode == 'P_N':       # mass flow computed by the turbine
                self.su.set_m_dot(self.inputs['m_dot'])
            self.update_connectors(
                P_ex,
                h0out,   # 2026-12-23: total enthalpy: W_dot = m_dot (su.h - ex.h), as solve_from_map
                self.su.m_dot,
            )

    def update_connectors(self, P_ex, h_ex, m_dot_ex):
        
        self.ex.reset()
        
        self.ex.set_p(P_ex)
        self.ex.set_h(h_ex)
        self.ex.set_m_dot(m_dot_ex)
        self.ex.set_fluid(self.su.fluid)
        self.W.set_W_dot(self.W_dot)
        self.W.set_N_rot(self.inputs['N_rot'])


# =============================================================================
#  Parallel map generation helpers
# =============================================================================

def _eval_point_from_snapshot(m, N, base_inputs, base_params, stage_params):
    try:
        turb = AxialTurbineMeanLine(base_inputs['fluid'])
        turb.set_inputs(
            m_dot = float(m),
            P_su  = base_inputs['P_su'],
            T_su  = base_inputs['T_su'],
            N_rot = float(N),
            fluid = base_inputs['fluid'],
            **({'P_ex': base_inputs['P_ex']} if np.isfinite(base_inputs['P_ex']) else {}),
        )
        # 2026-12-23: a map point is always the rows solved at (m, N), whatever the mode of the machine
        turb.set_parameters(**{**base_params, 'mode': 'M_N', 'solve_type': 'mean_line', 'choking': 'error'})
        if stage_params:
            turb.set_stage_parameters(**stage_params)

        turb.solve(map_case=True)

        P_ex_calc = float(turb.stages[-1].static_states[2]['P'])
        RP_calc   = turb.inputs['P_su'] / P_ex_calc if P_ex_calc else np.nan
        RP_target = turb.inputs['P_su'] / turb.inputs['P_ex'] if turb.inputs.get('P_ex') else np.nan

        # 2026-12-23: last stator state (choked points do not converge: see the except below)
        flags = dict(choked=False, choked_row="", flow_limit="", D_eq_last=float(turb.stages[-1].D_eq_S),
                     last_stator_stalled=turb.last_stator_stalled)

        # 2026-12-23: W_dot <= 0 (rotor driving the flow, p_ex > p_su: eta_is = ratio of two negative numbers) left out
        if turb.eta_is < 0.3 or turb.W_dot <= 0:
            return dict(
                **flags,
                m_dot=float(m), N_rot=float(N),
                P_su=float(base_inputs.get('P_su', np.nan)),
                DP_calc = np.nan,
                T_su=float(base_inputs.get('T_su', np.nan)),
                P_ex_target=float(base_inputs.get('P_ex', np.nan)),
                P_ex_calc=np.nan, RP_target=np.nan, RP_calc=np.nan,
                W_dot=np.nan, eta_is=np.nan, converged=False,
            )

        return dict(
            **flags,
            m_dot       = float(m),
            N_rot       = float(N),
            P_su        = float(turb.inputs['P_su']),
            T_su        = float(turb.inputs['T_su']),
            P_ex_target = float(turb.inputs.get('P_ex', np.nan)),
            P_ex_calc   = P_ex_calc,
            DP_calc     = float(turb.inputs['P_su']) - P_ex_calc,
            RP_target   = RP_target,
            RP_calc     = RP_calc,
            W_dot       = float(getattr(turb, 'W_dot', np.nan)),
            eta_is      = float(getattr(turb, 'eta_is', np.nan)),
            eta_is_tt   = float(getattr(turb, 'eta_is_tt', np.nan)),   # 2026-12-22, not a target
            converged   = True,
            note        = "",
        )

    except Exception as e:
        limited = isinstance(e, TurbineChokedError)   # 2026-12-23
        choked  = limited and e.cause == 'sonic'
        return dict(
            choked=choked, choked_row=f"{e.row}{e.stage}" if limited else "",
            flow_limit=e.cause if limited else "",
            D_eq_last=float(getattr(e, 'D_eq', np.nan)), last_stator_stalled=isinstance(e, LastStatorError),
            m_dot=float(m), N_rot=float(N),
            P_su=float(base_inputs.get('P_su', np.nan)),
            T_su=float(base_inputs.get('T_su', np.nan)),
            DP_calc = np.nan,
            P_ex_target=float(base_inputs.get('P_ex', np.nan)),
            P_ex_calc=np.nan, RP_target=np.nan, RP_calc=np.nan,
            W_dot=np.nan, eta_is=np.nan, converged=False, note=str(e),
        )


import os, sys
import pandas as pd
from tqdm import tqdm
from joblib import Parallel, delayed
import joblib
from contextlib import contextmanager
from joblib.parallel import BatchCompletionCallBack


@contextmanager
def tqdm_joblib(tqdm_object):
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


def _choking_flow_from_snapshot(N, base_inputs, base_params, stage_params):
    """Largest mass flow [kg/s] at the speed N, its row and its cause ('sonic' / 'two-phase'); nan, "", "" if not found."""
    for f in (1.0, 0.9, 0.8, 1.1, 0.7):            # first mass flow
        try:
            turb = AxialTurbineMeanLine(base_inputs['fluid'])
            turb.set_inputs(m_dot=f * base_inputs['m_dot'], P_su=base_inputs['P_su'], T_su=base_inputs['T_su'],
                            N_rot=float(N), fluid=base_inputs['fluid'])
            turb.set_parameters(**base_params)
            turb.set_stage_parameters(**stage_params)
            m, e = turb._choking_flow(f * base_inputs['m_dot'], turb.CHOKING_RTOL)
            return m, f"{e.row}{e.stage}", e.cause
        except Exception:
            continue
    return np.nan, "", ""


def generate_map_processes(machine, m_grid, N_grid, max_workers=-1, desc="Operation map", n_choke=5,
                           P_su_levels=None, T_su_levels=None):
    """
    Map of the rows solved at every (m, N) of the grids. 2026-12-23: the map goes up to choking. At each speed the choking
    mass flow is computed, the grid points above it are returned as choked without being solved, and n_choke points
    are added between the last grid point below it and choking, closer to each other towards choking (P_ex falls
    faster and faster); the last one is the choking point (column choke_point). n_choke = 0: grid only, as before.
    Column flow_limit: 'sonic' or 'two-phase' (outlet of a row at the limit of the model), choked is True for 'sonic' only.

    P_su_levels [Pa], T_su_levels [K]: the map is computed at every pair of these levels (default: the inlet state of the
    machine only) and read with InletStateMap. m_grid is given for the inlet state of the machine and scaled by rho a of
    the inlet at the others. n_choke > 0 needed.
    """
    os.environ.setdefault("OMP_NUM_THREADS",      "1")
    os.environ.setdefault("MKL_NUM_THREADS",      "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("NUMEXPR_MAX_THREADS",  "1")

    base_inputs, base_params, stage_params = machine._snapshot_from_machine()
    P0, T0 = base_inputs['P_su'], base_inputs['T_su']
    levels = [(float(P), float(T)) for P in (P_su_levels if P_su_levels is not None else [P0])
              for T in (T_su_levels if T_su_levels is not None else [T0])]
    if len(levels) > 1 and n_choke < 1:
        raise ValueError("a map at several inlet states needs n_choke > 0")
    AS = CP.AbstractState('HEOS', base_inputs['fluid'])

    def flux(P, T):
        AS.update(CP.PT_INPUTS, P, T)
        return AS.rhomass() * AS.speed_sound()

    inlets = []                                    # inputs and mass flow scale of each inlet state
    for P, T in levels:
        k = flux(P, T) / flux(P0, T0) if (P, T) != (P0, T0) else 1.0
        inlets.append((k, dict(base_inputs, P_su=P, T_su=T, m_dot=k * base_inputs['m_dot'], P_ex=base_inputs['P_ex'] * P / P0)))
    lines  = [(q, float(N)) for q in range(len(levels)) for N in N_grid]
    limits = [(np.nan, "", "")] * len(lines)
    if n_choke > 0:
        with tqdm(total=len(lines), desc="Largest mass flows", unit="speed", dynamic_ncols=True, ascii=True,
                  file=sys.stdout) as bar, tqdm_joblib(bar):
            limits = Parallel(n_jobs=max_workers, backend="loky", prefer="processes")(
                delayed(_choking_flow_from_snapshot)(N, inlets[q][1], base_params, stage_params) for q, N in lines)

    tasks, above, choke_points = [], [], {}
    for (q, N), (m_max, row, cause) in zip(lines, limits):
        k, inp = inlets[q]
        ms     = [float(k * m) for m in m_grid]
        if not np.isfinite(m_max):                 # not found: the grid points find out themselves
            tasks += [(m, N, inp) for m in ms]
            continue
        below  = [m for m in ms if m < m_max * (1 - 1e-4)]
        above += [dict(choked=cause == 'sonic', choked_row=row, flow_limit=cause, D_eq_last=np.nan,
                       last_stator_stalled=False, m_dot=m, N_rot=N, P_su=inp['P_su'], T_su=inp['T_su'], DP_calc=np.nan,
                       P_ex_target=inp['P_ex'], P_ex_calc=np.nan, RP_target=np.nan, RP_calc=np.nan,
                       W_dot=np.nan, eta_is=np.nan, converged=False,
                       note=f"{row} {cause} limit, at most {m_max:.2f} kg/s") for m in ms if m >= m_max * (1 - 1e-4)]
        m0     = max(below, default=0.95 * m_max)
        extra  = [float(m_max - (m_max - m0) * (1 - c / n_choke)**2) for c in range(1, n_choke + 1)]
        choke_points[extra[-1], N, inp['P_su'], inp['T_su']] = (row, cause)
        tasks += [(m, N, inp) for m in below + extra]
    total = len(tasks)

    with tqdm(total=total, desc=desc, unit="pt",
              dynamic_ncols=True, miniters=1, mininterval=0,
              ascii=True, file=sys.stdout) as bar, tqdm_joblib(bar):
        results = Parallel(n_jobs=max_workers, backend="loky", prefer="processes")(
            delayed(_eval_point_from_snapshot)(m, N, inp, base_params, stage_params)
            for (m, N, inp) in tasks
        )

    for r in results:
        limit = choke_points.get((r['m_dot'], r['N_rot'], r['P_su'], r['T_su'])) if r['converged'] else None
        r['choke_point'] = limit is not None
        if limit is not None:
            r['choked_row'], r['flow_limit'] = limit
    for r in above:
        r['choke_point'] = False
    return pd.DataFrame(results + above).sort_values(['P_su', 'T_su', 'N_rot', 'm_dot'], ignore_index=True)
