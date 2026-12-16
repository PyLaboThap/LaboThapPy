"""
Moving-boundary heat exchanger model with charge estimation (clean version).

Based on I. Bell et al., "A generalized moving-boundary algorithm to predict
the heat transfer rate of counterflow heat exchangers for any phase
configuration", Applied Thermal Engineering, 2015.

Differences with hex_MB_charge_sensitive.py (same public interface):

* All heat transfer and pressure drop correlations are called through one
  uniform interface, the same as the pipe correlations:
      heat_transfer_coefficient(AS, geom, cond, correlation)   (cond: a dictionary)
      pressure_drop(AS, geom, cond, correlation)               (cond: a dictionary)
  (see toolbox/heat_exchangers/hex_MB_charge_sensitive/hex_MB_correlations.py)
* Hot and cold streams share the same code through a small `_Side` object.
* The residual function handed to the root finder depends on Q only. Pressure
  drops and multi-pass cell positions are updated in an outer fixed-point
  loop around the root finder instead of inside it.
* An oversized exchanger (residual still positive at the pinch-limited heat
  rate) returns that heat rate instead of failing.
* Distributed pressure drops are evaluated once per outer iteration instead
  of at every residual evaluation.
* Automatic correlation choice (name None or 'auto'): ONE correlation per side and per cell phase
  (liquid, vapor, two-phase, transcritical), chosen at the state where the fluid enters the phase
  and kept for every cell of that phase (no switch from one cell to the next, continuous residual).
  Every registered correlation is tried at that state: first the ones whose parameters are all
  given, then the ones inside their validity range, then the ones established for the fluid
  (choose_htc_correlation / choose_dp_correlation of the dispatchers).
  After solve(), self.correlations gives every correlation used, automatic or given by the user,
  e.g. {'hot liquid htc': 'Martin', 'cold two-phase dp': 'Amalfi', 'hot dp': 'User-Defined'}.
  params['corr_choice'] = 'per_cell' restores the previous behaviour (choice at every cell).
"""

import warnings
from dataclasses import asdict
from dataclasses import dataclass

import numpy as np
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP
from CoolProp.Plots import PropertyPlot
from scipy.optimize import brentq

from labothappy.component.base_component import BaseComponent
from labothappy.connector.mass_connector import MassConnector
from labothappy.connector.heat_connector import HeatConnector

from labothappy.correlations.heat_exchanger.f_lmtd2 import f_lmtd2, F_shell_and_tube
from labothappy.correlations.properties.two_phase import compute_two_phase_density
from labothappy.correlations.void_fraction.void_fraction import (
    compute_void_fraction, VOID_FRACTION_MODELS, NEEDS_FLOW)

from labothappy.toolbox.heat_exchangers.hex_MB_charge_sensitive.hex_geometry import make_geometry, GEOMETRIES

from labothappy.correlations.convection.heat_transfer_coefficient_dispatch import (
    heat_transfer_coefficient, choose_htc_correlation, htc_correlation_parameters)
from labothappy.correlations.pressure_drop.pressure_drop_dispatch import (
    pressure_drop, cell_pressure_drop, choose_dp_correlation, dp_correlation_parameters)
from labothappy.correlations.pressure_drop.local_losses.ports import port_pressure_drop
from labothappy.correlations.properties.thermal_conductivity import conducticity_R1233zd

# Bounds used by the external pinch analysis (kept from the original model)
T_HOT_OUT_MIN = 218.0         # [K]
T_COLD_OUT_MAX = 273.15 + 481  # [K]

# Map cell phase -> key of the correlation dictionaries and of user-defined values
PHASE_TO_KEY = {'liquid': '1P', 'vapor': '1P', 'transcritical': 'SC',
                'two-phase': '2P', 'vapor-wet': '2P'}

PHASE_TO_UD = {'liquid': 'Liquid', 'vapor': 'Vapor', 'two-phase': 'Two-Phase',
               'vapor-wet': 'Vapor-wet', 'transcritical': 'Transcritical'}


def flow_state_from_phase(phase, side_name):
    """Phase of a cell + side ('H'/'C') -> 'SP', 'EVAP' or 'COND'."""
    if phase in ('two-phase', 'vapor-wet'):
        return 'COND' if side_name == 'H' else 'EVAP'   # the hot side gives heat, the cold side receives it
    if phase in ('liquid', 'vapor', 'transcritical'):
        return 'SP'
    raise ValueError(f"Unknown cell phase {phase!r}.")


def _conductivity(AS, cond, T=None, p=None):
    """Thermal conductivity, with the R1233zd(E) fit CoolProp lacks."""
    if cond.fluid == 'R1233zd(E)':
        return conducticity_R1233zd(cond.T if T is None else T, cond.p if p is None else p)
    return AS.conductivity()


def bulk_properties(AS, cond):
    """mu, k, Pr, cp, rho at the bulk state (AS set at (h, p))."""
    name = getattr(cond, 'fluid', None)
    if not name:
        try:
            name = AS.fluid_names()[0]
        except ValueError:          # tabular backends don't implement fluid_names
            name = AS.name()
    name.split('::')[-1]

    T, p = AS.T(), cond.p
    cp, rho = AS.cpmass(), AS.rhomass()
    try:
        mu, k = AS.viscosity(), AS.conductivity()
    except ValueError:
        mu = k = np.inf
    if not np.isfinite(mu):          # tabular backends return inf instead of raising
        mu = CP.PropsSI('V', 'T', T, 'P', p, name)
    if not np.isfinite(k):
        k = conducticity_R1233zd(T, p) if name == 'R1233zd(E)' else CP.PropsSI('L', 'T', T, 'P', p, name)
    return {"mu": mu, "k": k, "Pr": mu * cp / k, "cp": cp, "rho": rho}


def wall_viscosity(AS, cond, mu_bulk):
    """Viscosity at the wall temperature, bulk value if it cannot be evaluated."""
    try:
        AS.update(CP.PT_INPUTS, cond.p, cond.T_wall)
        mu_w = AS.viscosity()
    except:
        try:
            mu_w = CP.PropsSI('V', 'T', cond.T_wall, 'P', cond.p, AS.fluid_names()[0])
        except ValueError:
            return mu_bulk
        
    return mu_w if np.isfinite(mu_w) else mu_bulk


_SAT_CACHE = {}


def saturated_properties(AS, cond):
    """Saturated liquid / vapour properties at the cell pressure.

    They depend only on (fluid, backend, p): results are cached with p rounded
    to 1 Pa, which avoids recomputing them at every residual evaluation (this
    matters for fluids with slow property fallbacks such as R1233zd(E))."""
    key = (cond.fluid, AS.backend_name(), round(cond.p))
    props = _SAT_CACHE.get(key)
    if props is None:
        if len(_SAT_CACHE) > 20000:
            _SAT_CACHE.clear()
        props = _SAT_CACHE[key] = _saturated_properties(AS, cond, float(round(cond.p)))
    return props


def _saturated_properties(AS, cond, p):
    AS.update(CP.PQ_INPUTS, p, 0)
    try:
        mu_l = AS.viscosity()
    except ValueError:
        mu_l = CP.PropsSI('V', 'P', p, 'Q', 0, cond.fluid)
    rho_l, h_l, cp_l = AS.rhomass(), AS.hmass(), AS.cpmass()
    k_l = _conductivity(AS, cond, T=AS.T(), p=p)
    AS.update(CP.PQ_INPUTS, p, 1)
    rho_v, h_v = AS.rhomass(), AS.hmass()
    return {"mu_l": mu_l, "rho_l": rho_l, "k_l": k_l, "cp_l": cp_l,
            "Pr_l": mu_l * cp_l / k_l, "rho_v": rho_v, "i_fg": h_v - h_l}



# =============================================================================
# CELL OPERATING CONDITIONS
# =============================================================================

@dataclass
class CellConditions:
    """Operating data of one side of one cell (everything AS does not hold)."""
    fluid: str
    m_dot: float            # mass flow rate of the side, whole heat exchanger [kg/s]
    p: float                # mean pressure of the cell [Pa]
    h: float                # mean specific enthalpy of the cell [J/kg]
    T: float                # mean bulk temperature of the cell [K]
    T_wall: float           # wall temperature estimate [K]
    x: float = float("nan")         # mean vapour quality (two-phase cells) [-]
    T_sat: float = float("nan")     # mean saturation temperature [K]
    h_in: float = float("nan")      # enthalpy at the cell boundary of lower enthalpy [J/kg]
    h_out: float = float("nan")     # enthalpy at the cell boundary of higher enthalpy [J/kg]
    p_su: float = float("nan")      # side inlet pressure [Pa]
    q: float = float("nan")         # heat flux estimate [W/m^2]
    Q: float = float("nan")         # cell heat rate [W]
    DT_lm: float = float("nan")     # F * LMTD of the cell [K]
    alpha_other: float = float("nan")  # HTC of the other side [W/(m^2 K)]
    

class _Side:
    """Settings and state of one fluid stream ('H' = hot, 'C' = cold).

    Enthalpy-ordered vectors (hvec, pvec, Tvec, ...) go from low to high
    enthalpy on both sides: index 0 is the cold inlet / hot outlet end.
    """

    def __init__(self, name):
        self.name = name
        self.label = 'hot' if name == 'H' else 'cold'
        # settings
        self.htc_type = None      # 'Correlation' or 'User-Defined'
        self.htc_corr = {}        # {'1P': name, '2P': name, 'SC': name}
        self.htc_user = {}        # {'Liquid': value, ...}
        self.dp_corr = {}
        self.dp_user = 0.0
        # CoolProp states (re-created only if fluid or backend changes)
        self._AS_key = None
        self.AS = self.AS_sat = self.AS_heos = None
        # pressure-drop profile: cumulative pressure drop [Pa] vs. normalised
        # enthalpy measured from the side inlet (linear by default)
        self.DP = 0.0
        self.dp_s = np.array([0.0, 1.0])     # pressure profile: normalised enthalpy from the side inlet ...
        self.dp_f = np.array([0.0, 0.0])     # ... and cumulative pressure drop [Pa] (may decrease: gravity, momentum)

    @property
    def two_phase_possible(self):
        return not (self.incomp or self.SC)

    def correlation(self, phase, kind):
        """Correlation name for a cell phase ('SC' falls back to '1P')."""
        table = self.htc_corr if kind == 'htc' else self.dp_corr
        key = PHASE_TO_KEY[phase]
        # A 'vapor-wet' cell has a superheated bulk: its pressure drop is single phase
        if kind == 'dp' and phase == 'vapor-wet':
            key = '1P'
        name = table.get(key) or (table.get('1P') if key == 'SC' else None)
        # if name is None:
        #     raise ValueError(f"No '{key}' {'heat transfer' if kind == 'htc' else 'pressure drop'} "
        #                      f"correlation given for the {self.label} side (cell phase: {phase}).")
        return name


class HexMB(BaseComponent):
    """
    **Component**: Heat exchanger (moving boundary, charge sensitive)

    **Model**: Moving-boundary algorithm of Bell et al. (2015). The heat
    exchanger is split in cells bounded by the discretisation nodes and by
    the phase-change points of both fluids. For a heat rate Q, each cell k
    needs a fraction w_k = UA_required,k / UA_available,k of the total
    area. The solution is the Q for which sum(w) = 1. Pressure drops and the
    fluid charge (with a void-fraction model in two-phase cells) follow from
    the converged cells.

    **Geometries**: 'BPHE', 'STHE' (shell & tube), 'TFHE', 'PCHE'.

    **Assumptions**:
        - Steady state, no heat loss to the ambient.
        - Pressure drop and volume of a cell proportional to its area fraction.
        - Uniform wall temperature per cell (mean of the four cell temperatures).

    **Connectors**: su_H, su_C, ex_H, ex_C (MassConnector), Q (HeatConnector).

    **Parameters**:
        Flow_Type : 'CounterFlow', 'CrossFlow', 'Shell&Tube' or 'ParallelFlow'
        htc_type  : set by set_htc ('Correlation' or 'User-Defined')
        n_disc    : minimum number of cells
        Geometry  : depends on HTX_Type (see get_required_parameters)
        Optional  : n_series, n_parallel (default 1), AS_Type ('HEOS' or
                    tabular 'BICUBIC&HEOS' by default), roughness [m],
                    void_fraction_model (default 'Homogeneous'; charge and momentum pressure drop),
                    Q_rtol (1e-6), DP_rtol (1e-3), max_outer_iter (30)

    **Inputs**: P_su_H, T_su_H (or h_su_H), m_dot_H, fluid_H and the same for C.

    **Reversed inlet temperatures** (T_su_H < T_su_C, 2026-12-09): the heat goes from C to H; solved by a
        mirror model (self.mirror, streams' roles exchanged, '2P' correlations chosen automatically),
        Q_dot < 0, self.reversed = True. Inlet temperatures equal within 1e-2 K: Q_dot = 0, outlets = inlets.
        Not available for SPHE / SCHE (ValueError).

    **Outputs**: Q_dot [W] (> 0 from H to C), ex_H / ex_C states, DP_h / DP_c [Pa],
        Mvec_h / Mvec_c (charge per cell) [kg], M_h / M_c (total charge) [kg].
    """

    DP_TYPES = ('BPHE', 'STHE', 'PCHE', 'TFHE', 'SPHE', 'SCHE', 'HCHE')   # types with pressure drop correlations
    HTX_TYPES = tuple(GEOMETRIES)          # ('BPHE', 'STHE', 'TFHE', 'PCHE', 'SPHE'): one geometry class each

    def __init__(self, HTX_Type):
        super().__init__()
        if HTX_Type not in self.HTX_TYPES:
            raise ValueError(f"Heat exchanger types implemented for this model are: {self.HTX_TYPES}.")
        self.HTX_Type = HTX_Type
        self.geometry = make_geometry(HTX_Type)     # geometry resolution (hex_geometry.py)
        self.geo = None                              # GeometryResult, set by _setup_geometry

        self.su_H = MassConnector()
        self.su_C = MassConnector()
        self.ex_H = MassConnector()
        self.ex_C = MassConnector()
        self.Q = HeatConnector()

        self.H = _Side('H')
        self.C = _Side('C')
        self.params['DP_type'] = None
        self.eval = 0
        self.correlations = {}              # correlations used, filled by solve()
        self._auto_choice = {}
        self._Qmax_for_choice = np.nan
        self._warning_types_shown = set()   # (category, file, line) already shown by solve()

    # =========================================================================
    # INPUTS, PARAMETERS AND CORRELATION SETTINGS
    # =========================================================================

    def get_required_inputs(self):
        return ['P_su_H', 'T_su_H', 'm_dot_H', 'fluid_H', 'P_su_C', 'T_su_C', 'm_dot_C', 'fluid_C']

    def get_required_parameters(self):
        """General parameters + geometry parameters (they depend on the geometry options, e.g.
        PCHE ch_section / type_channel, see hex_geometry) + parameters needed by the
        correlations in addition to the geometry (_correlation_parameters)."""
        general = ['Flow_Type', 'htc_type', 'n_disc']
        geometry = self.geometry.required_parameters(self.params)
        required = []
        for name in general + geometry + self._correlation_parameters():
            if name not in required:
                required.append(name)
        return required

    def _correlation_parameters(self):
        """Parameters needed by the heat transfer and pressure drop correlations of both sides in
        addition to the geometry parameters (tables _REQUIRED_PARAMETERS of the dispatchers).
        For each side and each correlation key ('1P', '2P', 'SC'; 'SC' falls back on '1P'):
          - name given: the parameters of this correlation;
          - None / 'auto': the parameters of the registered correlation of the case that needs
            the fewest (the automatic choice can always fall back on it).
        '2P' is condensation on the hot side and evaporation on the cold side. STHE / TFHE: the
        side of each stream comes from shell_side / fin_side (not set yet: nothing added)."""
        p = self.params
        htx = self.HTX_Type
        curved = htx in ('SPHE', 'SCHE')            # channels with a radius of curvature

        # Which quantities use correlations
        kinds = []
        if p.get('htc_type') != 'User-Defined':
            kinds.append(('htc', htc_correlation_parameters))
        if p.get('DP_type') in ('Correlation_Global', 'Correlation_Disc'):
            kinds.append(('dp', dp_correlation_parameters))

        needed = []
        for side in (self.H, self.C):
            # Side of the stream for the dispatchers (STHE: shell / tube, TFHE: fin / tube)
            if htx == 'STHE' or htx == 'TFHE':
                outer_stream = p.get('shell_side') if htx == 'STHE' else p.get('fin_side')
                if outer_stream is None:
                    continue
                outer = 'shell' if htx == 'STHE' else 'fin'
                side_name = outer if outer_stream == side.name else 'tube'
            else:
                side_name = None
            two_phase_state = 'COND' if side.name == 'H' else 'EVAP'

            for kind, parameters in kinds:
                table = side.htc_corr if kind == 'htc' else side.dp_corr
                for key, state in (('1P', 'SP'), ('2P', two_phase_state), ('SC', 'SP')):
                    name = table.get(key)
                    if key == 'SC' and name is None:
                        name = table.get('1P')
                    needed += parameters(htx, side_name, state, name, curved)
        return needed

    def set_htc(self, htc_type="Correlation", Corr_H=None, Corr_C=None, UD_H_HTC=None, UD_C_HTC=None):
        """
        htc_type : 'User-Defined' (constant values per phase, given in UD_H_HTC /
                   UD_C_HTC with keys 'Liquid', 'Vapor', 'Two-Phase', 'Vapor-wet',
                   'Transcritical') or anything else = correlations, given in
                   Corr_H / Corr_C with keys '1P', '2P' and optionally 'SC'.

        BPHE : '1P' is the single-phase correlation and '2P' the condensation
                   (hot side) or evaporation (cold side) correlation; each value is
                   the name of a correlation or 'auto'. These names are validated by
                   BPHE_HTC at the first evaluation.

        STHE : the correlations of the shell side (cond 'side' = 'shell', single phase only) are 'Kern',
                   'Donohue' or 'Bell_Delaware'; those of the tube side ('tube') are the pipe correlations
                   ('Gnielinski', 'Dittus_Boelter', 'Liu', 'Cheng', 'Thome', 'Dobson_Chato', 'Steiner_Taborek',
                   'VDI', 'Gungor_Winterton', 'Choi', ...). '1P' is used for the single-phase cells
                   (and 'SC' for transcritical ones), '2P' for the condensation (hot side) or evaporation
                   (cold side) cells; None / 'auto' = automatic choice of the dispatcher.
        """
        self.params['htc_type'] = htc_type
        self.Corr_H, self.Corr_C = Corr_H, Corr_C
        self.UD_H_HTC, self.UD_C_HTC = UD_H_HTC, UD_C_HTC

        for side, corr, ud in ((self.H, Corr_H, UD_H_HTC), (self.C, Corr_C, UD_C_HTC)):
            if htc_type == "User-Defined":
                side.htc_type = "User-Defined"
                side.htc_user = dict(ud)
            else:
                side.htc_type = "Correlation"
                side.htc_corr = {k: v for k, v in dict(corr).items() if v is not None}
                # if self.HTX_Type not in ('BPHE', 'STHE', 'PCHE', 'TFHE'):   # names validated by the HTC dispatchers
                #     for name in side.htc_corr.values():
                #         check_correlation_name(name, "htc")

    def set_DP(self, DP_type=None, Corr_H=None, Corr_C=None, UD_H_DP=None, UD_C_DP=None):
        """
        DP_type : None (no pressure drop), 'User-Defined' (UD_H_DP / UD_C_DP in Pa),
                  'Correlation_Global' (one evaluation at the inlet state) or
                  'Correlation_Disc' (cell by cell, recomputed at every evaluation of the residual: see
                  objective_function; params DP_each_evaluation, DP_rtol_eval, DP_max_inner).
                  Correlations exist for the 'BPHE' and the 'STHE' (shell: 'Kern', 'Donohue', 'Bell_Delaware';
                  tubes: 'Churchill', 'Friedel', 'MSH', ... see pipe_DP_dispatcher).
                  'TFHE': finned side 'Pismennyi' (gas), tubes: pipe correlations.
                  'PCHE': the pipe correlations on the equivalent tube (D = D_h, L = L_c * n_series, roughness).
                  'SPHE': single phase 'Picon_Nunez' (default), 'Curved_rect_duct', 'Rect_duct', 'Sigalotti'; 'SCHE': 'Sigalotti', 'Ito';
                          two phase: pipe correlations ('Friedel', 'MSH', ... default auto) or 'Cioncolini', 'Ruffell', 'Fsadni'.
        """
        allowed = (None, "User-Defined", "Correlation_Global", "Correlation_Disc")
        if DP_type not in allowed:
            raise ValueError(f"DP_type must be one of {allowed}.")
        if DP_type in ("Correlation_Global", "Correlation_Disc") and self.HTX_Type not in self.DP_TYPES:
            raise NotImplementedError(f"No pressure drop correlation yet for {self.HTX_Type}: use DP_type None or "
                                      "'User-Defined'.")
        self.params['DP_type'] = DP_type
        for side, corr, ud in ((self.H, Corr_H, UD_H_DP), (self.C, Corr_C, UD_C_DP)):
            side.dp_user = float(ud or 0.0)
            side.dp_corr = {}
            if DP_type in ("Correlation_Global", "Correlation_Disc"):
                side.dp_corr = {k: v for k, v in dict(corr).items() if v is not None}
                # if self.HTX_Type not in ('BPHE', 'STHE', 'PCHE', 'TFHE'):      # validated by the pressure drop dispatchers
                #     for name in side.dp_corr.values():
                #         check_correlation_name(name, "dp")

    def set_void_fraction(self, void_fraction_model='Homogeneous'):
        """
        void_fraction_model : void fraction correlation used for the two-phase charge,
            one of VOID_FRACTION_MODELS ('Homogeneous', 'Zivi', 'Hughmark', ...).
            Can also be given with set_parameters(void_fraction_model=...).
        """
        if void_fraction_model not in VOID_FRACTION_MODELS:
            raise ValueError(f"void_fraction_model must be one of {VOID_FRACTION_MODELS}, get {void_fraction_model!r}.")
        self.params['void_fraction_model'] = void_fraction_model


    # =========================================================================
    # SET-UP: GEOMETRY AND FLUIDS
    # =========================================================================

    def _setup_geometry(self):
        """Side geometry dictionaries, mass fluxes, areas, volumes and the constant terms of the overall
        conductance UA, from the geometry class of the exchanger type (hex_geometry.py)."""
        p = self.params
        p.setdefault('n_series', 1)
        p.setdefault('n_parallel', 1)
        K = p.get('roughness', p.get('Tube_roughness', 0.0))
        res = self.geometry.solve(p, self.su_H.m_dot, self.su_C.m_dot, p['n_series'], p['n_parallel'], K)
        self.geo = res
        self._UA_fh, self._UA_fc = res.UA_f                # UA = 1/(fh/(ah Ah) + fc/(ac Ac) + R_extra)
        self._R_extra = res.R_extra
        for side, sg, m in ((self.H, res.H, self.su_H.m_dot), (self.C, res.C, self.su_C.m_dot)):
            side.geom = sg.geom
            side.G = m / sg.A_flow                          # mass flux in ONE channel / tube
            side.V_ch, side.V_port, side.V = sg.V_ch, sg.V_port, sg.V
        self.A_h, self.A_c = res.H.A, res.C.A
        self.G_h, self.G_c = self.H.G, self.C.G

    def _setup_fluids(self):
        """CoolProp states, inlet states, supercritical flags and saturation data."""
        for side, su in ((self.H, self.su_H), (self.C, self.su_C)):
            side.incomp = su.AS.backend_name() == 'IncompressibleBackend'
            # CoolProp name of the fluid: the connector keeps 'INCOMP::Name' for an incompressible
            # fluid, the INCOMP AbstractState takes 'Name' (the outlet connectors get su.fluid)
            side.fluid = su.fluid.split('::')[-1] if side.incomp else su.fluid
            if side.incomp:
                backend = "INCOMP"
            else:
                backend = "HEOS" if self.params.get('AS_Type') == 'HEOS' else "BICUBIC&HEOS"
            if side._AS_key != (backend, side.fluid):
                side.AS = CP.AbstractState(backend, side.fluid)
                side.AS_sat = CP.AbstractState(backend, side.fluid)
                side.AS_heos = None if side.incomp else CP.AbstractState("HEOS", side.fluid)
                side._AS_key = (backend, side.fluid)

            side.m_dot, side.h_su, side.p_su = su.m_dot, su.h, su.p
            AS = self._state(side, side.h_su, side.p_su)
            side.T_su = AS.T()
            side.SC = (not side.incomp) and side.p_su >= AS.p_critical()
            if side.two_phase_possible:
                side.AS_sat.update(CP.PQ_INPUTS, side.p_su, 0)
                side.h_bub_su = side.AS_sat.hmass()
                side.AS_sat.update(CP.PQ_INPUTS, side.p_su, 1)
                side.h_dew_su = side.AS_sat.hmass()
                side.x_su = (side.h_su - side.h_bub_su) / (side.h_dew_su - side.h_bub_su)
            else:
                side.x_su = np.nan

        # Names kept from the original model
        H, C = self.H, self.C
        self.AS_H, self.AS_C = H.AS, C.AS
        self.mdot_h, self.h_hi, self.p_hi, self.T_hi = H.m_dot, H.h_su, H.p_su, H.T_su
        self.mdot_c, self.h_ci, self.p_ci, self.T_ci = C.m_dot, C.h_su, C.p_su, C.T_su
        self.SC_h, self.SC_c = H.SC, C.SC
        self.h_incomp_flag, self.c_incomp_flag = int(H.incomp), int(C.incomp)

    def _state(self, side, h, p):
        """Return an AbstractState set at (h, p). Falls back on the full EOS
        when the tabular backend fails (typically very close to saturation)."""
        try:
            side.AS.update(CP.HmassP_INPUTS, h, p)
            return side.AS
        except ValueError:
            if side.AS_heos is None:
                raise
            side.AS_heos.update(CP.HmassP_INPUTS, h, p)
            return side.AS_heos

    # =========================================================================
    # CELL BOUNDARIES
    # =========================================================================

    def _pressure(self, side, s):
        """Pressure at normalised enthalpy s measured from the side inlet: inlet pressure minus the cumulative
        pressure drop of the profile (dp_s, dp_f [Pa]), which may decrease along the side (gravity on a
        downward flow, momentum recovery) and end below zero (pressure rise)."""
        return side.p_su - np.interp(s, side.dp_s, side.dp_f)

    def _local_saturation_enthalpies(self, side, h_a, h_b):
        """Bubble and dew enthalpies at the local pressure (pressure drop
        included), strictly inside the enthalpy range ]h_a, h_b[ of the side."""
        if not side.two_phase_possible:
            return []
        out = []
        for Q_flag in (0, 1):
            h_sat = side.h_bub_su if Q_flag == 0 else side.h_dew_su
            if np.any(side.dp_f != 0.0):
                for _ in range(4):   # h_sat = h_sat(p(h_sat)): fixed point, converges in 2-3 steps
                    s = (h_sat - h_a) / (h_b - h_a) if side.name == 'C' else (h_b - h_sat) / (h_b - h_a)
                    side.AS_sat.update(CP.PQ_INPUTS, float(self._pressure(side, min(1.0, max(0.0, s)))), Q_flag)
                    h_sat = side.AS_sat.hmass()
            if h_a < h_sat < h_b:
                out.append(h_sat)
        return out

    def calculate_cell_boundaries(self, Q):
        """Enthalpy, pressure, temperature and quality at every cell boundary for
        the heat rate Q. Nodes are: n_disc+1 evenly spaced nodes, the phase-change
        points of both fluids, and their images on the other fluid (energy balance)."""
        H, C = self.H, self.C
        self.h_co = C.h_su + Q / C.m_dot
        self.h_ho = H.h_su - Q / H.m_dot

        n_nodes = max(int(self.params['n_disc']), 1) + 1
        q_regular = np.linspace(0.0, Q, n_nodes)
        q_sat = [C.m_dot * (h - C.h_su) for h in self._local_saturation_enthalpies(C, C.h_su, self.h_co)]
        q_sat += [H.m_dot * (h - self.h_ho) for h in self._local_saturation_enthalpies(H, self.h_ho, H.h_su)]

        # Only exact duplicates are merged: dropping regular nodes that are merely
        # close to a phase-change node changes the number of cells abruptly and
        # makes the residual jump; a tiny cell contributes a tiny w instead.
        if q_sat:
            tol = 1e-9 * Q
            keep = np.ones(n_nodes, dtype=bool)
            keep[1:-1] = np.min(np.abs(q_regular[1:-1, None] - np.array(q_sat)[None, :]), axis=1) > tol
            q_nodes = np.sort(np.concatenate([q_regular[keep], q_sat]))
        else:
            q_nodes = q_regular

        self.hvec_c = C.h_su + q_nodes / C.m_dot
        self.hvec_h = self.h_ho + q_nodes / H.m_dot
        self.hnorm_c = q_nodes / Q
        self.hnorm_h = self.hnorm_c.copy()
        self.Qvec_c = C.m_dot * np.diff(self.hvec_c)
        self.Qvec_h = H.m_dot * np.diff(self.hvec_h)

        # Pressures (cold inlet at s=0 / index 0, hot inlet at s=0 / index -1)
        self.pvec_c = self._pressure(C, self.hnorm_c)
        self.pvec_h = self._pressure(H, 1.0 - self.hnorm_h)

        for side, hvec, pvec in ((C, self.hvec_c, self.pvec_c), (H, self.hvec_h, self.pvec_h)):
            self._boundary_states(side, hvec, pvec)
        self.Tvec_c, self.svec_c, self.x_vec_c = C.Tvec, C.svec, C.x_flag
        self.Tvec_h, self.svec_h, self.x_vec_h = H.Tvec, H.svec, H.x_flag
        self.Tvec_sat_pure_c, self.Tvec_sat_pure_h = C.Tsat, H.Tsat

        self.DT_pinch = np.min(self.Tvec_h - self.Tvec_c)
        self.DT_ho_ci = self.Tvec_h[0] - self.Tvec_c[0]
        self.DT_hi_co = self.Tvec_h[-1] - self.Tvec_c[-1]

    def _boundary_states(self, side, hvec, pvec):
        n = len(hvec)
        side.hvec, side.pvec = hvec, pvec
        side.Tvec, side.svec = np.empty(n), np.empty(n)
        for i in range(n):
            AS = self._state(side, hvec[i], pvec[i])
            side.Tvec[i], side.svec[i] = AS.T(), AS.smass()

        side.Tsat = np.zeros(n)
        if not side.two_phase_possible:
            side.x = np.full(n, np.nan)
            side.x_flag = np.full(n, 3.0)
            return
        h_l, h_v, T_l, T_v = np.empty(n), np.empty(n), np.empty(n), np.empty(n)
        constant_p = np.all(pvec == pvec[0])
        for i in range(n):
            if constant_p and i > 0:
                h_l[i], h_v[i], T_l[i], T_v[i] = h_l[0], h_v[0], T_l[0], T_v[0]
                continue
            side.AS_sat.update(CP.PQ_INPUTS, pvec[i], 0)
            h_l[i], T_l[i] = side.AS_sat.hmass(), side.AS_sat.T()
            side.AS_sat.update(CP.PQ_INPUTS, pvec[i], 1)
            h_v[i], T_v[i] = side.AS_sat.hmass(), side.AS_sat.T()
        side.h_l, side.h_v = h_l, h_v
        side.Tsat = 0.5 * (T_l + T_v)
        side.x = (hvec - h_l) / (h_v - h_l)
        # Original convention: -2 subcooled, 2 superheated, 3 supercritical/incompressible
        side.x_flag = np.where(side.x < 0, -2.0, np.where(side.x > 1, 2.0, side.x))

    # =========================================================================
    # MAXIMUM HEAT RATE (PINCH ANALYSIS)
    # =========================================================================

    def _compute_Qmax(self):
        """External pinch (outlet at the other inlet temperature), then internal
        pinch at the phase-change points, then a final no-crossing check."""
        H, C = self.H, self.C
        p_ho, p_co = H.p_su - H.DP, C.p_su - C.DP

        def h_at(side, p, T):
            for dT in (0.0, 1e-3, -1e-3):
                try:
                    side.AS.update(CP.PT_INPUTS, p, T + dT)
                    return side.AS.hmass()
                except ValueError:
                    continue
            side.AS_heos.update(CP.PT_INPUTS, p, T)
            return side.AS_heos.hmass()

        Qmax_h = H.m_dot * (H.h_su - h_at(H, p_ho, max(C.T_su, T_HOT_OUT_MIN)))
        Qmax_c = C.m_dot * (h_at(C, p_co, min(H.T_su, T_COLD_OUT_MAX)) - C.h_su)
        Qmax = self.Qmax_ext = min(Qmax_h, Qmax_c)
        self.Qmax_int = None

        # Internal pinch at the hot dew point / cold bubble point (Bell et al. eqs. 9-16)
        self.calculate_cell_boundaries(Qmax)
        crossing = self.Tvec_c > self.Tvec_h + 1e-9
        if H.two_phase_possible and np.any(crossing):
            i = np.where(crossing & np.isclose(self.x_vec_h, 1.0, atol=1e-9))[0]
            if i.size:
                i = i[0]
                h_c_pinch = h_at(C, self.pvec_c[i], self.Tvec_h[i])
                Qmax = self.Qmax_int = C.m_dot * (h_c_pinch - C.h_su) + H.m_dot * (H.h_su - self.hvec_h[i])
                self.calculate_cell_boundaries(Qmax)
        crossing = self.Tvec_c > self.Tvec_h + 1e-9
        if C.two_phase_possible and np.any(crossing):
            i = np.where(crossing & np.isclose(self.x_vec_c, 0.0, atol=1e-9))[0]
            if i.size:
                i = i[0]
                h_h_pinch = h_at(H, self.pvec_h[i], self.Tvec_c[i])
                Qmax = self.Qmax_int = C.m_dot * (self.hvec_c[i] - C.h_su) + H.m_dot * (H.h_su - h_h_pinch)
                self.calculate_cell_boundaries(Qmax)

        # Safety net: a temperature crossing can remain (e.g. single-phase pinch
        # caused by a varying cp). The smallest temperature difference is
        # continuous in Q, so its zero is found with Brent's method.
        if self.DT_pinch < -1e-3:
            def dT_min(Q):
                self.calculate_cell_boundaries(Q)
                return self.DT_pinch
            Qmax = self.Qmax_int = brentq(dT_min, 1e-6 * Qmax, Qmax, xtol=1e-7 * Qmax)

        # Internal pinch of the contact map (spiral: hot and cold cells facing each other at different positions)
        if self._multipass:
            Q_geo = self.contact.pinch(self, Q_hi=Qmax)
            if Q_geo is not None and Q_geo < Qmax:
                Qmax = self.Qmax_int = Q_geo

        self.Qmax = Qmax
        return Qmax

    # =========================================================================
    # RESIDUAL FUNCTION  (depends on Q only)
    # =========================================================================

    def objective_function(self, Q):
        """Return 1 - sum(w) for the heat rate Q (w_k: area fraction of cell k).

        With DP_type 'Correlation_Disc' (and params['DP_each_evaluation'] True, the default) the pressure drops are
        recomputed at EVERY evaluation: the cells of Q are built with the current pressure profile, the cell
        pressure drops are evaluated on these cells, and the loop is repeated until the totals agree within
        params['DP_rtol_eval'] (default 1e-4; at most params['DP_max_inner'] = 8 passes, damped by 0.5 from the
        third one). The residual is then a function of Q alone, consistent with its own pressure drops.
        Set DP_each_evaluation = False for the previous behaviour (profile frozen during a root search, updated
        by the outer loop of solve)."""
        if self.params.get('DP_type') != "Correlation_Disc" or not self.params.get('DP_each_evaluation', True):
            return self._objective_core(Q)
        rtol = self.params.get('DP_rtol_eval', 1e-4)
        for it in range(int(self.params.get('DP_max_inner', 8))):
            res = self._objective_core(Q)
            new = self._distributed_pressure_drops()
            relax = 1.0 if it < 2 else 0.5
            converged = True
            for side in (self.H, self.C):
                DP_new, s_new, f_new = self._limited_profile(side, *new[side.name])
                converged &= abs(DP_new - side.DP) <= max(0.1, rtol * abs(DP_new))
                old = np.interp(s_new, side.dp_s, side.dp_f)          # damped update of the whole profile
                side.dp_s, side.dp_f = s_new, old + relax * (f_new - old)
                side.DP = float(side.dp_f[-1])
            if converged:
                break
        return res

    def _objective_core(self, Q):
        """One evaluation of 1 - sum(w) at the heat rate Q, for the current pressure profile."""
        self.calculate_cell_boundaries(Q)
        self._update_contact()          # overlap, cell curvature and wall temperatures (needs Tvec_h/c only)
        self._cell_states()
        self._correction_factors()
        self._compute_htc()
        self._compute_UA()

        if self._multipass:
            self.w = self._w_geom_for_grid()      # cell positions used by the contact map
            self.LMTD_matrix, self.LMTD = self.contact.lmtd(self)
            
        self.UA_req = self.Qvec_h / (self.F * self.LMTD)
        self.w = self.UA_req / self.UA_avail
        self.w_sum = float(np.sum(self.w))
        self.w_cumsum = np.cumsum(self.w)
        self.eval += 1
        self._last_Q = Q

        return 1.0 - self.w_sum

    def _cell_states(self):
        """Phase, mean temperatures, pressures and qualities of every cell."""
        H, C = self.H, self.C
        Thi, Tho = self.Tvec_h[1:], self.Tvec_h[:-1]
        Tci, Tco = self.Tvec_c[:-1], self.Tvec_c[1:]
        self.n_cells = n = len(Thi)
        T_wall = 0.25 * (Thi + Tho + Tci + Tco)

        for side, T_in, T_out in ((H, Thi, Tho), (C, Tci, Tco)):
            side.h_mean = 0.5 * (side.hvec[1:] + side.hvec[:-1])
            side.p_mean = 0.5 * (side.pvec[1:] + side.pvec[:-1])
            side.T_mean = 0.5 * (T_in + T_out)
            side.T_wall = side.T_wall_cell.copy()           # reconciled with the contact map (= T_wall if none)
            side.Tsat_mean = 0.5 * (side.Tsat[1:] + side.Tsat[:-1])
            if side.incomp:
                side.phases = np.full(n, 'liquid', dtype=object)
                side.x_mean = np.full(n, np.nan)
            elif side.SC:
                side.phases = np.full(n, 'transcritical', dtype=object)
                side.x_mean = np.full(n, np.nan)
            else:
                x_cell = (side.h_mean - 0.5 * (side.h_l[1:] + side.h_l[:-1])) \
                    / (0.5 * (side.h_v[1:] + side.h_v[:-1]) - 0.5 * (side.h_l[1:] + side.h_l[:-1]))
                side.phases = np.where(x_cell < 0, 'liquid', np.where(x_cell > 1, 'vapor', 'two-phase')).astype(object)
                xc = np.clip(side.x, 0.0, 1.0)
                side.x_mean = 0.5 * (xc[1:] + xc[:-1])

        # Hot vapour cooled by a wall below its saturation temperature: condensation
        # on the wall ('vapor-wet'); the wall temperature seen by the fluid is T_sat.
        if H.two_phase_possible:
            vap = H.phases == 'vapor'
            H.T_wall[vap] = np.maximum(H.T_wall_cell[vap], H.Tsat_mean[vap])
            wet = vap & (H.T_wall_cell <= H.Tsat_mean)
            H.phases[wet] = 'vapor-wet'
            H.x_mean[wet] = 1.0

        self.phases_h, self.phases_c = H.phases, C.phases

        # Counter-flow LMTD of every cell (also used by the Han boiling correlation)
        DTA = np.maximum(Thi - Tco, 1e-6)
        DTB = np.maximum(Tho - Tci, 1e-6)
        with np.errstate(divide='ignore', invalid='ignore'):
            lmtd = (DTA - DTB) / np.log(DTA / DTB)
        self.LMTD = np.where(np.abs(DTA - DTB) < 1e-9 * np.maximum(DTA, DTB), DTA, lmtd)

    def _correction_factors(self):
        """LMTD correction factor F per cell for non counter-flow arrangements."""
        n = self.n_cells
        self.F = np.ones(n)
        flow = self.params['Flow_Type']
        if flow == "CounterFlow" or self.HTX_Type in ('SPHE', 'SCHE') \
                or (flow == 'Shell&Tube' and self.params.get('n_passes', 1) == 1):
            return
        Thi, Tho = self.Tvec_h[1:], self.Tvec_h[:-1]
        Tci, Tco = self.Tvec_c[:-1], self.Tvec_c[1:]
        for k in range(n):
            dTc, dTh = Tco[k] - Tci[k], Thi[k] - Tho[k]
            if dTc <= 1e-9 or dTh <= 1e-9:
                continue                                  # one side isothermal: F = 1
            R = dTh / dTc
            P = dTc / (Thi[k] - Tci[k])
            if flow == 'Shell&Tube':
                # (the original rule "P > 0.99 -> F = 0.01" was removed: it made the
                # residual jump by orders of magnitude where the exact F is still ~1)
                if R > 10:
                    F = 1.0
                elif self.params['n_passes'] % 2 == 0:
                    F = F_shell_and_tube(R, P, self.params['n_series'])
                    if not (np.isfinite(F) and F > 0):      # outside the formula's range
                        F = self._f_lmtd2(R, P)
                else:
                    F = self._f_lmtd2(R, P)
            else:
                F = self._f_lmtd2(R, P)
            self.F[k] = max(F, 0.0)

    def _f_lmtd2(self, R, P):
        """f_lmtd2 with two guards: C_r consistent with R (C_min/C_max of the
        cell), and R snapped to 1 when it is within round-off of 1 (the general
        formula of f_lmtd2 is 0/0 there and returns F = 0)."""
        if abs(R - 1.0) < 1e-6:
            R = 1.0
        F = f_lmtd2(R, P, self.params, min(R, 1.0 / R))
        return F if (np.isfinite(F) and 0.0 < F <= 1.0 + 1e-9) else 1.0

    def _cell_conditions(self, side, k, alpha_other=np.nan):
        n = self.n_cells
        return CellConditions(
            fluid=side.fluid, m_dot=side.m_dot, p=side.p_mean[k], h=side.h_mean[k],
            T=side.T_mean[k], T_wall=side.T_wall[k], x=side.x_mean[k], T_sat=side.Tsat_mean[k],
            h_in=side.hvec[k], h_out=side.hvec[k + 1], p_su=side.p_su,
            Q=self.Qvec_h[k], q=self.Qvec_h[k] * n / side.geom['A'],
            DT_lm=self.F[k] * self.LMTD[k], alpha_other=alpha_other)

    def _cond_dict(self, side, phase, AS, cond):
        """Translate the CellConditions of a cell (or of the inlet state) of a side into a dictionary.
        AS must be set at the mean state (h, p) of the cell.

        Two-phase cells : sigma (surface tension [N/m], from the AS at the cell state, when available).
        Always : every field of CellConditions by name (fluid, m_dot, p, h, T, T_wall,
                 x, T_sat, h_in, h_out, p_su, q, Q, DT_lm, alpha_other), plus
                 G (mass flux in ONE channel / ONE tube), T_w (= T_wall), heating (the side is the cold
                 one), phase and flow_state ('SP', 'EVAP', 'COND').
        BPHE, STHE and PCHE, single phase and 'vapor-wet' cells : mu, k, Pr, cp, D and rho (density), and
                 mu_w (wall viscosity) for liquids and transcritical fluids only.
                 ('vapor-wet' condenses for the HTC but is single phase for the pressure drop.)"""
        d = dict(cond.__dict__) 
        d['G'] = side.G
        d['phase'] = phase
        d['flow_state'] = flow_state_from_phase(phase, side.name)
        d['T_w'] = d['T_wall']                                     # name read by the pipe correlations
        d['heating'] = (side.name == 'C')                          # the cold side is heated
        other = self.H if side is self.C else self.C
        d['T_in'], d['p_in'], d['p_other_in'] = side.T_su, side.p_su, other.p_su   # inlet values (PCHE Bennett & Chen)
        if phase == 'two-phase':
            # surface tension of the saturated fluid at the cell pressure, from the HEOS state of the side:
            # the tabular backends (BICUBIC&HEOS) are not used, because with CoolProp 7.2 their
            # surface_tension() raises or returns the value of the first state for every later state.
            # If CoolProp has none for the fluid, the correlations ask for it (_sat_props).
            if side.AS_heos is not None:
                try:
                    side.AS_heos.update(CP.PQ_INPUTS, cond.p, 0.5)
                    d['sigma'] = side.AS_heos.surface_tension()
                except Exception:
                    pass
        if self.HTX_Type in ('BPHE', 'STHE', 'PCHE', 'TFHE', 'SPHE', 'SCHE') and (d['flow_state'] == 'SP' or phase == 'vapor-wet'):
            b = bulk_properties(AS, cond)                          # needs AS at (h, p)
            d.update(mu=b['mu'], k=b['k'], Pr=b['Pr'], cp=b['cp'], D=b['rho'], rho=b['rho'])
            if phase in ('liquid', 'transcritical'):
                d['mu_w'] = wall_viscosity(AS, cond, b['mu'])      # moves AS: keep it last
        return d

    # =========================================================================
    # AUTOMATIC CORRELATION CHOICE: ONE CORRELATION PER SIDE AND PER PHASE
    # =========================================================================

    def _phase_correlation(self, side, phase, kind):
        """Correlation name for a cell of a side.
        - name given by the user (Corr_H / Corr_C): returned as it is;
        - None or 'auto': the name chosen ONCE for this side and this phase
          (_choose_at_phase_entry), kept for every cell of the phase during the solve
          (no switch between cells).
        kind : 'htc' or 'dp'.
        params['corr_choice'] = 'per_cell': None / 'auto' is returned (automatic choice at every
        cell, previous behaviour).
        Every name used is recorded in self.correlations ('hot liquid htc' -> name)."""
        cell_phase = phase
        name = side.correlation(phase, kind)

        if name not in (None, 'auto'):
            used = name                                   # given by the user
        elif self.params.get('corr_choice', 'per_phase') == 'per_cell':
            used = name                                   # automatic choice at every cell
        else:
            # A 'vapor-wet' cell (superheated bulk, wet wall) condenses for the heat transfer and is
            # single phase for the pressure drop: it takes the choice of the two-phase zone (htc) or
            # of the vapor zone (dp) of the same side.
            if phase == 'vapor-wet':
                if kind == 'htc':
                    phase = 'two-phase'
                else:
                    phase = 'vapor'
            key = (side.name, phase, kind)
            if key not in self._auto_choice:
                self._auto_choice[key] = self._choose_at_phase_entry(side, phase, kind)
            used = self._auto_choice[key]

        # Record the correlation used for this side, cell phase and quantity
        if used in (None, 'auto'):
            self.correlations[f"{side.label} {cell_phase} {kind}"] = 'auto (per cell)'
        else:
            self.correlations[f"{side.label} {cell_phase} {kind}"] = used
        return used

    def _phase_entry_state(self, side, phase):
        """Enthalpy [J/kg] and pressure [Pa] where the fluid of a side enters a phase.
        The pressure is the side inlet pressure (pressure drop neglected for the choice).
          - phase of the side inlet, or no saturation (incompressible, transcritical): inlet state
          - two-phase: cold side (heated) just after the bubble point, hot side (cooled) just
            before the dew point
          - vapor: just after the dew point;  liquid: just before the bubble point
        'Just' = 0.01 % of the latent heat inside the phase, so that the state is not exactly
        on the saturation curve (single-phase properties are then defined)."""
        if not side.two_phase_possible:
            return side.h_su, side.p_su

        if side.x_su <= 0.0:
            inlet_phase = 'liquid'
        elif side.x_su >= 1.0:
            inlet_phase = 'vapor'
        else:
            inlet_phase = 'two-phase'
        if phase == inlet_phase:
            return side.h_su, side.p_su

        step = 1e-4 * (side.h_dew_su - side.h_bub_su)       # 0.01 % of the latent heat
        if phase == 'two-phase':
            if side.name == 'C':
                return side.h_bub_su + step, side.p_su
            return side.h_dew_su - step, side.p_su
        if phase == 'vapor':
            return side.h_dew_su + step, side.p_su
        return side.h_bub_su - step, side.p_su                 # liquid

    def _choose_at_phase_entry(self, side, phase, kind):
        """Name of the correlation chosen automatically for a side and a phase, ONCE, at the state
        where the fluid enters the phase (_phase_entry_state): every registered correlation is tried
        at this state and ranked (parameters given, then validity range, then fluid: see
        choose_htc_correlation / choose_dp_correlation).
        Conditions of this state:
          mass flux of the side, inlet pressure,
          wall temperature = mean of the two inlet temperatures,
          heat flux q = Qmax / A of the side (mean flux at the maximum heat rate: an upper estimate,
          read by the rules that need q, e.g. the supercritical CO2 windows).
        If no correlation can be computed at this state, None is returned (rule-based automatic
        choice at every cell for this phase) with a warning."""
        h, p = self._phase_entry_state(side, phase)
        AS = self._state(side, h, p)

        # Vapour quality of the entry state (nan without saturation)
        if side.two_phase_possible:
            x = (h - side.h_bub_su) / (side.h_dew_su - side.h_bub_su)
        else:
            x = np.nan

        # Mean heat flux at the maximum heat rate [W/m2]
        q = self._Qmax_for_choice / side.geom['A']

        cond = CellConditions(fluid=side.fluid, m_dot=side.m_dot, p=p, h=h, T=AS.T(),
                              T_wall=0.5 * (self.H.T_su + self.C.T_su), x=x,
                              h_in=h, h_out=h, p_su=side.p_su, q=q)
        cond_d = self._cond_dict(side, phase, AS, cond)
        AS = self._state(side, h, p)            # _cond_dict may move AS (wall viscosity)
        try:
            if kind == 'htc':
                return choose_htc_correlation(AS, side.geom, cond_d)
            return choose_dp_correlation(AS, side.geom, cond_d)
        except Exception as e:
            warnings.warn(f"{side.label} side, {phase}: the automatic {kind} correlation could "
                          f"not be chosen at the entry state of the phase "
                          f"({type(e).__name__}: {e}); "
                          "automatic choice at every cell instead.", stacklevel=2)
            return None

    def _compute_htc(self):
        """Heat transfer coefficient of every cell, hot side first (the cold
        side may need the hot-side value, e.g. Han boiling correlation)."""
        n = self.n_cells
        # self.correlations keeps the heat transfer correlations of the LAST evaluation only
        # (the cells of the solution): the entries of the previous evaluations are removed
        for label in [k for k in self.correlations if k.endswith(' htc')]:
            del self.correlations[label]
        for side in (self.H, self.C):
            side.alpha = np.empty(n)
            for k in range(n):
                phase = side.phases[k]
                if side.htc_type == "User-Defined":
                    side.alpha[k] = side.htc_user[PHASE_TO_UD[phase]]
                    self.correlations[f"{side.label} {phase} htc"] = 'User-Defined'
                    continue
                other = self.H.alpha[k] if side is self.C else np.nan
                cond = self._cell_conditions(side, k, alpha_other=other)
                AS = self._state(side, cond.h, cond.p)
                # try:
                cond_d = self._cond_dict(side, phase, AS, cond)
                geom_k = side.geom
                if side.name in self._R_cells:             # curved channels: radius of curvature of the cell
                    geom_k = {**side.geom, 'R_curv': float(self._R_cells[side.name][k])}
                side.alpha[k] = heat_transfer_coefficient(
                    AS, geom_k, cond_d, self._phase_correlation(side, phase, 'htc'))
                # except Exception as e:
                #     raise RuntimeError(f"{side.label} side, cell {k} ({phase}, T={cond.T:.2f} K, "
                #                        f"p={cond.p:.0f} Pa): {type(e).__name__}: {e}") from e
                    
        self.alpha_h, self.alpha_c = self.H.alpha, self.C.alpha

    def _compute_UA(self):
        """Available conductance of every cell if it covered the whole exchanger."""
        a_h, a_c = self.H.alpha, self.C.alpha
        if not self._multipass:
            self.UA_avail = 1.0 / (self._UA_fh / (a_h * self.A_h) + self._UA_fc / (a_c * self.A_c)
                                   + self._R_extra)
            return
        # Cells face several cells of the other stream: UA of every pair (row cell i of side 'ref',
        # column cell j of the other side), weighted by the wall area they share (overlap_matrix, set by
        # _update_contact). Matrices are indexed [row cell, column cell].
        if self.contact.ref == 'H':
            a_row, A_row, a_col, A_col = a_h, self.A_h, a_c, self.A_c
        else:
            a_row, A_row, a_col, A_col = a_c, self.A_c, a_h, self.A_h
        M = self.overlap_matrix
        UA_pair = 1.0 / (1.0 / (a_row[:, None] * A_row) + 1.0 / (a_col[None, :] * A_col) + self._R_extra)
        self.UA_matrix = UA_pair * M
        self.UA_avail = self.UA_matrix.sum(axis=1) / M.sum(axis=1)

    # ---- multi-pass: cell positions used for the tube/shell overlap -----------

    @property
    def _multipass(self):
        """True when the cells of the two streams do not face each other one to one (multi-pass shell & tube,
        spiral...): the geometry then provides a ContactMap."""
        return self.geo is not None and self.geo.contact is not None

    @property
    def contact(self):
        return self.geo.contact

    def _update_contact(self):
        """Overlap matrix of the cells, mean radius of curvature of the cells (spiral) and wall temperatures
        reconciled with the overlap. Called once per residual evaluation, before the heat transfer coefficients."""
        Thi, Tho = self.Tvec_h[1:], self.Tvec_h[:-1]
        Tci, Tco = self.Tvec_c[:-1], self.Tvec_c[1:]
        T_wall = 0.25 * (Thi + Tho + Tci + Tco)
        self._R_cells = {}
        if not self._multipass:
            self.H.T_wall_cell, self.C.T_wall_cell = T_wall, T_wall
            return
        self.w = self._w_geom_for_grid()          # cell positions (heat fractions) read by the contact routines
        self.overlap_matrix = M = self.contact.overlap(self)
        R_H, R_C = self.contact.cell_radius(self, 'H'), self.contact.cell_radius(self, 'C')
        if R_H is not None:
            self._R_cells = {'H': R_H, 'C': R_C}
        # wall temperature of every contact (i, j), averaged over the contacts of each cell (area weighted)
        Th, Tc = 0.5 * (Thi + Tho), 0.5 * (Tci + Tco)
        W_hc = M if self.contact.ref == 'H' else M.T                    # [hot cell, cold cell]
        if self.params.get('T_wall_mode', 'overlap') == 'mean':     # historical: (Thi + Tho + Tci + Tco) / 4
            self.H.T_wall_cell, self.C.T_wall_cell = T_wall, T_wall
            return
        WT = W_hc * 0.5 * (Th[:, None] + Tc[None, :])
        s_h, s_c = W_hc.sum(axis=1), W_hc.sum(axis=0)
        self.H.T_wall_cell = np.divide(WT.sum(axis=1), s_h, out=Th.copy(), where=s_h > 0)
        self.C.T_wall_cell = np.divide(WT.sum(axis=0), s_c, out=Tc.copy(), where=s_c > 0)

    def _w_geom_for_grid(self):
        """Cell positions assumed for the tube/shell overlap: length proportional
        to the heat of the cell (the original model assumed equal cells, which is
        the same thing on a regular grid).

        Note: making these positions self-consistent with the computed area
        fractions was tested (fixed point with Anderson acceleration) and gave
        LARGER errors against the exact 1-shell/2-pass eps-NTU solution (up to
        +12% instead of -1.6%/+2.9%): one vector of cell positions cannot describe
        both sides of a multi-pass exchanger. The positions are therefore kept
        fixed, which also keeps the residual a function of Q only."""
        return np.maximum(np.diff(self.hnorm_c), 1e-12)

    # =========================================================================
    # PRESSURE DROPS
    # =========================================================================

    def _port_dp(self, side):
        """Port / nozzle / header loss of a side [Pa], for the whole exchanger (local_losses/ports.py): BPHE ports
        (geom D_port), STHE shell nozzles (D_N_shell) and tube headers, PCHE headers, TFHE air-side duct nozzles
        (A_duct), SPHE / SCHE ends (Minton). Without a port / nozzle / duct size: 0, with a warning.
        cond: inlet state (D, T, cp, mu; None when the state has no such property) and, once the cells have
        been computed, the outlet state of the side (T_out, p_out, cp_out, D_out; used by the TFHE outlet nozzle)."""
        AS = self._state(side, side.h_su, side.p_su)
        cond = {'m_dot': side.m_dot, 'G': side.G, 'p': side.p_su, 'D': AS.rhomass(), 'T': AS.T()}
        for key, prop in (('mu', AS.viscosity), ('cp', AS.cpmass)):
            try:
                cond[key] = prop()
            except Exception:
                cond[key] = None          # e.g. two-phase inlet state: Re -> infinity limit in the header losses
        h_out = getattr(self, 'h_co' if side.name == 'C' else 'h_ho', None)
        if h_out is not None:                   # outlet state of the side (last computed cells)
            p_out = side.p_su - side.DP
            AS = self._state(side, h_out, p_out)
            cond.update(p_out=p_out, D_out=AS.rhomass(), T_out=AS.T())
            try:
                cond['cp_out'] = AS.cpmass()
            except Exception:
                pass
        return port_pressure_drop(side.geom, cond)

    def _init_pressure_drops(self):
        DP_type = self.params.get('DP_type')
        for side in (self.H, self.C):
            if DP_type is None:
                side.DP = 0.0
            elif DP_type == "User-Defined":
                side.DP = side.dp_user
                self.correlations[f"{side.label} dp"] = 'User-Defined'
            else:
                side.DP = self._inlet_pressure_drop(side)
            side.DP = self._limit_DP(side, side.DP)
            side.dp_s, side.dp_f = np.array([0.0, 1.0]), np.array([0.0, side.DP])     # linear first profile

    def _inlet_pressure_drop(self, side):
        """Pressure drop of the whole side evaluated at the inlet state (friction + port losses)."""
        if side.SC:
            phase = 'transcritical'
        elif side.two_phase_possible and 0.002 < side.x_su < 0.999:
            phase = 'two-phase'
        else:
            phase = 'liquid'
        cond = CellConditions(fluid=side.fluid, m_dot=side.m_dot, p=side.p_su, h=side.h_su,
                              T=side.T_su, T_wall=0.5 * (self.H.T_su + self.C.T_su),
                              x=side.x_su, p_su=side.p_su, h_in=side.h_su, h_out=side.h_su)
        AS = self._state(side, side.h_su, side.p_su)
        cond_d = self._cond_dict(side, phase, AS, cond)
        return pressure_drop(AS, side.geom, cond_d, self._phase_correlation(side, phase, 'dp')) \
            + self._port_dp(side)

    def _distributed_pressure_drops(self):
        """Cell-by-cell pressure drops for the current (converged) cells.
        Returns the new totals and updates the pressure profiles.
        Distributed terms of a cell (cell_pressure_drop): friction = friction over the full flow length times
        the length fraction of the cell; momentum = acceleration between the cell inlet and outlet; gravity =
        g rho_m dz, dz = geom['dz'] (total elevation change of the side, hex_geometry) x length fraction.
        void_fraction_model (default 'Homogeneous'): momentum flux and in-situ density. The port
        losses are added once per side, half in the cell of the inlet end and half in the cell of the outlet end.
        Terms kept per cell: side.DPvec_fric, side.DPvec_mom, side.DPvec_grav, side.DPvec_port (sum =
        side.DPvec), totals in self.DP_detail = {'H': {'friction', 'momentum', 'gravity', 'ports'}, 'C': {...}} [Pa]."""
        frac = self.w / np.sum(self.w)          # length fraction of every cell
        vf_model = self.params.get('void_fraction_model', 'Homogeneous')
        self.DP_detail = {}
        # self.correlations keeps the pressure drop correlations of the cells of the LAST evaluation
        # (the entries of the inlet estimate and of the previous outer iterations are removed)
        for label in [k for k in self.correlations if k.endswith(' dp')]:
            del self.correlations[label]
        new = {}
        for side in (self.H, self.C):
            DPvec_fric, DPvec_mom, DPvec_grav = np.empty(self.n_cells), np.empty(self.n_cells), np.empty(self.n_cells)
            for k in range(self.n_cells):
                phase = side.phases[k]
                cond = self._cell_conditions(side, k)
                AS = self._state(side, cond.h, cond.p)
                cond_d = self._cond_dict(side, phase, AS, cond)
                geom_k = side.geom
                if side.name in self._R_cells:             # curved channels: radius of curvature of the cell
                    geom_k = {**side.geom, 'R_curv': float(self._R_cells[side.name][k])}
                # enthalpy vectors go from low to high: the hot fluid flows from h_out to h_in
                h_in, h_out = (cond.h_in, cond.h_out) if side.name == 'C' else (cond.h_out, cond.h_in)
                dz = side.geom.get('dz', 0.0) * frac[k]       # elevation change of the cell [m] (> 0 upward)
                terms = cell_pressure_drop(AS, geom_k, cond_d, self._phase_correlation(side, phase, 'dp'),
                                           frac[k], h_in, h_out, dz, vf_model)
                DPvec_fric[k], DPvec_mom[k], DPvec_grav[k] = terms['friction'], terms['momentum'], terms['gravity']
            port = self._port_dp(side)
            i_in, i_out = (0, -1) if side.name == 'C' else (-1, 0)     # inlet end of the cell vectors
            DPvec_port = np.zeros(self.n_cells)
            DPvec_port[i_in] += 0.5 * port
            DPvec_port[i_out] += 0.5 * port
            DPvec = DPvec_fric + DPvec_mom + DPvec_grav + DPvec_port
            side.DPvec, side.DPvec_fric, side.DPvec_mom = DPvec, DPvec_fric, DPvec_mom
            side.DPvec_grav, side.DPvec_port = DPvec_grav, DPvec_port
            self.DP_detail[side.name] = {'friction': float(DPvec_fric.sum()), 'momentum': float(DPvec_mom.sum()),
                                         'gravity': float(DPvec_grav.sum()), 'ports': float(port)}
            # cumulative profile from the side inlet (cold: index 0, hot: last index)
            s_cells = self.hnorm_c if side.name == 'C' else (1.0 - self.hnorm_h)[::-1]
            dp_from_inlet = DPvec if side.name == 'C' else DPvec[::-1]
            total = float(np.sum(DPvec))
            cum = np.concatenate([[0.0], np.cumsum(dp_from_inlet)])
            new[side.name] = (total, s_cells, cum)          # cumulative pressure drop [Pa] from the side inlet
        self.DPvec_h, self.DPvec_c = self.H.DPvec, self.C.DPvec
        return new

    def _limit_DP(self, side, DP):
        if DP > 0.8 * side.p_su:
            warnings.warn(f"{side.label} side pressure drop ({DP:.0f} Pa) above 80% of the inlet "
                          f"pressure; limited to that value.", stacklevel=3)
            return 0.8 * side.p_su
        return DP                     # may be negative: pressure rise (gravity on a downward flow, deceleration)

    def _limited_profile(self, side, DP, s, f):
        """(DP, s, f) of a new distributed profile, the total limited by _limit_DP (profile scaled with it)."""
        DP_lim = self._limit_DP(side, DP)
        if DP_lim != DP:
            f = f * (DP_lim / DP)
        return DP_lim, s, f

    # =========================================================================
    # SOLVE
    # =========================================================================

    def solve(self, only_external=False, and_solve=True):
        """Solve the exchanger (see _solve_core).

        Warning summary (2026-12-14): the warnings raised during the resolution (correlations
        evaluated at every cell and every iteration, e.g. Pis'mennyi validity ranges) are
        recorded and shown at the END of the solve, ONE per type: same category and same line
        of code. The first message of each type is shown, with the number of messages of this
        type. The warning still points to the line that raised it (correlation file).
        A type is shown only once per exchanger: when the same exchanger is solved again (e.g.
        in a cycle iteration), the types already shown are not repeated.
        The warning filters are not changed: only the display function (warnings.showwarning)
        is replaced during the solve, so 'ignore' / 'error' filters of the user still apply.
        """
        recorded = []                       # (category, file, line, message) of each warning
        previous_showwarning = warnings.showwarning

        def record(message, category, filename, lineno, file=None, line=None):
            recorded.append((category, filename, lineno, str(message)))

        warnings.showwarning = record
        try:
            result = self._solve_core(only_external, and_solve)
        finally:
            # summary shown also when the solve fails
            warnings.showwarning = previous_showwarning
            self._show_warning_summary(recorded)
        return result

    def _show_warning_summary(self, recorded):
        """Show one warning per type (category, file, line), in the order of first occurrence,
        except the types already shown at an earlier solve of this exchanger.

        recorded : list of (category, file, line, message) recorded during the solve
        """
        first_message = {}      # (category, file, line) -> first message of this type
        count = {}              # (category, file, line) -> number of messages of this type
        for category, filename, lineno, message in recorded:
            key = (category, filename, lineno)
            if key not in first_message:
                first_message[key] = message
                count[key] = 0
            count[key] = count[key] + 1
        for key, message in first_message.items():
            if key in self._warning_types_shown:
                continue            # already shown at an earlier solve of this exchanger
            self._warning_types_shown.add(key)
            if count[key] > 1:
                message = message + f" [{count[key]} warnings of this type during the hex_MB " \
                                    "solve, first one shown]"
            category, filename, lineno = key
            warnings.warn_explicit(message, category, filename, lineno)

    def _solve_core(self, only_external=False, and_solve=True):
        if not self.check_calculable():
            raise ValueError("Component not calculable: check the inputs.")
        self._setup_geometry()          # before the parameter check: it derives some parameters
        self.check_parametrized()
        self._setup_fluids()
        H, C = self.H, self.C
        if not (H.m_dot > 0 and C.m_dot > 0):
            raise ValueError("hex_MB: a flow rate is not positive.")
        # Inlet temperatures (2026-12-09; before: ValueError when T_su_H - T_su_C <= 1e-2 K):
        #   equal within 1e-2 K -> no exchange (Q = 0);
        #   reversed            -> heat from C to H, solved by a mirror model, Q_dot < 0
        self.reversed = False
        if abs(H.T_su - C.T_su) <= 1e-2:
            return self._solve_no_exchange()
        if H.T_su < C.T_su:
            return self._solve_reversed()

        rtol_dp = self.params.get('DP_rtol', 1e-3)
        max_outer = int(self.params.get('max_outer_iter', 30))
        disc = self.params.get('DP_type') == "Correlation_Disc"

        # Automatic correlation choice, one per side and per phase (see _phase_correlation):
        # chosen again at every solve (the inputs may have changed)
        self._auto_choice = {}              # (side, phase, kind) -> correlation name
        # Correlations used for the solution, automatic or given: 'hot liquid htc' -> name
        # ('User-Defined' for constant values, 'auto (per cell)' with corr_choice = 'per_cell')
        self.correlations = {}
        self._Qmax_for_choice = np.nan      # Qmax of the first outer iteration (heat flux estimate)

        self._init_pressure_drops()
        self.eval = 0
        Q = None
        self.outer_iterations = 0

        # Outer fixed point on the distributed pressure drops (one pass otherwise):
        # solve Q with the current pressure profile, recompute the cell pressure
        # drops from the converged cells, repeat until the totals stop changing.
        for it in range(max_outer):
            self.outer_iterations = it + 1
            self._compute_Qmax()
            if np.isnan(self._Qmax_for_choice):
                self._Qmax_for_choice = self.Qmax
            if only_external or not and_solve:
                self.Q_dot = self.Qmax
                return self.Qmax
            Q = self._solve_heat_rate(Q)
            if not disc:
                break
            new = self._distributed_pressure_drops()
            updates, converged = [], True
            for side in (H, C):
                DP_new, s, f = self._limited_profile(side, *new[side.name])
                converged &= abs(DP_new - side.DP) <= max(1.0, rtol_dp * abs(DP_new))
                updates.append((side, DP_new, s, f))
            if converged:
                break
            for side, DP_new, s, f in updates:
                side.DP, side.dp_s, side.dp_f = DP_new, s, f
            # Early stop (params['stop_if_Qmax_above_Q'], default True): if, with the updated pressure drops, the
            # maximum heat rate is still above the Q found, keep Q (no new root search); the cell states are
            # re-evaluated at Q with the new pressure drops, so that the outputs are consistent with them.
            if self.params.get('stop_if_Qmax_above_Q', True):
                self._compute_Qmax()
                if self.Qmax > Q:
                    self.objective_function(Q)
                    break
        else:
            warnings.warn(f"Distributed pressure drops not converged after {max_outer} outer "
                          f"iterations.", stacklevel=2)

        self._finalize(Q)
        return Q

    # =========================================================================
    # REVERSED INLET TEMPERATURES (2026-12-09)
    # =========================================================================

    # Parameters attached to the hot / cold STREAM, exchanged in the mirror model
    _SWAP_PAIRS = (('A_H', 'A_C'), ('n_ch_H', 'n_ch_C'), ('V_H', 'V_C'), ('H_V_tot', 'C_V_tot'),
                   ('H_DP_ON', 'C_DP_ON'), ('gamma_H', 'gamma_C'), ('A_flow_H', 'A_flow_C'),
                   ('Dh_H', 'Dh_C'))
    # Default inclination of the streams when gamma_H / gamma_C are not given (hex_geometry, BPHE:
    # hot stream downward, cold stream upward)
    _GAMMA_DEFAULT = {'BPHE': (-90.0, 90.0)}
    # Spiral exchangers: inner / outer channel topology, the mirror is not implemented
    _NO_REVERSE = ('SPHE', 'SCHE')

    def _solve_no_exchange(self):
        """Inlet temperatures equal within 1e-2 K: no heat exchanged (Q = 0), outlet states = inlet states
        (no pressure drop computed), charge not computed."""
        self.reversed = False
        self.Q_dot = 0.0
        self.Q.set_Q_dot(0.0)
        self.Qmax = 0.0
        self.epsilon_th = np.nan
        self.DP_h = self.DP_c = 0.0
        self.M_H = self.M_C = self.M_h = self.M_c = np.nan
        self.correlations = {}
        for su, ex in ((self.su_H, self.ex_H), (self.su_C, self.ex_C)):
            ex.reset()
            ex.set_fluid(su.fluid)
            ex.set_p(su.p)
            ex.set_h(su.h)
            ex.set_m_dot(su.m_dot)
        self.H_su, self.C_su, self.H_ex, self.C_ex = self.su_H, self.su_C, self.ex_H, self.ex_C
        self.solved = True
        return 0.0

    def _mirror_parameters(self):
        """Parameters of the mirror model: the stream called H here is the cold stream there."""
        p = dict(self.params)
        htx = self.HTX_Type
        # inclinations: explicit values (the defaults depend on the role of the stream)
        if htx in self._GAMMA_DEFAULT:
            gamma_H_default, gamma_C_default = self._GAMMA_DEFAULT[htx]
            p.setdefault('gamma_H', gamma_H_default)
            p.setdefault('gamma_C', gamma_C_default)
        # stream parameters exchanged
        for key_H, key_C in self._SWAP_PAIRS:
            value_H = p.pop(key_H, None)
            value_C = p.pop(key_C, None)
            if value_C is not None:
                p[key_H] = value_C
            if value_H is not None:
                p[key_C] = value_H
        # side of the stream: STHE shell side, TFHE fin side
        for key in ('shell_side', 'fin_side'):
            if p.get(key) == 'H':
                p[key] = 'C'
            elif p.get(key) == 'C':
                p[key] = 'H'
        # PCHE: R_p = number of hot channel rows / number of cold channel rows
        if htx == 'PCHE' and p.get('R_p'):
            p['R_p'] = 1.0 / p['R_p']
        return p

    @staticmethod
    def _without_two_phase(table):
        """Correlation table of a stream for the mirror model: the '2P' name is a condensation name for a hot
        stream and an evaporation name for a cold one, so it is replaced by the automatic choice."""
        new_table = {}
        for key, name in table.items():
            if key != '2P':
                new_table[key] = name
        return new_table

    def _solve_reversed(self):
        """Inlet temperature of the 'H' stream below that of the 'C' stream: the heat goes from C to H.
        Solved with a mirror model (roles of the two streams exchanged, each stream keeps its geometry and
        its correlations; two-phase correlations: automatic choice), then the results are written back:
        Q_dot < 0 (heat from H to C), ex_H / ex_C on their own streams. The mirror model is kept in
        self.mirror (cell vectors, plots)."""
        htx = self.HTX_Type
        if htx in self._NO_REVERSE:
            raise ValueError(f"{htx}: hot and cold inlet temperatures are reversed (T_su_H = "
                             f"{self.H.T_su:.2f} K < T_su_C = {self.C.T_su:.2f} K); the reversed spiral "
                             "exchanger is not implemented.")
        mirror = HexMB(htx)
        mirror.print_flag = self.print_flag
        mirror.set_parameters(**self._mirror_parameters())

        # inlets exchanged
        for su_mirror, su in ((mirror.su_H, self.su_C), (mirror.su_C, self.su_H)):
            su_mirror.set_fluid(su.fluid)
            su_mirror.set_m_dot(su.m_dot)
            su_mirror.set_h(su.h)
            su_mirror.set_p(su.p)

        # heat transfer: user values per phase kept, correlations without the '2P' name
        H, C = self.H, self.C
        if self.params.get('htc_type') == 'User-Defined':
            mirror.set_htc(htc_type='User-Defined', UD_H_HTC=C.htc_user, UD_C_HTC=H.htc_user)
        else:
            if '2P' in H.htc_corr or '2P' in C.htc_corr:
                warnings.warn("hex_MB: reversed inlet temperatures: automatic choice of the two-phase "
                              "heat transfer correlations.", stacklevel=3)
            mirror.set_htc(htc_type=self.params.get('htc_type', 'Correlation'),
                           Corr_H=self._without_two_phase(C.htc_corr),
                           Corr_C=self._without_two_phase(H.htc_corr))
        # pressure drops: same rule
        DP_type = self.params.get('DP_type')
        if DP_type in ('Correlation_Global', 'Correlation_Disc'):
            mirror.set_DP(DP_type=DP_type, Corr_H=self._without_two_phase(C.dp_corr),
                          Corr_C=self._without_two_phase(H.dp_corr))
        elif DP_type == 'User-Defined':
            mirror.set_DP(DP_type=DP_type, UD_H_DP=C.dp_user, UD_C_DP=H.dp_user)
        else:
            mirror.set_DP(DP_type=None)

        Q_mirror = mirror.solve()

        # results written back on the streams of this model
        self.mirror = mirror
        self.reversed = True
        self.Q_dot = -Q_mirror
        self.Q.set_Q_dot(-Q_mirror)
        self.Qmax = mirror.Qmax
        self.epsilon_th = mirror.epsilon_th
        self.residual = mirror.residual
        self.DP_h, self.DP_c = mirror.DP_c, mirror.DP_h
        # charges (names set by _finalize / _compute_charge, depending on charge_compute)
        for name_H, name_C in (('M_H', 'M_C'), ('M_h', 'M_c'), ('void_fraction_H', 'void_fraction_C')):
            setattr(self, name_H, getattr(mirror, name_C, np.nan))
            setattr(self, name_C, getattr(mirror, name_H, np.nan))
        self.correlations = {}
        for key, name in mirror.correlations.items():
            if key.startswith('hot'):
                new_key = 'cold' + key[len('hot'):]
            elif key.startswith('cold'):
                new_key = 'hot' + key[len('cold'):]
            else:
                new_key = key
            self.correlations[new_key] = name
        for ex, ex_mirror in ((self.ex_H, mirror.ex_C), (self.ex_C, mirror.ex_H)):
            ex.reset()
            ex.set_fluid(ex_mirror.fluid)
            ex.set_p(ex_mirror.p)
            ex.set_h(ex_mirror.h)
            ex.set_m_dot(ex_mirror.m_dot)
        self.H_su, self.C_su, self.H_ex, self.C_ex = self.su_H, self.su_C, self.ex_H, self.ex_C
        self.solved = True
        return self.Q_dot

    def _solve_heat_rate(self, Q_guess=None):
        """Find Q such that sum(w) = 1, within ]0, Qmax[."""
        Qmax = self.Qmax
        rtol = self.params.get('Q_rtol', 1e-6)
        # Residual values are cached within one solve: brentq re-evaluates the
        # bracket ends, which were just computed to check the bracket.
        self._f_cache = {}

        def f(Q):
            if Q not in self._f_cache:
                self._f_cache[Q] = self.objective_function(Q)
            return self._f_cache[Q]
        self._f = f
        Q_hi = Qmax * (1.0 - 1e-5)
        
        # Warm start: narrow bracket around the previous solution
        if Q_guess is not None and Q_guess < Q_hi:
            a, b = 0.98 * Q_guess, min(1.02 * Q_guess, Q_hi)
            fa, fb = f(a), f(b)
            if fa > 0 > fb:
                return self._brent(a, b, rtol)

        f_hi = f(Q_hi)
        if f_hi >= 0.0:
            # The exchanger is large enough to reach the pinch-limited heat rate
            self.pinched = True
            if self._last_Q != Q_hi:
                self.objective_function(Q_hi)
            return Q_hi

        self.pinched = False
        for frac in (1e-2, 1e-4, 1e-6):
            Q_lo = frac * Qmax
            if f(Q_lo) > 0.0:
                return self._brent(Q_lo, Q_hi, rtol)
        raise RuntimeError("No heat rate found with sum(w) < 1, even at 1e-6*Qmax: "
                           "check the geometry and the heat transfer coefficients.")

    def _brent(self, a, b, rtol):
        Q, self.results = brentq(self._f, a, b, xtol=1e-9 * b, rtol=rtol, full_output=True)
        # leave the stored cell data at the solution (re-evaluate only if needed)
        res = self._f_cache[Q] if self._last_Q == Q else self.objective_function(Q)
        if not abs(res) < 1e-3:
            warnings.warn(f"Residual 1-sum(w) = {res:.3g} at the root found (Q = {Q:.6g} W): "
                          "the residual function is discontinuous there.", stacklevel=3)
        return Q

    def _finalize(self, Q):
        H, C = self.H, self.C
        self.Q_dot = Q
        self.Q.set_Q_dot(Q)
        self.epsilon_th = Q / self.Qmax
        self.residual = 1.0 - float(np.sum(self.w))
        self.DP_h = float(self.pvec_h[-1] - self.pvec_h[0])
        self.DP_c = float(self.pvec_c[0] - self.pvec_c[-1])
        self.p_ho, self.p_co = self.pvec_h[0], self.pvec_c[-1]
        if not hasattr(self, 'DPvec_h') or self.params.get('DP_type') != "Correlation_Disc":
            self.DPvec_h = np.abs(np.diff(self.pvec_h))
            self.DPvec_c = np.abs(np.diff(self.pvec_c))
        self.Avec_h = self.w * self.A_h
        self.Avec_c = self.w * self.A_c
        
        if self.params.get('charge_compute', True):
            self._compute_charge()
        else:
            self.M_H = self.M_C = self.M_h = self.M_c = np.nan
            self.void_fraction_H = self.void_fraction_C = np.nan

        self.ex_H.reset()
        self.ex_H.set_fluid(self.su_H.fluid)         # name as in the connector ('INCOMP::...' kept)
        self.ex_H.set_p(self.pvec_h[0])
        self.ex_H.set_h(self.hvec_h[0])
        self.ex_H.set_m_dot(H.m_dot)
        self.ex_C.reset()
        self.ex_C.set_fluid(self.su_C.fluid)
        self.ex_C.set_p(self.pvec_c[-1])
        self.ex_C.set_h(self.hvec_c[-1])
        self.ex_C.set_m_dot(C.m_dot)
        self.H_su, self.C_su, self.H_ex, self.C_ex = self.su_H, self.su_C, self.ex_H, self.ex_C
        self.solved = True

    # def _compute_charge(self):
    #     """Fluid mass in every cell: cell volume times the mean of the boundary
    #     densities (void-fraction model in two-phase)."""
    #     model = self.params.get('void_fraction_model', 'Zivi')
    #     frac = self.w / np.sum(self.w)
    #     for side in (self.H, self.C):
    #         n = len(side.hvec)
    #         D, eps = np.empty(n), np.full(n, -1.0)
    #         for i in range(n):
    #             AS = self._state(side, side.hvec[i], side.pvec[i])
    #             x = side.x[i] if side.two_phase_possible else np.nan
    #             if side.two_phase_possible and 0.0 < x < 1.0:
    #                 side.AS_sat.update(CP.PQ_INPUTS, side.pvec[i], 0)
    #                 rho_l = side.AS_sat.rhomass()
    #                 side.AS_sat.update(CP.PQ_INPUTS, side.pvec[i], 1)
    #                 rho_v = side.AS_sat.rhomass()
    #                 if model in DENSITY_ONLY_VOID_FRACTION:
    #                     # only densities needed: no transport property (e.g. R1233zd(E)
    #                     # has no viscosity model) and no extra AbstractState
    #                     eps[i] = DENSITY_ONLY_VOID_FRACTION[model](rho_l, rho_v, x)
    #                 else:
    #                     A_cross = np.pi * side.geom['D'] ** 2 / 4    # so that m_dot/A_cross = G
    #                     eps[i] = compute_void_fraction(AS, side.geom, side.G * A_cross,
    #                                                    void_fraction_model=model)
    #                 D[i] = compute_two_phase_density(x=x, rho_l=rho_l, rho_g=rho_v, alpha=eps[i])
    #             else:
    #                 D[i] = AS.rhomass()
    #         side.Dvec, side.eps_void = D, eps
    #         side.Vvec = side.V * frac
    #         side.Mvec = side.Vvec * 0.5 * (D[1:] + D[:-1])
    #     H, C = self.H, self.C
    #     self.Dvec_h, self.Dvec_c = H.Dvec, C.Dvec
    #     self.eps_void_h, self.eps_void_c = H.eps_void, C.eps_void
    #     self.Vvec_h, self.Vvec_c = H.Vvec, C.Vvec
    #     self.Mvec_h, self.Mvec_c = H.Mvec, C.Mvec
    #     self.M_h, self.M_c = float(np.sum(H.Mvec)), float(np.sum(C.Mvec))

    def _compute_charge(self, n_gauss=8):
        """Fluid mass in every cell [kg].

        Single-phase cell: cell volume times the mean of the boundary densities.
        Two-phase cell: the in-situ density alpha*rho_v + (1-alpha)*rho_l is averaged
        over the cell with Gauss-Legendre points, the quality varying linearly along
        the cell. The void fraction is strongly non-linear in x, so the mean of the
        two boundary densities would be far off (alpha ~ 0.5 for a full condensation cell)."""

        void_fraction_model = self.params.get('void_fraction_model', 'Homogeneous')
        frac = self.w / np.sum(self.w)  # Length (and volume) fraction of each cell
        s_g, w_g = np.polynomial.legendre.leggauss(n_gauss) # Gives the Gauss-Legendre points and weights on [-1, 1]
        s_g, w_g = 0.5 * (s_g + 1.0), 0.5 * w_g   # Gauss points and weights on [0, 1]

        for side in (self.H, self.C):
            side.rhovec = np.array([self._state(side, h, p).rhomass() for h, p in zip(side.hvec, side.pvec)])  # Densities at each boundaries
            rho_cell = 0.5 * (side.rhovec[1:] + side.rhovec[:-1])     # Mean density of each cell [kg/m^3] = first estimate
            side.void_fraction = np.full(self.n_cells, np.nan)        # Mean void fraction of each two-phase cell [-] (initialized to Nan)

            for k in np.where(side.phases == 'two-phase')[0]:  # For each cell flagged 'two-phase'
                x_a, x_b = np.clip(side.x[k:k + 2], 0.0, 1.0)  # The boudaries qualities x_a and x_b are clipped to [0, 1] for safety
                p_a, p_b = side.pvec[k:k + 2]    # = boundary pressures (taken)
                alpha, rho = np.empty(n_gauss), np.empty(n_gauss)
                for j, s in enumerate(s_g):
                    p, x = p_a + s * (p_b - p_a), x_a + s * (x_b - x_a)   # At each Gauss point s, p and x are interpolated linearly between the boundaries. 
                    # Asuumes that x varies linearly with Q
                    side.AS_sat.update(CP.PQ_INPUTS, p, x)
                    # Compute the void-fraction of the cell:
                    try:
                        alpha[j] = compute_void_fraction(side.AS_sat, side.geom, side.m_dot,
                                                         void_fraction_model=void_fraction_model)
                    except Exception as e:
                        raise RuntimeError(f"{side.label} side, cell {k}, void fraction '{void_fraction_model}' "
                                           f"(x = {x:.3f}, p = {p:.0f} Pa): {type(e).__name__}: {e}") from e
                    side.AS_sat.update(CP.PQ_INPUTS, p, 0)
                    rho_l = side.AS_sat.rhomass()
                    side.AS_sat.update(CP.PQ_INPUTS, p, 1)
                    rho_v = side.AS_sat.rhomass()
                    # Compute the density of the cell
                    rho[j] = compute_two_phase_density(x=x, rho_l=rho_l, rho_g=rho_v, alpha=alpha[j])
                side.void_fraction[k] = np.dot(w_g, alpha)
                rho_cell[k] = np.dot(w_g, rho)

            side.Vvec = side.V * frac
            side.charge_vec = side.Vvec * rho_cell  # Mass of fluid in each cell [kg]

        H, C = self.H, self.C
        self.M_H = float(np.sum(H.charge_vec))
        self.M_C = float(np.sum(C.charge_vec))
        # Volume-weighted mean void fraction of the two-phase zone (nan if there is none)
        for side, name in ((H, 'void_fraction_H'), (C, 'void_fraction_C')):
            tp = ~np.isnan(side.void_fraction)
            setattr(self, name, float(np.average(side.void_fraction[tp], weights=side.Vvec[tp])) if tp.any() else np.nan)


    # =========================================================================
    # PLOTS AND PRINTS
    # =========================================================================

    def plot_objective_function(self, N=100):
        """Plot 1 - sum(w) against Q (then restore the solved state)."""
        Q = np.linspace(1e-3 * self.Qmax, self.Qmax * (1 - 1e-5), N)
        r = np.array([self.objective_function(q) for q in Q])
        fig, ax = plt.subplots()
        ax.plot(Q, r)
        ax.axhline(0, color='k', lw=0.8)
        ax.set_xlabel('Q [W]')
        ax.set_ylabel('1 - sum(w) [-]')
        ax.grid(True)
        if getattr(self, 'solved', False):
            self.objective_function(self.Q_dot)

    def plot_ph_pair(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for side, hvec, pvec in (('H', self.hvec_h, self.pvec_h), ('C', self.hvec_c, self.pvec_c)):
                fluid = self.H.fluid if side == 'H' else self.C.fluid
                diagram = PropertyPlot(fluid, "PH", unit_system="EUR")
                plt.plot(0.001 * np.asarray(hvec), np.asarray(pvec) * 1e-5, 's-')
                diagram.calc_isolines()
                diagram.title(f"{'Hot' if side == 'H' else 'Cold'} side P-h diagram. Fluid: {fluid}")
                diagram.show()

    def plot_Ts_pair(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for side, svec, Tvec in (('H', self.svec_h, self.Tvec_h), ('C', self.svec_c, self.Tvec_c)):
                fluid = self.H.fluid if side == 'H' else self.C.fluid
                diagram = PropertyPlot(fluid, "TS", unit_system="EUR")
                plt.plot(0.001 * svec, Tvec - 273.15, 's-')
                diagram.calc_isolines()
                diagram.title(f"{'Hot' if side == 'H' else 'Cold'} side T-s diagram. Fluid: {fluid}")
                diagram.show()

    def plot_cells(self, fName='', dpi=400):
        plt.figure(figsize=(4, 3))
        plt.plot(self.hnorm_h, self.Tvec_h, 'rs-')
        plt.plot(self.hnorm_c, self.Tvec_c, 'bs-')
        plt.xlim(0, 1)
        plt.ylabel('T [K]')
        plt.xlabel(r'$\hat h$ [-]')
        plt.grid(True)
        plt.tight_layout(pad=0.2)
        if fName != '':
            plt.savefig(fName, dpi=dpi)
        plt.show()   

    def w_cum(self):
        """Cumulative area fraction at the cell nodes (n_cells + 1 values, from 0), normalised to end at 1:
        same length as Tvec_h / Tvec_c. (self.w_cumsum has one value per cell, without the leading 0.)"""
        w = np.asarray(self.w, float)
        return np.concatenate([[0.0], np.cumsum(w)]) / np.sum(w)

    def plot_cells_geom(self, fName='', dpi=400):
        self.w_cum_vec = self.w_cum()
        plt.figure(figsize=(4, 3))
        plt.plot(self.w_cum_vec, self.Tvec_h, 'rs-')
        plt.plot(self.w_cum_vec, self.Tvec_c, 'bs-')
        plt.xlim(0, 1)
        plt.ylabel('T [K]')
        plt.xlabel(r'$\hat h$ [-]')
        plt.grid(True)
        plt.tight_layout(pad=0.2)
        if fName != '':
            plt.savefig(fName, dpi=dpi)
        plt.show()

    def print_states_connectors(self):
        print("=== Heat Exchanger States ===")
        for name in ('su_C', 'su_H', 'ex_C', 'ex_H'):
            c = getattr(self, name)
            print(f"  - {name}: fluid={c.fluid}, T={c.T}, p={c.p}, m_dot={c.m_dot}")
        print("======================")