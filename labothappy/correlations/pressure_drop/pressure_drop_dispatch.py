"""
Pressure drop of one side of a heat exchanger, term by term (2026-11-29):
  friction  (T1 + T2 + T6 + T10 + T11)  pressure_drop/friction/ (per-type dispatchers and banks), routed here
  momentum  (T8 single phase, T9 two phase)  pressure_drop/momentum.py, distributed along the flow
  gravity   (T7)  pressure_drop/gravity.py, distributed along the flow (elevation dz of the cell, from the model)
  ports     (T4, localized at the ends)  pressure_drop/local_losses/ports.py, added by the model
cell_pressure_drop gives the distributed terms of one cell.
"""
from labothappy.correlations.pressure_drop.momentum import pressure_drop_pipe_momentum
from labothappy.correlations.pressure_drop.gravity import gravity_pressure_drop
from labothappy.correlations.pressure_drop.friction.BPHE_DP import BPHE_DP
from labothappy.correlations.pressure_drop.friction.STHE_DP import STHE_DP
from labothappy.correlations.pressure_drop.friction.pipe_DP import pipe_DP
from labothappy.correlations.pressure_drop.friction.TFHE_DP import TFHE_DP
from labothappy.correlations.pressure_drop.friction.curved_pipe_DP import curved_pipe_DP
from labothappy.correlations.pressure_drop.friction.SPHE_DP import SPHE_DP
from labothappy.correlations.pressure_drop.friction.PCHE_DP import PCHE_DP
from labothappy.correlations.pressure_drop.friction.bare_tube_bank_DP import (
    bare_tube_bank_DP, select_bare_tube_bank_DP)

_VALID_STATES = ('SP', 'EVAP', 'COND')
_VALID_SIDES = ('shell', 'tube')
_CURVED_PIPE_TYPES = ('SCHE', 'SPCE', 'HCHE')       # spiral channel / helical coil: curved pipes

# Values of geom['finned'] that mean "no fins" (bare tubes)
_NOT_FINNED = (0, False, '0', 'no', 'No', 'False', 'false')


def _is_bare_tube_bank(htx, side, geom):
    """True for the outer side of a TFHE whose tubes have no fins (geom['finned'] = 0 / False):
    bank of bare tubes in crossflow, routed to bare_tube_bank_DP (2026-11-27)."""
    return htx in ('TFHE', 'Tube&Fins') and side == 'fin' and geom.get('finned', 1) in _NOT_FINNED


def pressure_drop(AS, geom, cond, correlation):
    """FRICTIONAL pressure drop [Pa] of one side at the state of one cell, over the FULL flow length of the
    side (cell_pressure_drop scales it to the cell). Momentum: cell_pressure_drop; ports: local_losses/ports.py.

    cond is a dictionary built by the model (_cond_dict): it holds G, phase and flow_state, and every
    field of CellConditions by name; for a single-phase pressure drop it also holds mu, D / rho (density).

    The flow state of the pressure drop is cond['flow_state'] ('SP', 'EVAP', 'COND'), except for
    a 'vapor-wet' cell: its bulk is superheated vapour, so its friction is single phase ('SP').
    `correlation` is a name for the current flow state, None / 'auto', or a dict
    {'SP': name, 'EVAP': name, 'COND': name}.

    BPHE : plate correlations (BPHE_DP).
    STHE : cond['side'] (or geom['side']) = 'shell' (SP, EVAP, COND: STHE_DP) or 'tube' (pipe_DP).
    TFHE : cond['side'] (or geom['side']) = 'fin' (gas side: Pismennyi bank pressure drop,
           TFHE_DP) or 'tube' (pipe_DP). geom['finned'] = 0 / False: outer side = bank of BARE
           tubes (bare_tube_bank_DP: SP 'Zukauskas', EVAP / COND 'Ishihara').
    PCHE : PCHE_DP (SP zigzag: 'Lee_Jiang', auto for geom['type_channel'] = 'Zigzag'; otherwise pipe_DP
           names on the equivalent tube: geom Dh / D_t_i, L, K; cond G of ONE channel); no port losses.
    SPHE : SPHE_DP (spiral plate: SP 'Picon_Nunez', 'Curved_rect_duct', 'Rect_duct', 'Sigalotti', 'Ito';
           two phase: curved pipe correlations on D_h and the cell R_curv).
    SCHE (SPCE), HCHE : curved_pipe_DP (curved pipes: SP 'Sigalotti', 'Ito'; EVAP 'Cioncolini', 'Ruffell';
           COND 'Fsadni', 'Cioncolini', 'Ruffell'; or pipe names on the straight equivalent tube)."""
    htx = geom.get('HTX_Type')

    if htx in ('BPHE', 'STHE', 'PCHE', 'TFHE', 'SPHE') + _CURVED_PIPE_TYPES:
        state = 'SP' if cond.get('phase') == 'vapor-wet' else cond.get('flow_state')
        if state not in _VALID_STATES:
            raise ValueError(f"Pressure drop: flow state {state!r}, expected one of {_VALID_STATES}.")
        choices = correlation if isinstance(correlation, dict) else {state: correlation}

        if htx == 'BPHE':
            return float(BPHE_DP(AS, geom, cond, state, choices))

        if htx == 'PCHE':      # PCHE dispatcher: zigzag 'Lee_Jiang', else pipe_DP on the equivalent tube
            return float(PCHE_DP(AS, geom, cond, state, choices))

        if htx == 'SPHE':      # spiral plate: rectangular curved channel (G of one channel, R_curv of the cell)
            return float(SPHE_DP(AS, geom, cond, state, choices))

        if htx in _CURVED_PIPE_TYPES:      # curved pipe on the equivalent tube D = D_h (R_curv of the cell)
            return float(curved_pipe_DP(AS, geom, cond, state, choices))

        if htx == 'TFHE':      # cond['side'] / geom['side'] = 'fin' or 'tube'
            if _is_bare_tube_bank(htx, cond.get('side', geom.get('side')), geom):
                return float(bare_tube_bank_DP(AS, geom, cond, state, choices))   # finned = 0
            return float(TFHE_DP(AS, geom, cond, state, choices))

        side = cond.get('side', geom.get('side'))
        if side == 'shell':
            return float(STHE_DP(AS, geom, cond, state, choices))
        if side == 'tube':
            return float(pipe_DP(AS, geom, cond, state, choices))
        raise ValueError(f"STHE: cond['side'] (or geom['side']) = {side!r}: expected one of {_VALID_SIDES}.")

    raise NotImplementedError(f"pressure_drop: heat exchanger type {htx!r} is not handled yet by the "
                              "three-level scheme ('BPHE', 'STHE', 'PCHE', 'TFHE', 'SPHE', 'SCHE', 'HCHE').")


# =============================================================================
# DISTRIBUTED TERMS OF ONE CELL: FRICTION + MOMENTUM + GRAVITY
# =============================================================================

def cell_pressure_drop(AS, geom, cond, correlation, frac, h_in, h_out, dz=0.0, void_fraction_model='Homogeneous'):
    """Distributed pressure drop terms [Pa] of ONE cell of one side:
        {'friction': frac x pressure_drop(AS, geom, cond, correlation),
         'momentum': momentum term between the cell inlet and outlet,
         'gravity':  g rho_m dz}
    frac : length fraction of the cell [-]. dz : elevation change of the cell [m] (> 0 upward), computed by the
    model (hex_MB: geom['dz'] of hex_geometry x frac). h_in / h_out : enthalpies [J/kg] at the cell inlet / outlet IN THE FLOW
    DIRECTION (given separately: the model's cond['h_in'] / cond['h_out'] follow the enthalpy order, not
    the flow); cond['p'] : mean pressure of the cell (both ends evaluated at it).
    void_fraction_model : void fraction of the two-phase momentum flux and in-situ density (default 'Homogeneous').
    Mass flux of the momentum term: see _momentum_mass_flux. The trial choice of the correlation
    (choose_dp_correlation) uses the friction only: the momentum term is the same for every candidate."""
    friction = frac * pressure_drop(AS, geom, cond, correlation)
    G, factor = _momentum_mass_flux(geom, cond)
    momentum = factor * pressure_drop_pipe_momentum(AS, G, h_in, h_out, cond['p'], void_fraction_model, geom)
    gravity = gravity_pressure_drop(AS, h_in, h_out, cond['p'], dz, void_fraction_model, geom, G)
    return {'friction': friction, 'momentum': momentum, 'gravity': gravity}


def _momentum_mass_flux(geom, cond):
    """(G [kg/m2/s], factor [-]) of the momentum term of one side. G = cond['G'] = m_dot / A_flow of the side
    (hex_geometry: one channel / tube; STHE shell = Kern crossflow area; TFHE outer side = minimum free flow
    area of the bank). TFHE outer side: Kays & London form for tube banks (Shah & Sekulic 2023 Eq. 4.431;
    Wang & Chi 2000 Eq. 17): dP = G_c^2 (1 + sigma^2)/2 (1/rho_o - 1/rho_i), sigma = A_min / A_face
    (geom['A_min'], geom['A_face'] from hex_geometry); factor 1 otherwise."""
    htx, side = geom.get('HTX_Type'), cond.get('side', geom.get('side'))
    if htx in ('TFHE', 'Tube&Fins') and side == 'fin':
        return cond['G'], 0.5 * (1.0 + (geom['A_min'] / geom['A_face'])**2)
    return cond['G'], 1.0


# =============================================================================
# NAME OF THE AUTOMATIC CHOICE (used by hex_MB to fix one correlation per phase)
# =============================================================================

def auto_dp_correlation(AS, geom, cond):
    """Name of the correlation that pressure_drop(AS, geom, cond, None) would choose for the state
    in cond, WITHOUT computing the pressure drop.

    Purpose: the model (hex_MB) calls it once per side and per phase, at a representative state of
    the phase, and then gives this name explicitly to every cell of the phase. The automatic rules
    (select_* functions of each dispatcher) are not duplicated: they are called here.

    Arguments
    ---------
    AS   : CoolProp AbstractState set at the state of cond (h, p)
    geom : geometry dictionary of the side (as for pressure_drop)
    cond : condition dictionary (as for pressure_drop): flow_state 'SP', 'EVAP' or 'COND' and phase
           ('vapor-wet' cells use the single-phase pressure drop, as in pressure_drop)

    Returns
    -------
    str : name of the correlation, valid as an explicit choice for pressure_drop.
    """
    # Selection functions of the dispatchers (imported here to keep this helper self-contained)
    from labothappy.correlations.pressure_drop.friction.BPHE_DP import (
        select_plate_DP, select_plate_evaporation_DP, select_plate_condensation_DP)
    from labothappy.correlations.pressure_drop.friction.STHE_DP import select_shell_DP
    from labothappy.correlations.pressure_drop.friction.pipe_DP import (
        select_pipe_DP, select_pipe_two_phase_DP)
    from labothappy.correlations.pressure_drop.friction.PCHE_DP import select_PCHE_DP

    htx = geom.get('HTX_Type')
    # Same flow state as pressure_drop: a 'vapor-wet' cell has a single-phase pressure drop
    if cond.get('phase') == 'vapor-wet':
        state = 'SP'
    else:
        state = cond.get('flow_state')
    if state not in _VALID_STATES:
        raise ValueError(f"Pressure drop: flow state {state!r}, expected one of {_VALID_STATES}.")
    side = cond.get('side', geom.get('side'))

    if htx == 'BPHE':
        if state == 'SP':
            return select_plate_DP(geom, cond)
        if state == 'EVAP':
            return select_plate_evaporation_DP(geom, cond)
        return select_plate_condensation_DP(geom, cond)

    if htx == 'STHE':
        if side == 'tube':
            if state == 'SP':
                return select_pipe_DP(AS, geom, cond)
            return select_pipe_two_phase_DP(AS, geom, cond)
        if state == 'SP':
            return select_shell_DP(geom, cond)
        return 'Ishihara'                               # STHE_two_phase_DP automatic choice

    if htx == 'TFHE':
        if side == 'tube':
            if state == 'SP':
                return select_pipe_DP(AS, geom, cond)
            return select_pipe_two_phase_DP(AS, geom, cond)
        if _is_bare_tube_bank(htx, side, geom):
            return select_bare_tube_bank_DP(geom, cond, state)
        return 'Pismennyi'                              # TFHE_fin_DP automatic choice

    if htx == 'PCHE':
        if state == 'SP':
            name = select_PCHE_DP(geom, cond)
            if name is None:                            # straight channel: pipe rule
                name = select_pipe_DP(AS, geom, cond)
            return name
        return select_pipe_two_phase_DP(AS, geom, cond)

    if htx == 'SPHE':
        if state == 'SP':
            return 'Picon_Nunez'                        # SPHE_DP automatic choice
        return select_pipe_two_phase_DP(AS, geom, cond)

    if htx in _CURVED_PIPE_TYPES:
        if state == 'SP':
            return 'Sigalotti'                          # curved_pipe_DP automatic choice
        return select_pipe_two_phase_DP(AS, geom, cond)

    raise NotImplementedError(f"auto_dp_correlation: heat exchanger type {htx!r} is not handled.")


def _dp_case_tables(htx, side, state, curved=False, bare=False):
    """Registry tables of the pressure drop correlations of a case, in priority order, as
    (dispatcher module, table {name: function}).
    htx: HTX_Type; side: 'shell' / 'tube' (STHE), 'fin' / 'tube' (TFHE), None otherwise;
    state: 'SP', 'EVAP', 'COND' (a 'vapor-wet' cell is 'SP'); curved: not used (same
    signature as _htc_case_tables)."""
    from labothappy.correlations.pressure_drop.friction import BPHE_DP as BPHE_DP_module
    from labothappy.correlations.pressure_drop.friction import STHE_DP, pipe_DP, PCHE_DP, TFHE_DP
    from labothappy.correlations.pressure_drop.friction import curved_pipe_DP, SPHE_DP
    from labothappy.correlations.pressure_drop.friction import bare_tube_bank_DP as bare_bank

    pipe_tables = {'SP': pipe_DP._PIPE_SP_DP, 'EVAP': pipe_DP._PIPE_EVAP_DP,
                   'COND': pipe_DP._PIPE_COND_DP}

    if htx == 'BPHE':
        return [(BPHE_DP_module, {'SP': BPHE_DP_module._BPHE_SP_DP,
                                  'EVAP': BPHE_DP_module._BPHE_EVAP_DP,
                                  'COND': BPHE_DP_module._BPHE_COND_DP}[state])]
    if htx in ('STHE', 'TFHE') and side == 'tube':
        return [(pipe_DP, pipe_tables[state])]
    if htx == 'STHE' and state == 'SP':
        return [(STHE_DP, STHE_DP._STHE_SP_DP)]
    if htx == 'STHE':
        return [(STHE_DP, STHE_DP._STHE_2P_DP)]
    if htx == 'TFHE' and bare:          # outer side of a TFHE without fins (bare tube bank)
        return [(bare_bank, bare_bank._TABLES[state])]
    if htx == 'TFHE':
        return [(TFHE_DP, TFHE_DP._TFHE_FIN_DP)]
    if htx == 'PCHE' and state == 'SP':
        return [(PCHE_DP, PCHE_DP._PCHE_SP_DP), (pipe_DP, pipe_tables['SP'])]
    if htx == 'PCHE':
        return [(PCHE_DP, PCHE_DP._PCHE_2P_DP), (pipe_DP, pipe_tables[state])]
    if htx == 'SPHE' and state == 'SP':
        return [(SPHE_DP, SPHE_DP._SPHE_SP), (curved_pipe_DP, curved_pipe_DP._CURVED['SP'])]
    if htx in ('SPHE',) + _CURVED_PIPE_TYPES and state != 'SP':
        return [(curved_pipe_DP, curved_pipe_DP._CURVED[state]), (pipe_DP, pipe_tables[state])]
    if htx in _CURVED_PIPE_TYPES:
        return [(curved_pipe_DP, curved_pipe_DP._CURVED['SP'])]
    raise NotImplementedError(f"dp_candidates: heat exchanger type {htx!r} is not handled.")


def dp_candidates(AS, geom, cond):
    """Names of every registered pressure drop correlation usable for the case of cond
    (heat exchanger type, side, flow state; a 'vapor-wet' cell is single phase), in priority
    order: the rule-based automatic choice (auto_dp_correlation) first, then the others in the
    order of the registry tables. A function registered under several names appears once."""
    htx = geom.get('HTX_Type')
    if cond.get('phase') == 'vapor-wet':
        state = 'SP'
    else:
        state = cond.get('flow_state')
    side = cond.get('side', geom.get('side'))
    bare = _is_bare_tube_bank(htx, side, geom)
    tables = [table for _, table in _dp_case_tables(htx, side, state, bare=bare)]

    # Rule-based choice first, then the registry order, each function once
    names = [auto_dp_correlation(AS, geom, cond)]
    functions = []
    for table in tables:
        for name, function in table.items():
            if name in names or function in functions:
                continue
            names.append(name)
            functions.append(function)
    return names


def choose_dp_correlation(AS, geom, cond):
    """Automatic choice of the pressure drop correlation for the state of cond, by TRYING every
    registered candidate (dp_candidates) at this state: first the correlations whose parameters
    are all given, then the ones inside their validity range, then the ones established for the
    fluid (relaxed in the reverse order; see correlation_warnings.choose_by_trial).

    Arguments: as pressure_drop (AS set at the state of cond).
    Returns: name of the correlation (a valid explicit choice for pressure_drop).
    Raises ValueError if no candidate can be computed at this state."""
    import CoolProp.CoolProp as CP
    from labothappy.correlations.convection.correlation_warnings import choose_by_trial

    # The correlations may move AS (saturation properties): it is set back before every trial
    h, p = AS.hmass(), AS.p()

    def evaluate(name):
        AS.update(CP.HmassP_INPUTS, h, p)
        return pressure_drop(AS, geom, cond, name)

    side = cond.get('side', geom.get('side', ''))
    label = f"{geom.get('HTX_Type')} {side} {cond.get('flow_state')} DP"
    names = dp_candidates(AS, geom, cond)
    chosen, rejected = choose_by_trial(names, evaluate, label)
    AS.update(CP.HmassP_INPUTS, h, p)
    if chosen is None:
        raise ValueError(f"{label}: no candidate correlation can be computed ({rejected}).")
    return chosen


# Keys that only route the call (type, side, state): not tested by the required-parameter search
_ROUTING_KEYS = ('HTX_Type', 'side', 'flow_state', 'phase')


def dp_required_parameters(AS, geom, cond, correlation=None):
    """Parameters needed by a pressure drop correlation at the state of cond.

    Each key of geom and cond is removed in turn and the correlation is evaluated again
    (see correlation_warnings.parameters_by_removal): a key whose removal makes the evaluation
    fail, or makes the correlation assume a value, is required; a key whose removal only
    changes the value is optional. Routing keys (_ROUTING_KEYS) are not tested.

    Arguments
    ---------
    AS          : CoolProp AbstractState set at the state of cond (h, p)
    geom, cond  : as for pressure_drop
    correlation : name of the correlation (or dict {state: name}); None or 'auto' = the
                  automatic choice (choose_dp_correlation)

    Returns
    -------
    dict {'correlation': name,
          'geom': {'required': [...], 'optional': [...]},
          'cond': {'required': [...], 'optional': [...]}}
    """
    import CoolProp.CoolProp as CP
    from labothappy.correlations.convection.correlation_warnings import parameters_by_removal

    if correlation is None or correlation == 'auto':
        correlation = choose_dp_correlation(AS, geom, cond)

    # The correlations may move AS (saturation properties): it is set back before every trial
    h, p = AS.hmass(), AS.p()

    def evaluate(trial_geom, trial_cond):
        AS.update(CP.HmassP_INPUTS, h, p)
        return pressure_drop(AS, trial_geom, trial_cond, correlation)

    try:
        result = parameters_by_removal(geom, cond, evaluate, skip=_ROUTING_KEYS)
    finally:
        AS.update(CP.HmassP_INPUTS, h, p)
    result['correlation'] = correlation
    return result

def dp_correlation_parameters(htx, side, state, name=None, curved=False, bare=False):
    """Model parameters that a pressure drop correlation needs IN ADDITION to the parameters of the
    geometry (tables _REQUIRED_PARAMETERS of the dispatchers of each type), for one case.

    Arguments
    ---------
    htx    : HTX_Type ('BPHE', 'STHE', 'TFHE', 'PCHE', 'SPHE', 'SCHE', 'HCHE')
    side   : 'shell' / 'tube' (STHE), 'fin' / 'tube' (TFHE), None for the other types
    state  : 'SP', 'EVAP' or 'COND'
    name   : correlation name; None or 'auto' = automatic choice: the parameters of the
             registered correlation of the case that needs the FEWEST are returned (with the
             trial choice, the solve can always fall back on it)
    curved : True if the channel has a radius of curvature (PCHE two phase: curved pipe tables)
    bare   : True for the outer side of a TFHE without fins (geom['finned'] = 0): bare tube bank

    Returns
    -------
    tuple of parameter names. A name that is not registered for the case returns () (the
    dispatcher raises the error at the first evaluation).
    """
    tables = _dp_case_tables(htx, side, state, curved, bare)
    if name is None or name == 'auto':
        fewest = None
        for module, table in tables:
            for registered in table:
                needed = module.required_parameters(registered)
                if fewest is None or len(needed) < len(fewest):
                    fewest = needed
        return tuple(fewest or ())
    for module, table in tables:
        if name in table:
            return tuple(module.required_parameters(name))
    return ()
