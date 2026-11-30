import CoolProp.CoolProp as CP

from labothappy.correlations.void_fraction.void_fraction import compute_void_fraction

EPS = 1e-12


def pressure_drop_pipe_momentum(AS, G, h_in, h_out, p, void_fraction_model=None, geom=None,
                                p_out=None):
    """
    Compute acceleration (momentum) pressure drop between inlet and outlet of a cell.

    Valid in single-phase and two-phase flow. In two-phase flow, uses the separated
    flow model with selectable void fraction model.

    Formula (SOURCE: ACHP methodology)
    ---------------------------------
    ΔP_A = G² · [M(h_out, p_out) - M(h_in, p)]      (p_out = p when not given)

    where M is the momentum flux per unit G² [m³/kg] (= 1/ρ', momentum density):
        single phase      : M = 1/ρ(h, p)
        two-phase, slip   : M = x²·v_v/α + (1-x)²·v_l/(1-α)
        two-phase, homog. : M = x·v_v + (1-x)·v_l = 1/ρ_hom
        α = void fraction (depends on void fraction model)
        G = m_dot / A_cross (mass velocity)

    Parameters
    ----------
    AS : CoolProp.AbstractState
        Fluid state object. Its state, if any, is restored on return.
    G : float
        Mass flux [kg/m²s]
    h_in : float
        Specific enthalpy at inlet [J/kg]
    h_out : float
        Specific enthalpy at outlet [J/kg]
    p : float
        Pressure at which inlet and outlet are evaluated (mean pressure of the cell) [Pa].
        If p_out is given, p is the inlet pressure only.
    void_fraction_model : str, optional
        Void fraction model: None/'Homogeneous' (default), or any model supported by
        compute_void_fraction (e.g. 'Zivi')
    geom : dict, optional
        Geometry, needed only by void fraction models that depend on the flow
        (void_fraction.NEEDS_FLOW)
    p_out : float, optional
        Outlet pressure [Pa]. Default None: the outlet is evaluated at p (hex_MB cells).
        Give it for an adiabatic pipe (h_in = h_out), where the acceleration comes only
        from the pressure change (flashing, gas expansion): the outlet is then evaluated
        at (h_out, p_out). The caller iterates on p_out (e.g. component/pipe/straight_pipe).

    Returns
    -------
    dP_acceleration : float
        Acceleration pressure drop [Pa]

    Notes
    -----
    - Positive when the fluid expands (quality or specific volume increases, flow accelerates)
    - Negative when the fluid contracts (condensation, flow decelerates)
    - M is continuous at phase boundaries: M → 1/ρ_l,sat for x → 0, M → 1/ρ_v,sat for x → 1
    - Without p_out, inlet and outlet are both evaluated at p: the effect of the pressure
      change on density within the cell is neglected (small for fine discretisation)
    - With slip (α < α_hom), M is lower than in the homogeneous model, so ΔP_A is lower
    - This term IS the density-change term: do not add another G²·Δ(1/ρ) term elsewhere
    - Typically 5-15% of total ΔP for evaporators

    References
    ----------
    Wallis, G.B. (1969). One-Dimensional Two-Phase Flow. McGraw-Hill.
    Collier, J.G., Thome, J.R. (1994). Convective Boiling and Condensation, 3rd ed. Oxford University Press.
    ACHP Documentation: https://achp.readthedocs.io/en/latest/ACHPComponents/FluidCorrelations.html
    """

    def momentum_flux(AS, h, p, void_fraction_model, geom, G):
        """Helper: M(h, p) [m³/kg]. AS is left at (h, p)."""
        AS.update(CP.HmassP_INPUTS, h, p)
        try:
            x = AS.Q()
        except ValueError:                   # e.g. incompressible fluids: single phase
            x = -1.0

        # Single phase, or two-phase homogeneous: M = 1/ρ (ρ_hom in two-phase)
        if not 0.0 < x < 1.0 or void_fraction_model in (None, 'Homogeneous'):
            return 1.0 / AS.rhomass()

        # Two-phase with slip
        AS.update(CP.PQ_INPUTS, p, 0.0)
        rho_l = AS.rhomass()
        AS.update(CP.PQ_INPUTS, p, 1.0)
        rho_v = AS.rhomass()
        AS.update(CP.PQ_INPUTS, p, x)
        alpha = compute_void_fraction(AS, geom or {}, G=G, void_fraction_model=void_fraction_model)
        AS.update(CP.HmassP_INPUTS, h, p)

        alpha = min(max(alpha, EPS), 1.0 - EPS)

        v_l = 1.0 / rho_l
        v_v = 1.0 / rho_v

        term1 = x ** 2 * v_v / alpha
        term2 = (1.0 - x) ** 2 * v_l / (1.0 - alpha)

        return term1 + term2

    # Save the state of AS, if any
    try:
        state = (AS.hmass(), AS.p())
    except ValueError:                       # AS not set yet
        state = None

    # Outlet pressure: the cell pressure p unless the caller gives p_out
    if p_out is None:
        p_out = p

    try:
        M_inlet = momentum_flux(AS, h_in, p, void_fraction_model, geom, G)
        M_outlet = momentum_flux(AS, h_out, p_out, void_fraction_model, geom, G)
    finally:
        if state is not None:
            AS.update(CP.HmassP_INPUTS, *state)

    dP_acceleration = G ** 2 * (M_outlet - M_inlet)

    return dP_acceleration

