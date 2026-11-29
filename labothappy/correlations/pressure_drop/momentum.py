"""
Momentum (acceleration) pressure change of a flow whose density changes, term T8 (single phase) and
T9 (two phase), separate from the friction of pressure_drop/friction/. Pure functions: the
exchanger-specific mass flux is chosen by pressure_drop_dispatch.py.

Momentum balance on a channel of constant flow area (VDI Heat Atlas H3.2 Eq. 4-7; Shah & Sekulic
2023 ch. 4 Eq. 4.385):

    dP_mom = G^2 [M(out) - M(in)]

    M = 1 / rho                                               single phase (and supercritical)
    M = x^2 / (rho_v alpha) + (1 - x)^2 / (rho_l (1 - alpha))  two phase (separated flow)

With the homogeneous void fraction, M = 1/rho_h = x/rho_v + (1 - x)/rho_l, the density CoolProp
returns for a two-phase (h, p) state. Complete evaporation (x 0 -> 1): G^2 (1/rho_v - 1/rho_l)
for any void fraction model (VDI H3.2 Eq. 8). Positive when the flow accelerates (heating,
evaporation), negative (pressure recovery) when it decelerates (cooling, condensation).
The sum over the cells of a side is exactly G^2 [M(outlet) - M(inlet)], whatever the mesh.
"""
import CoolProp.CoolProp as CP

from labothappy.correlations.void_fraction.void_fraction import compute_void_fraction


def momentum_flux(AS, h, p, void_fraction_model='Homogeneous', geom=None, G=None):
    """Momentum flux per unit G^2, M [m3/kg], of the state (h, p). AS is left at (h, p).
    geom and G are needed only by the void fraction models that depend on the flow
    (void_fraction.NEEDS_FLOW)."""
    AS.update(CP.HmassP_INPUTS, h, p)
    try:
        x = AS.Q()
    except ValueError:                       # e.g. incompressible fluids: single phase
        x = -1.0
    if not 0.0 < x < 1.0 or void_fraction_model == 'Homogeneous':
        return 1.0 / AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, 0.0)
    rho_l = AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, 1.0)
    rho_v = AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, x)
    alpha = compute_void_fraction(AS, geom or {}, G=G, void_fraction_model=void_fraction_model)
    AS.update(CP.HmassP_INPUTS, h, p)
    return x**2 / (rho_v * alpha) + (1.0 - x)**2 / (rho_l * (1.0 - alpha))


def momentum_pressure_drop(AS, G, h_in, h_out, p, void_fraction_model='Homogeneous', geom=None):
    """Momentum pressure drop [Pa] between the inlet (h_in) and the outlet (h_out) of a cell, both
    evaluated at the pressure p (mean pressure of the cell). G : mass flux [kg/m2/s].
    The state of AS, if it has one, is restored on return."""
    try:
        state = (AS.hmass(), AS.p())
    except ValueError:                       # AS not set yet
        state = None
    try:
        M_out = momentum_flux(AS, h_out, p, void_fraction_model, geom, G)
        M_in = momentum_flux(AS, h_in, p, void_fraction_model, geom, G)
    finally:
        if state is not None:
            AS.update(CP.HmassP_INPUTS, *state)
    return G**2 * (M_out - M_in)
