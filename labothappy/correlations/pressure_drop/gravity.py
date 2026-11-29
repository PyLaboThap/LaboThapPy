"""
Static (gravity) pressure change of a flow that changes elevation, term T7, separate from the friction of
pressure_drop/friction/ and from the momentum term (momentum.py). Pure functions: the elevation change of a
cell is computed by the model (hex_MB: total elevation of the side from hex_geometry x length fraction).

    dP_grav = g rho_m dz                          (VDI Heat Atlas H3.2 Eq. 3)
    rho_m = alpha rho_v + (1 - alpha) rho_l        two phase (in-situ density), rho single phase

dz > 0 for an upward flow (pressure drop), dz < 0 downward (pressure recovery). The in-situ density is
averaged along the cell (Gauss-Legendre points, enthalpy linear between the cell inlet and outlet), as for
the charge in hex_MB. With the homogeneous void fraction, rho_m = rho of the CoolProp (h, p) state.
"""
import numpy as np
import CoolProp.CoolProp as CP

from labothappy.correlations.void_fraction.void_fraction import compute_void_fraction

G_GRAVITY = 9.81  # m/s^2


def insitu_density(AS, h, p, void_fraction_model='Homogeneous', geom=None, G=None):
    """In-situ density [kg/m3] of the state (h, p). AS is left at (h, p)."""
    AS.update(CP.HmassP_INPUTS, h, p)
    try:
        x = AS.Q()
    except ValueError:                       # e.g. incompressible fluids: single phase
        x = -1.0
    if not 0.0 < x < 1.0 or void_fraction_model == 'Homogeneous':
        return AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, 0.0)
    rho_l = AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, 1.0)
    rho_v = AS.rhomass()
    AS.update(CP.PQ_INPUTS, p, x)
    alpha = compute_void_fraction(AS, geom or {}, G=G, void_fraction_model=void_fraction_model)
    AS.update(CP.HmassP_INPUTS, h, p)
    return alpha * rho_v + (1.0 - alpha) * rho_l


def gravity_pressure_drop(AS, h_in, h_out, p, dz, void_fraction_model='Homogeneous', geom=None, G=None,
                          n_points=3):
    """Gravity pressure drop [Pa] of a cell of elevation change dz [m] (> 0 upward), the enthalpy going
    linearly from h_in to h_out at the pressure p. The state of AS, if it has one, is restored."""
    if dz == 0.0:
        return 0.0
    try:
        state = (AS.hmass(), AS.p())
    except ValueError:                       # AS not set yet
        state = None
    s, w = np.polynomial.legendre.leggauss(n_points)
    s, w = 0.5 * (s + 1.0), 0.5 * w
    try:
        rho_m = sum(wj * insitu_density(AS, h_in + sj * (h_out - h_in), p, void_fraction_model, geom, G)
                    for sj, wj in zip(s, w))
    finally:
        if state is not None:
            AS.update(CP.HmassP_INPUTS, *state)
    return G_GRAVITY * rho_m * dz
