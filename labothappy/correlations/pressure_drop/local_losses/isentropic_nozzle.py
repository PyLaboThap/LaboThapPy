"""
Isentropic (loss-free) flow of an ideal gas (air) through a change of flow area: nozzle or diffuser, used by
ports.TFHE_air_nozzle_DP (duct <-> face of a finned bank).

Corrected copy of toolbox/nozzle/airflow.nozzle (Basile, 2023), with the same signature and outputs, written
with the analytical isentropic relations (Anderson, Modern Compressible Flow). The toolbox version is kept
unchanged for hex_thermosyphon (Basile, 2026-11-29, option b): it interpolates tables rounded to 2 decimals
(P/P0 to +-0.5 %, i.e. +-500 Pa at 1 bar), computes the critical area with the INLET density and speed of sound
instead of the sonic state, and uses R = 285.7; hex_thermosyphon does not converge with the corrected version
(to be reviewed, proposed_changes G10).
"""
import numpy as np
from scipy.optimize import brentq

R_AIR = 287.05  # specific gas constant of dry air [J/(kg K)]


def area_ratio(M, gamma):
    """A / A* of an isentropic flow at the Mach number M [-]."""
    return (1.0 / M) * ((2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * M**2)) ** \
        ((gamma + 1.0) / (2.0 * (gamma - 1.0)))


def nozzle(m_dot, T_in, cp_in, v_in, P_in, A1, A2):
    """
    Inputs :
        - m_dot : air mass flowrate [kg/s]
        - T_in : inlet air (static) temperature [K]
        - cp_in : inlet air heat capacity [J/(kg*K)]
        - v_in : air inlet speed [m/s]
        - P_in : air inlet (static) pressure [Pa]
        - A1 : inlet area [m^2]
        - A2 : outlet area [m^2]
   -------------------------------------------------------
    Outputs :
        - u_2 : air outlet speed [m/s]
        - T_2 : outlet air (static) temperature [K]
        - P_2 : air outlet (static) pressure [Pa]

    Ideal gas, R = 287.05 J/(kg K), gamma = cp / (cp - R) from cp_in; subsonic, isentropic (no losses):
        T0 = T_in + v_in^2 / (2 cp),  P0 = P_in (T0 / T_in)^(gamma / (gamma - 1))
        A* = m_dot sqrt(R T0) / (P0 sqrt(gamma)) ((gamma + 1) / 2)^((gamma + 1) / (2 (gamma - 1)))
        M_2 : subsonic root of A2 / A* = area_ratio(M_2)
        T_2 = T0 / (1 + (gamma - 1)/2 M_2^2),  P_2 = P0 (T_2 / T0)^(gamma / (gamma - 1)),  u_2 = M_2 sqrt(gamma R T_2)
    A1 is not needed by these relations (the inlet state and m_dot define the flow); kept in the signature.
    ValueError if A2 < A* (the flow would choke).
    """
    R = R_AIR
    gamma = cp_in / (cp_in - R)
    T0 = T_in + v_in**2 / (2.0 * cp_in)
    P0 = P_in * (T0 / T_in) ** (gamma / (gamma - 1.0))
    A_star = m_dot * np.sqrt(R * T0) / (P0 * np.sqrt(gamma)) * \
        ((gamma + 1.0) / 2.0) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    ratio = A2 / A_star
    if ratio < 1.0:
        raise ValueError(f"nozzle: outlet area {A2:.4g} m2 below the critical area {A_star:.4g} m2 (choked flow).")
    if ratio == 1.0:
        M_2 = 1.0
    else:
        M_2 = brentq(lambda M: area_ratio(M, gamma) - ratio, 1e-12, 1.0)
    T_2 = T0 / (1.0 + 0.5 * (gamma - 1.0) * M_2**2)
    P_2 = P0 * (T_2 / T0) ** (gamma / (gamma - 1.0))
    u_2 = M_2 * np.sqrt(gamma * R * T_2)
    return (u_2, T_2, P_2)
