"""
Port / manifold pressure losses of the heat exchangers (term T4, separate from the friction of
pressure_drop/friction/). Moved here from friction/BPHE_DP.py and friction/pressure_drop_dispatch.py
on 2026-11-29, unchanged.
"""
import warnings

import numpy as np

from labothappy.correlations.convection.correlation_warnings import AssumedParameterWarning


def BPHE_port_DP(geom, cond):
    """
    Port / manifold pressure loss of ONE side of a plate heat exchanger [Pa],
    for the whole exchanger (inlet + outlet ports together, not per cell).

        dP_port = 1.3 * G_port^2 / (2 rho) * n_passes      (Kumar 1984, as used by Sinnott)

    G_port : cond['G_port'] if given, else m_dot / (pi D_port^2 / 4) with
             geom['D_port'] [m] (port diameter) and cond['m_dot'] (side flow).
    rho    : cond['D'], evaluated by the caller (inlet state is a good choice).
    Without port information the loss is NOT estimated: a warning is raised
    and 0 is returned.
    """
    if 'G_port' in cond:
        G_port = cond['G_port']
    elif 'D_port' in geom:
        G_port = cond['m_dot'] / (np.pi * geom['D_port']**2 / 4)
    else:
        warnings.warn("BPHE_port_DP: no port size ('D_port' or 'G_port'): port loss set to 0.",
                      AssumedParameterWarning)
        return 0.0
    return 1.3 * G_port**2 / (2 * cond['D']) * geom.get('n_passes', 1)


def port_pressure_drop(geom, cond):
    """Port / manifold pressure loss [Pa] of one side, for the WHOLE exchanger (not per cell).
    cond must hold m_dot and D (density, evaluated at the inlet state), or G_port; geom may hold
    D_port and n_passes. Returns 0 (with a warning) when no port size is available.
    All other types (STHE, PCHE, TFHE, SPHE, SCHE, HCHE): 0 (nozzle, header and head losses are not modelled)."""
    if geom.get('HTX_Type') == 'BPHE':
        return float(BPHE_port_DP(geom, cond))
    return 0.0
