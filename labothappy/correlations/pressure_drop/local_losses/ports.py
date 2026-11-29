"""
Port / nozzle / header pressure losses of the heat exchangers (term T4, localized at the ends of a side,
separate from the friction of pressure_drop/friction/). Evaluated once per side for the whole exchanger,
at the inlet state (cond: m_dot, D = density, optional mu, G).

  BPHE         ports, 1.3 velocity heads x n_passes (Kumar 1984)                       BPHE_port_DP
  STHE shell   inlet + outlet nozzles, Gnielinski (VDI Heat Atlas L1.5 Eq. 58-61)      STHE_shell_nozzle_DP
  STHE tubes   header -> tubes -> header of every pass, Kays & London K_c / K_e for a
               multiple-circular-tube core (Shah & Sekulic 2023 Eq. 4.394-4.403)     tube_bundle_entrance_exit_DP
  PCHE         header -> channels -> header, same Kays & London form (channels as a multiple-tube core)
                                                                                      PCHE_header_DP
  TFHE outer   duct -> bank face -> duct, isentropic nozzle / diffuser (isentropic_nozzle)   TFHE_air_nozzle_DP
  SPHE, SCHE   entrance / exit of the spiral channel: constant 16 ft term of Minton (1970)  spiral_end_DP
  other sides  0 (TFHE tube side: no header geometry yet)
"""
import warnings

import numpy as np

from labothappy.correlations.convection.correlation_warnings import AssumedParameterWarning
from labothappy.correlations.pressure_drop.local_losses.isentropic_nozzle import nozzle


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


def STHE_shell_nozzle_DP(geom, cond):
    """Inlet + outlet nozzles of the shell side of ONE shell-and-tube exchanger x n_series [Pa]
    (VDI Heat Atlas 2010, L1.5 §1.3.4, Gnielinski, turbulent range, independent of Re):

        dP_N = xi_N rho w_N^2 / 2,   w_N = V_dot / (pi d_N^2 / 4)                       (Eq. 58-59)
        xi_N = 5.79 (A_N / A_F)^1.14 (d_N / D_i) (D_BE / d_N)^2.4                       (Eq. 60)
        A_N / A_F = d_N^2 / (D_i^2 - n_T d_o^2)                                          (Eq. 61)

    geom : D_N_shell (nozzle diameter d_N, same for inlet and outlet), D_s (= D_i), n_t, D_t_o, D_OTL
           (bundle diameter D_BE; D_s if absent), n_parallel, n_series (default 1).
    cond : m_dot (side flow), D (density at the inlet state).
    Without D_N_shell: warning and 0. Eq. 60 = Eq. 62 (inlet, 3.308) + Eq. 63 (outlet, 2.482), one density."""
    d_N = geom.get('D_N_shell')
    if not d_N:
        warnings.warn("STHE shell nozzles: no nozzle diameter ('D_N_shell'): nozzle loss set to 0.",
                      AssumedParameterWarning)
        return 0.0
    D_i, D_BE = geom['D_s'], geom.get('D_OTL', geom['D_s'])
    rho = cond['D']
    A_ratio = d_N**2 / (D_i**2 - geom['n_t'] * geom['D_t_o']**2)
    xi_N = 5.79 * A_ratio**1.14 * (d_N / D_i) * (D_BE / d_N)**2.4
    w_N = cond['m_dot'] / geom.get('n_parallel', 1) / rho / (np.pi * d_N**2 / 4)
    return xi_N * rho * w_N**2 / 2 * geom.get('n_series', 1)


def tube_bundle_entrance_exit_DP(G, rho_in, rho_out, D, sigma, mu=None):
    """Entrance (header -> tubes) + exit (tubes -> header) pressure drop [Pa] of a multiple-circular-tube
    core, Kays & London form (Shah & Sekulic 2023, ch. 4, Eq. 4.394-4.403, after Kays 1950):

        dP = G^2/(2 rho_in) (1 - sigma^2 + K_c) - G^2/(2 rho_out) (1 - sigma^2 - K_e)
        K_c = (1 - 2 C_c + C_c^2 (2 K_d - 1)) / C_c^2                                   (4.398)
        K_e = 1 - 2 K_d sigma + sigma^2                                                   (4.399)
        K_d = 1.09068 (4f) + 0.05884 sqrt(4f) + 1, f = 0.049 Re^-0.2 (Re >= 2300); 1.33 (Re < 2300)  (4.400, 4.402)
        C_c = 4.374e-4 exp(6.737 sqrt(sigma)) + 0.621                                    (4.403)

    G : mass flux in the tubes [kg/m2/s]; D : tube inner diameter [m]; sigma : tube flow area / header
    frontal area [-]; mu [Pa s]: viscosity for Re = G D / mu (None, e.g. a two-phase inlet without a
    viscosity: K_d = 1, the Re -> infinity limit). The (1 - sigma^2) terms are the reversible change of
    velocity between header and tubes; K_c / K_e the irreversible contraction / expansion losses."""
    if mu is None:
        K_d = 1.0
    else:
        Re = G * D / mu
        if Re >= 2300.0:
            four_f = 4.0 * 0.049 * Re**-0.2
            K_d = 1.09068 * four_f + 0.05884 * np.sqrt(four_f) + 1.0
        else:
            K_d = 1.33
    C_c = 4.374e-4 * np.exp(6.737 * np.sqrt(sigma)) + 0.621
    K_c = (1.0 - 2.0 * C_c + C_c**2 * (2.0 * K_d - 1.0)) / C_c**2
    K_e = 1.0 - 2.0 * K_d * sigma + sigma**2
    return G**2 / (2.0 * rho_in) * (1.0 - sigma**2 + K_c) - G**2 / (2.0 * rho_out) * (1.0 - sigma**2 - K_e)


def STHE_tube_header_DP(geom, cond):
    """Header losses of the tube side of a shell-and-tube exchanger [Pa]: entrance + exit of every pass
    (tube_bundle_entrance_exit_DP) x n_passes x n_series. sigma = n_t D_t_i^2 / D_s^2 (tubes of one pass
    over the header compartment of one pass, the tube sheet being shared by the passes); G = cond['G']
    (mass flux in ONE tube); density cond['D'] at the inlet and the outlet of each pass (inlet state);
    cond['mu'] optional. Tube nozzles (pipe -> header) are not included."""
    D = geom['Dh']                                          # tube inner diameter (hex_geometry)
    sigma = geom['n_t'] * D**2 / geom['D_s']**2
    one_pass = tube_bundle_entrance_exit_DP(cond['G'], cond['D'], cond['D'], D, sigma, cond.get('mu'))
    return one_pass * geom.get('n_passes', 1) * geom.get('n_series', 1)


def PCHE_header_DP(geom, cond):
    """Inlet + outlet headers of one side of a printed circuit heat exchanger [Pa]: the etched channels fed
    by a header are treated as a multiple-circular-tube core (tube_bundle_entrance_exit_DP, Kays & London /
    Shah & Sekulic 2023 Eq. 4.394-4.403) x n_series. Frontal area of ONE channel in the header =
    (channel width + t_2) x (channel depth + t_3) = channel pitch p x plate thickness t of Wang, Yan, Lu, Sun,
    Wang (2022), J. Thermal Science 31(3) 689-700, Fig. 3: LaboThapPy t_2 = ridge between two channels (paper t2,
    p = D + t2), t_3 = solid between two stacked channel layers (paper t = h + 2 t1, so t_3 = 2 t1):
        semicircular: width D_ch, depth D_ch / 2, A_ch = pi D_ch^2 / 8
        rectangular : width g_f,  depth d_f,      A_ch = g_f d_f
    sigma = A_ch / frontal area; G = cond['G'] (one channel); D = geom['Dh'] for Re."""
    if str(geom.get('ch_section', 'semicircular')).lower() == 'rectangular':
        width, depth = geom['g_f'], geom['d_f']
        A_ch = width * depth
    else:
        width, depth = geom['D_ch'], geom['D_ch'] / 2.0
        A_ch = np.pi * geom['D_ch']**2 / 8.0
    sigma = A_ch / ((width + geom['t_2']) * (depth + geom['t_3']))
    dp = tube_bundle_entrance_exit_DP(cond['G'], cond['D'], cond['D'], geom['Dh'], sigma, cond.get('mu'))
    return dp * geom.get('n_series', 1)


def TFHE_air_nozzle_DP(geom, cond):
    """Inlet duct -> bank face and bank face -> outlet duct of the outer (air) side of a TFHE [Pa], x n_series:
    isentropic (loss-free) nozzle / diffuser of isentropic_nozzle.nozzle (Basile's toolbox model, corrected):
        inlet : duct area A_duct -> face area A_face, at the inlet state (cond T, p, cp, D)
        outlet: face area A_face -> duct area A_duct, at the outlet state (cond T_out, p_out, cp_out, D_out;
                the inlet state if absent)
    geom : A_duct (duct area, same upstream and downstream, new optional parameter: without it 0 + warning),
           A_face (hex_geometry), n_parallel (flow split between the banks), n_series.
    No irreversible loss: with the same state at both ends the two terms cancel; their sum is the
    reversible effect of the density change across the bank."""
    A_duct = geom.get('A_duct')
    if not A_duct:
        warnings.warn("TFHE air side: no duct area ('A_duct'): inlet / outlet nozzle loss set to 0.",
                      AssumedParameterWarning)
        return 0.0
    A_face = geom['A_face']
    m = cond['m_dot'] / geom.get('n_parallel', 1)
    T_in, p_in, cp_in, rho_in = cond['T'], cond['p'], cond['cp'], cond['D']
    T_out, p_out = cond.get('T_out', T_in), cond.get('p_out', p_in)
    cp_out, rho_out = cond.get('cp_out', cp_in), cond.get('D_out', rho_in)
    p_face_in = nozzle(m, T_in, cp_in, m / (rho_in * A_duct), p_in, A_duct, A_face)[2]
    p_duct_out = nozzle(m, T_out, cp_out, m / (rho_out * A_face), p_out, A_face, A_duct)[2]
    return ((p_in - p_face_in) + (p_out - p_duct_out)) * geom.get('n_series', 1)


def spiral_end_DP(geom, cond):
    """Entrance / exit loss of a spiral channel [Pa]: the constant term of Minton (1970), Chem. Eng. 77(9),
    spiral-flow Eqs. 14-15 (as written in Picon-Nunez et al. 2007, Eqs. 5 and 7). In the bracket
    [A + 1.5 + 16/L] (L in ft) multiplied by L, the term 16 does not depend on the length: it is taken as the
    end (entrance / exit) loss (Basile, 2026-11-29; Minton does not explain it); the friction (A + 1.5 studs)
    is SPHE_picon_nunez_SP_DP. SI constants of the Picon-Nunez function (16 ft = 4.8768 m, s = rho / 1000):

        turbulent (Re > Re_cr)          dP = 5.9308e-4 x 4.8768 / s x G^2
        laminar   (100 < Re <= Re_cr)    dP = 0.11583  x 4.8768 / s x G       (Minton's empirical form)
        Re = G Dh / mu, Re_cr = 12730 (Dh / (2 R_curv))^0.2

    geom : Dh, R_curv (mean radius of curvature of the side), n_series (default 1);
    cond : G (mass flux of ONE channel), D (density), mu (None: turbulent branch). x n_series."""
    G, s = cond['G'], cond['D'] / 1000.0
    D, R, mu = geom['Dh'], geom.get('R_curv'), cond.get('mu')
    laminar = mu is not None and R is not None and G * D / mu <= 12730.0 * (D / (2.0 * R))**0.2
    dp = 0.11583 * 4.8768 / s * G if laminar else 5.9308e-4 * 4.8768 / s * G**2
    return dp * geom.get('n_series', 1)


def port_pressure_drop(geom, cond):
    """Port / nozzle / header pressure loss [Pa] of one side, for the WHOLE exchanger (not per cell).
    cond : m_dot, D (density at the inlet state), optional mu and G (mass flux of the side).
    BPHE: BPHE_port_DP; STHE shell: STHE_shell_nozzle_DP; STHE tubes: STHE_tube_header_DP; PCHE: PCHE_header_DP;
    TFHE outer (air) side: TFHE_air_nozzle_DP (cond also T, p, cp and optional T_out, p_out, cp_out, D_out);
    SPHE, SCHE: spiral_end_DP; TFHE tube side: 0 (no header geometry yet)."""
    htx, side = geom.get('HTX_Type'), geom.get('side')
    if htx == 'BPHE':
        return float(BPHE_port_DP(geom, cond))
    if htx == 'STHE' and side == 'shell':
        return float(STHE_shell_nozzle_DP(geom, cond))
    if htx == 'STHE' and side == 'tube':
        return float(STHE_tube_header_DP(geom, cond))
    if htx == 'PCHE':
        return float(PCHE_header_DP(geom, cond))
    if htx in ('TFHE', 'Tube&Fins') and side == 'fin':
        return float(TFHE_air_nozzle_DP(geom, cond))
    if htx in ('SPHE', 'SCHE'):
        return float(spiral_end_DP(geom, cond))
    return 0.0
