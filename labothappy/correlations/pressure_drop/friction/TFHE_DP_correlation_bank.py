# -*- coding: utf-8 -*-
"""
Finned-side pressure drop of tube & fins heat exchangers (TFHE), (AS, geom, cond) formalism.

Source : Handbook for transversely finned tube heat exchanger design,
         E. Pis'mennyi, G. Polupan, I. Carvajal-Mariscal, F. Sanchez-Silva, I. Pioro.
         Staggered bank of transversely finned tubes (annular or square fins: same formula,
         square fins with the equivalent fin height of Eq. 3.12).

Returns the pressure drop [Pa] of the WHOLE bank (all rows crossed by the gas), friction only.

geom : D_t_o, L_t, D_f_o, t_f, f_density, n_t, n_rows, n_passes, w (bundle width),
       P_V, P_H, n_parallel and n_series (optional, default 1)
cond : m_dot (WHOLE finned side), rho, mu (gas bulk properties)
"""
import warnings
import numpy as np
from labothappy.correlations.convection.correlation_warnings import ValidityRangeWarning

_NEEDED = ('D_t_o', 'L_t', 'D_f_o', 't_f', 'f_density', 'n_t', 'n_rows', 'n_passes', 'w')
# tube pitches (2026-12-09): 'P_V' and 'P_H' if both given ('PR' ignored), otherwise 'PR'
# (S1 = S2 = PR * D_t_o)


def TFHE_pismennyi_DP(AS, geom, cond):
    """
    Calculates the gas-side frictional pressure drop of a staggered or in-line bundle of
    transversely finned tubes (annular or square fins) using the Pis'mennyi et al. (2016)
    handbook method.

    Parameters
    ----------
    AS : CoolProp AbstractState
        Not used, kept for the common (AS, geom, cond) interface.
    geom : dict
        Geometry dictionary with the following keys (SI units):
        - 'D_t_o' : float, outer tube diameter [m]
        - 't_f' : float, fin thickness [m]
        - 'D_f_o' : float, outer fin diameter D (annular fins) or side c_sq of square fin [m]
        - 'f_density' : float, number of fins per metre of tube [1/m]
        - 'L_t' : float, length of one tube inside the gas duct [m]
        - 'w' : float, width of the gas duct (bundle width) [m]
        - 'n_t' : float, total number of tubes [-]
        - 'n_rows' : float, rows per pass [-]
        - 'n_passes' : float, passes [-]
        - tube pitches, EITHER:
          'P_V' and 'P_H' : float, transverse pitch S1 and longitudinal pitch S2 [m] ('PR' ignored)
          OR 'PR' : float, pitch ratio (S1 / D_t_o = S2 / D_t_o) [-] (used when P_V / P_H are not
          both given)
        - 'theta' : float, optional, layout angle [deg]: 0 or 90 (in-line), 30, 45 or 60
          (staggered) (default 45)
        - 'fin_type' : str, optional, 'Annular' (default) or 'Square' (case insensitive)
        - 'n_parallel' : float, optional, number of parallel banks (default 1)
        - 'n_series' : float, optional, number of banks in series (default 1)
    cond : dict
        Condition dictionary with the following keys (SI units):
        - 'm_dot' : float, gas mass flow rate of the WHOLE finned side [kg/s]
        - 'rho' : float, gas density [kg/m3]
        - 'mu' : float, gas DYNAMIC viscosity [Pa.s]

    Returns
    -------
    float
        Friction (aerodynamic) pressure drop of the WHOLE bank [Pa], all z2 rows, times n_series.
        No acceleration, no gravity, no inlet/outlet duct losses.

    Reference
    ---------
    Pis'mennyi E., Polupan G., Carvajal-Mariscal I., Sanchez-Silva F., Pioro I. (2016).
    Handbook for Transversely Finned Tube Heat Exchanger Design. Academic Press (Elsevier),
    ISBN 978-0-12-804397-4 (chapter 3 doi 10.1016/B978-0-12-804397-4.00003-3).
    Chapter 2 section 2.4.2 (gas velocity, Eqs. 2.20-2.24) and Chapter 3 (aerodynamic
    resistance, Eqs. 3.1-3.2, 3.3-3.4 staggered, 3.5-3.8 in-line, 3.9-3.12, 3.13 staggered,
    3.14 in-line, 3.15).

    Validity Range
    --------------
    - 5e3 <= Re_eq <= 6e4
    - Staggered and in-line bundles
    - Gases (air, flue gases); circular, helical or square fins.

    Definitions
    -----------
    - Reynolds number on the equivalent diameter d_eq of the most contracted cross-section
      (Eqs. 3.10-3.11) and velocity u_g in the minimum free area (Eqs. 2.20-2.24),
      KINEMATIC viscosity, bulk gas properties at the mean gas temperature.
    - xi_0 is a per-row Euler-type resistance coefficient (not a Darcy or Fanning factor).
    - Independent implementation check: worked example of the handbook section 7.5 (Table 7.1):
      Ver. 1 1400 Pa, Ver. 2 932 Pa.
    """
    # Check for missing keys in geom and cond
    miss = [k for k in _NEEDED if k not in geom]
    miss = miss + [k for k in ('m_dot', 'rho', 'mu') if k not in cond]
    pitches_given = 'P_V' in geom and 'P_H' in geom
    if not pitches_given and 'PR' not in geom:
        miss = miss + ["'P_V' and 'P_H' (or 'PR')"]
    if miss:
        raise KeyError(f"TFHE DP: missing {miss} in geom / cond.")

    # Step 0. Read tube arrangement from layout angle theta [deg]
    theta = geom.get('theta', 45)
    if theta == 0 or theta == 90:
        in_line = True
    elif theta == 30 or theta == 45 or theta == 60:
        in_line = False
    else:
        raise ValueError(
            f"Pis'mennyi: theta = {theta} deg: expected 0 or 90 (in-line), "
            "30, 45 or 60 (staggered)."
        )

    # Step 1. Geometry substitutions and definitions
    d = geom['D_t_o']
    delta = geom['t_f']
    D_f_o = geom['D_f_o']
    f_density = geom['f_density']
    L_t = geom['L_t']
    w = geom['w']
    n_t = geom['n_t']
    n_rows = geom['n_rows']
    n_passes = geom['n_passes']
    # Tube pitches: P_V / P_H (PR ignored), otherwise PR
    if pitches_given:
        S1 = geom['P_V']
        S2 = geom['P_H']
    else:
        S1 = geom['PR'] * d
        S2 = geom['PR'] * d

    s_r = 1 / f_density
    l_r = (D_f_o - d) / 2
    z2 = n_rows * n_passes
    z1 = n_t / z2

    # Step 2. Conventional diameter of the finned tube, Eq. 2.22
    term_conv = 2 * l_r * delta / s_r
    d_cl = d + term_conv

    # Step 3. Diagonal pitch (nomenclature of the handbook)
    S2_diag = np.sqrt((S1 ** 2) / 4 + S2 ** 2)

    # Step 4. Bundle parameter, Eq. 2.21
    phi_cl = (S1 - d_cl) / (S2_diag - d_cl)

    # Step 5. Minimum free area for the gas, Eqs. 2.23-2.24
    F = L_t * w - z1 * L_t * d_cl
    if not in_line:
        if phi_cl > 2:
            F = F * 2 / phi_cl

    # Step 6. Gas velocity in the minimum free area, Eq. 2.20
    n_parallel = geom.get('n_parallel', 1)
    rho = cond['rho']
    mu = cond['mu']
    m_dot = cond['m_dot']
    u_g = m_dot / n_parallel / (rho * F)

    # Step 7. Fin height used in Eqs. 3.9 and 3.10
    fin_type = str(geom.get('fin_type', 'Annular')).strip().lower()
    if fin_type == 'square':
        l_A = (1.13 * D_f_o - d) * 0.5      # Eq. 3.12, D_f_o = side c_sq of the square fin
    else:
        l_A = l_r                           # circular (annular) or helical fins

    # Step 8. Reduced length of the developed surface, Eq. 3.9
    num_A_F = np.pi * (d * s_r + 2 * l_A * delta + 2 * l_A * (l_A + d))
    den_A_F = S1 * s_r - (d * s_r + 2 * l_A * delta)
    A_F = num_A_F / den_A_F

    # Step 9. Equivalent diameter of the most contracted section, Eqs. 3.10-3.11
    num_d_eq = 2 * (s_r * (S1 - d) - 2 * l_A * delta)
    den_d_eq = 2 * l_A + s_r
    d_eq = num_d_eq / den_d_eq
    if not in_line:
        if phi_cl > 2:
            d_eq = 2 * d_eq / phi_cl

    # Step 10. Reynolds number, Eq. 3.2
    nu = mu / rho
    Re_eq = u_g * d_eq / nu
    if not (5e3 <= Re_eq <= 6e4):
        warnings.warn(
            f"Pis'mennyi TFHE DP: Re_eq = {Re_eq:.0f} outside the validity range [5000, 60000] "
            "(Eq. 3.2).",
            ValidityRangeWarning
        )

    # Step 11. Bundle arrangement dependent exponent and coefficient, Eqs. 3.3-3.8
    ratio_pitch = S1 / S2
    if in_line:
        if ratio_pitch <= 2.1:
            n = (A_F ** 0.08) * (0.184 - 0.088 * ratio_pitch)              # Eq. 3.5
            C_r = 2.5 * (A_F ** 0.25) * np.exp(-1.70 * ratio_pitch)         # Eq. 3.6
        else:
            n = 0.0                                                         # Eq. 3.7
            C_r = (A_F ** 0.1) * (0.132 - 0.016 * ratio_pitch)              # Eq. 3.8
    else:
        n = 0.17 * (A_F ** 0.25) * (ratio_pitch ** 0.57) * np.exp(-0.36 * ratio_pitch)  # Eq. 3.3
        C_r = 2.8 * (A_F ** 0.53) * (ratio_pitch ** 1.30) * np.exp(-0.90 * ratio_pitch)  # Eq. 3.4

    # Step 12. Small number of rows coefficient C_z, Eqs. 3.13-3.15
    if z2 < 6:
        if in_line:
            C_z = 1.0 + 0.65 / (z2 ** 3)                            # Eq. 3.14
        else:
            C_z = np.exp(0.1 * (6 / z2 - 1))                        # Eq. 3.13
    else:
        C_z = 1.0                                                   # Eq. 3.15

    # Step 13. Resistance coefficient of one transverse row, Eq. 3.2
    xi_0 = C_z * C_r * (Re_eq ** (-n))

    # Step 14. Pressure drop of the bank, Eq. 3.1
    C_op = 1.1
    DP = C_op * xi_0 * z2 * rho * (u_g ** 2) / 2

    # Step 15. Return n_series * DP [Pa]
    n_series = geom.get('n_series', 1)
    return n_series * DP



#%% CIRCULAR (ANNULAR) FINS: ESDU high fin

def TFHE_esdu_high_fin_DP(AS, geom, cond):
    """
    Gas-side pressure drop of a staggered bank of high-fin tubes with circular (annular) fins,
    using the ESDU method.

    DP = n_series n_rows_crossed K_f rho V_max^2 / 2
    K_f = 4.567 Re^-0.242 A_increase^0.504 (P_normal / D_t_o)^-0.376 (P_parallel / D_t_o)^-0.546

    The K_acc = 1 + (A_min / A_face)^2 term of ht / fluids is NOT included (removed 2026-11-29):
    per Shah & Sekulic (2023) ch. 4 Eq. 4.431 (Kays & London), for individually finned tubes the
    entrance / exit losses are lumped in the friction factor and (1 + sigma^2) multiplies the
    density ratio (rho_i / rho_o - 1): it is the momentum (acceleration) term, computed by the model.

    Definitions: Re = rho V_max D_t_o / mu, V_max = gas velocity in the minimum flow area A_min
    (min of the transverse and diagonal gaps, fins included, as ht / fluids); bulk gas
    properties. Returns the FRICTIONAL pressure drop [Pa] of the WHOLE bank (all rows).

    Parameters
    ----------
    AS : CoolProp AbstractState
        Not used, kept for the common (AS, geom, cond) interface.
    geom : dict
        Geometry dictionary with the following keys (SI units):
        - 'fin_type' : str, expected 'annular' (case-insensitive)
        - 'D_t_o' : float, tube outer (root) diameter [m]
        - 'D_f_o' : float, fin outer diameter [m]
        - 't_f' : float, fin thickness [m]
        - 'f_density' : float, number of fins per metre [1/m]
        - 'L_t' : float, tube length [m]
        - 'n_rows' : float, number of tube rows [-]
        - 'n_passes' : float, number of tube passes [-]
        - 'n_t' : float, total number of tubes [-]
        - 'P_V' : float, transverse pitch (90 deg to gas flow) [m]
        - 'P_H' : float, longitudinal pitch (along gas flow) [m]
        - 'n_parallel' : float, optional, number of parallel banks [-]
        - 'n_series' : float, optional, number of banks in series [-]
        - 'theta' : float, optional, layout angle [deg]: 0/90 inline, 30/45/60 staggered (default 45)
    cond : dict
        Condition dictionary with the following keys (SI units):
        - 'm_dot' : float, total gas mass flow rate through the finned side [kg/s]
        - 'rho' : float, bulk gas density [kg/m3]
        - 'mu' : float, bulk gas dynamic viscosity [Pa s]

    Returns
    -------
    float
        Frictional pressure drop [Pa] of the whole bank (all rows).

    Reference
    ---------
    ESDU 86022 (1986) High-fin staggered tube banks: heat transfer and pressure drop for turbulent
    single phase gas flow; as given in Hewitt, G.F., Shires, G.L., Bott, T.R. (1994) Process Heat
    Transfer, CRC Press.
    Implementation follows ht.air_cooler.dP_ESDU_high_fin (C. Bell), which cites the reference
    above; areas and minimum flow area as fluids.geometry.AirCooledExchanger.

    Validity Range
    --------------
    - 157.48 <= fin_density <= 433.07 [1/m] (4 to 11 fins per inch)
    - 9.525 mm <= D <= 50.8 mm (3/8 to 2 inch)
    - 8.467 mm <= fin_height <= 15.875 mm (1/3 to 5/8 inch)
    - 1.2 <= D_fin / D <= 2.4
    - 5000 <= Re <= 50000
    - Staggered banks only.
    - Fluids: gases.
    """
    # Step 1. Check the fin shape
    fin_type = str(geom.get('fin_type', 'Annular')).strip().lower()
    if fin_type != 'annular':
        raise ValueError(
            f"TFHE DP: correlation is for circular (annular) fins only. "
            f"Received geom['fin_type'] = {geom.get('fin_type')!r}."
        )

    # Check tube arrangement validity
    # Tube arrangement from the layout angle theta [deg] (default 45, i.e. staggered):
    # 0 or 90 = inline, 30, 45 or 60 = staggered
    theta = geom.get('theta', 45)
    if theta == 0 or theta == 90:
        tube_arrang = 'inline'
    elif theta == 30 or theta == 45 or theta == 60:
        tube_arrang = 'staggered'
    else:
        raise ValueError(f"TFHE: theta = {theta!r} deg: expected 0 or 90 (inline), "
                         "30, 45 or 60 (staggered).")
    if tube_arrang != 'staggered':
        warnings.warn(
            f"TFHE DP: ESDU 86022 correlation is for staggered tube banks only. "
            f"Received theta = {theta!r} deg.",
            ValidityRangeWarning
        )

    # Step 2. Inputs (SI units)
    D = geom['D_t_o']
    D_fin = geom['D_f_o']
    t_fin = geom['t_f']
    fin_density = geom['f_density']
    L_tube = geom['L_t']
    tube_rows = geom['n_rows'] * geom['n_passes']
    tubes_per_row = geom['n_t'] / tube_rows
    pitch_normal = geom['P_V']
    pitch_parallel = geom['P_H']
    n_parallel = geom.get('n_parallel', 1)
    m_dot = cond['m_dot'] / n_parallel
    rho = cond['rho']
    mu = cond['mu']

    # Step 3. Fin dimensions and areas of ONE tube
    fin_height = (D_fin - D) / 2
    fin_interval = 1 / fin_density
    A_bare_tube = np.pi * D * L_tube
    A_tube_showing = np.pi * D * L_tube * (1 - t_fin / fin_interval)
    A_per_fin = 2 * np.pi / 4 * (D_fin**2 - D**2) + np.pi * D_fin * t_fin
    A_fin = fin_density * L_tube * A_per_fin
    A_total = A_tube_showing + A_fin
    A_increase = A_total / A_bare_tube

    # Step 4. Minimum flow area, maximum velocity, and Reynolds number
    pitch_diagonal = np.sqrt(pitch_parallel**2 + (pitch_normal / 2)**2)
    blockage = D + 2 * fin_density * fin_height * t_fin
    A_diagonal = 2 * tubes_per_row * L_tube * (pitch_diagonal - blockage)
    A_normal = tubes_per_row * L_tube * (pitch_normal - blockage)
    A_min = min(A_diagonal, A_normal)
    V_max = m_dot / (A_min * rho)
    Re = rho * V_max * D / mu

    # Validity checks and warnings
    if not (157.48 <= fin_density <= 433.07):
        warnings.warn(
            f"TFHE DP: fin_density = {fin_density} [1/m] is outside the validity range "
            f"of [157.48, 433.07] [1/m].",
            ValidityRangeWarning
        )

    if not (0.009525 <= D <= 0.0508):
        warnings.warn(
            f"TFHE DP: tube outer diameter D = {D} [m] is outside the validity range "
            f"of [0.009525, 0.0508] [m].",
            ValidityRangeWarning
        )

    if not (0.008467 <= fin_height <= 0.015875):
        warnings.warn(
            f"TFHE DP: fin_height = {fin_height} [m] is outside the validity range "
            f"of [0.008467, 0.015875] [m].",
            ValidityRangeWarning
        )

    D_fin_ratio = D_fin / D
    if not (1.2 <= D_fin_ratio <= 2.4):
        warnings.warn(
            f"TFHE DP: fin diameter ratio D_fin / D = {D_fin_ratio} is outside the "
            f"validity range of [1.2, 2.4].",
            ValidityRangeWarning
        )

    if not (5000 <= Re <= 50000):
        warnings.warn(
            f"TFHE DP: Reynolds number Re = {Re} is outside the validity range "
            f"of [5000, 50000].",
            ValidityRangeWarning
        )

    # Step 1 (specific to DP): Friction coefficient per row
    term_re = 4.567 * (Re ** -0.242)
    term_area = A_increase ** 0.504
    term_transverse = (pitch_normal / D) ** -0.376
    term_parallel = (pitch_parallel / D) ** -0.546
    K_f = term_re * term_area * term_transverse * term_parallel

    # Step 2 (specific to DP): Frictional pressure drop of the bank
    dynamic_head = rho * (V_max ** 2) / 2
    DP_bank = tube_rows * K_f * dynamic_head

    # Step 3 (specific to DP): Return pressure drop multiplied by banks in series
    n_series = geom.get('n_series', 1)
    return n_series * DP_bank


#%% CONTINUOUS PLAIN PLATE FINS (fin_type 'Square'): Wang, Chi, Chang (2000)

def TFHE_wang_plain_fin_DP(AS, geom, cond):
    """
    Gas-side frictional pressure drop of the whole bank (all rows) for a staggered bank of round
    tubes with continuous plain plate fins, using the Wang et al. (2000) correlation.

    Definitions: f is the FANNING friction factor; Re_Dc = rho u_max D_c / mu on the fin collar
    diameter D_c = D_t_o + 2 t_f, u_max = gas velocity in the minimum free flow area A_c; bulk
    gas properties. DP = f (A_o / A_c) G_c^2 / (2 rho), with A_o the total outer area (fins +
    exposed tube) and G_c = m_dot / A_c: frictional core pressure drop of the WHOLE bank (all rows),
    entrance / exit / acceleration NOT included.

    Parameters
    ----------
    AS : CoolProp AbstractState
        Not used, kept for the common (AS, geom, cond) interface.
    geom : dict
        Geometry dictionary with the following keys (SI units):
        - 'fin_type' : str, expected 'Square' (case-insensitive)
        - 'theta' : float, tube layout angle [deg], expected 30, 45 or 60 (staggered)
        - 'D_t_o' : float, tube outer diameter [m]
        - 't_f' : float, fin thickness [m]
        - 'f_density' : float, number of fins per metre [1/m]
        - 'L_t' : float, tube length [m]
        - 'n_rows' : float, number of tube rows [-]
        - 'n_passes' : float, number of tube passes [-]
        - 'n_t' : float, total number of tubes [-]
        - 'P_V' : float, transverse pitch (normal to gas flow) [m]
        - 'P_H' : float, longitudinal pitch (along gas flow) [m]
        - 'n_parallel' : float, optional, number of parallel banks [-]
        - 'n_series' : float, optional, number of banks in series [-]
    cond : dict
        Condition dictionary with the following keys (SI units):
        - 'm_dot' : float, total gas mass flow rate through the finned side [kg/s]
        - 'rho' : float, bulk gas density [kg/m3]
        - 'mu' : float, bulk gas dynamic viscosity [Pa s]

    Returns
    -------
    float
        Frictional core pressure drop [Pa] of the whole bank (entrance / exit / acceleration
        not included).

    Reference
    ---------
    Wang, C.-C., Chi, K.-Y., Chang, C.-J. (2000) Heat transfer and friction characteristics of plain
    fin-and-tube heat exchangers, part II: Correlation. International Journal of Heat and Mass
    Transfer. TODO: check volume, pages, and DOI (paper not available).
    Equations as implemented in ACHP (Purdue), ACHP/FinCorrelations.py, function PlainFins.

    Validity Range
    --------------
    Validity: unknown (TODO, paper not available); air-side coils with small tubes
    (D_c about 6-13 mm). Staggered banks only, continuous plate fins.
    """
    # Check fin type geometry
    fin_type = str(geom.get('fin_type', 'Square')).strip().lower()
    if fin_type != 'square':
        warnings.warn(
            "Wang plain fin: correlation for continuous plate fins (fin_type 'Square').",
            ValidityRangeWarning
        )

    # Check tube arrangement
    # Tube arrangement from the layout angle theta [deg] (default 45, i.e. staggered):
    # 0 or 90 = inline, 30, 45 or 60 = staggered
    theta = geom.get('theta', 45)
    if theta == 0 or theta == 90:
        tube_arrang = 'inline'
    elif theta == 30 or theta == 45 or theta == 60:
        tube_arrang = 'staggered'
    else:
        raise ValueError(f"TFHE: theta = {theta!r} deg: expected 0 or 90 (inline), "
                         "30, 45 or 60 (staggered).")
    if tube_arrang == 'inline':
        warnings.warn(
            "Wang plain fin: staggered banks only.",
            ValidityRangeWarning
        )

    # Read geometry parameters in SI units
    D_o = geom['D_t_o']
    t_fin = geom['t_f']
    f_density = geom['f_density']
    L_tube = geom['L_t']
    tube_rows = geom['n_rows'] * geom['n_passes']
    tubes_per_row = geom['n_t'] / tube_rows
    P_t = geom['P_V']
    P_l = geom['P_H']
    n_parallel = geom.get('n_parallel', 1)

    # Read bulk gas properties
    rho = cond['rho']
    mu = cond['mu']
    m_dot = cond['m_dot'] / n_parallel

    # Step 1. Fin pitch [m] and collar outside diameter [m]
    F_p = 1 / f_density
    D_c = D_o + (2 * t_fin)

    # Step 2. Number of fins [-]
    N_fin = L_tube * f_density

    # Step 3. Fin sheet height [m] (ACHP: the fin sheet extends beyond the outer tubes)
    height = P_t * (tubes_per_row + 1)

    # Step 4. Face area [m2]
    A_duct = height * L_tube

    # Step 5. Minimum free flow area [m2]
    term_fin_block = t_fin * N_fin * (height - (D_c * tubes_per_row))
    term_tube_block = tubes_per_row * D_c * L_tube
    A_c = A_duct - term_fin_block - term_tube_block

    # Step 6. Maximum gas velocity [m/s] and Reynolds number based on D_c [-]
    u_max = m_dot / (rho * A_c)
    Re_Dc = (rho * u_max * D_c) / mu

    # Step 7. Total surface area of one fin [m2]
    term_fin_geom = height * P_l * (tube_rows + 1)
    term_tube_geom = tubes_per_row * tube_rows * np.pi * (D_c ** 2) / 4
    A_one_fin = 2 * (term_fin_geom - term_tube_geom)

    # Step 8. Total fin area [m2]
    A_f = N_fin * A_one_fin

    # Step 9. Total outer heat transfer area [m2]
    term_bare_tube = tubes_per_row * tube_rows * np.pi * D_c * (L_tube - (N_fin * t_fin))
    A_o = A_f + term_bare_tube

    # Fanning friction factor coefficients (Wang et al. 2000, as in ACHP)
    N = tube_rows
    log_Re_Dc = np.log(Re_Dc)

    # Calculate intermediate friction factor parameters F1, F2, F3
    F1 = -0.764 + (0.739 * P_t / P_l) + (0.177 * F_p / D_c) - (0.00758 / N)
    F2 = -15.689 + (64.021 / log_Re_Dc)
    F3 = 1.696 - (15.695 / log_Re_Dc)

    # Fanning friction factor f [-]
    term_re_part = Re_Dc ** F1
    term_pitch_part = (P_t / P_l) ** F2
    term_fin_part = (F_p / D_c) ** F3
    f = 0.0267 * term_re_part * term_pitch_part * term_fin_part

    # Core mass flux [kg/m2/s]
    G_c = m_dot / A_c

    # Frictional core pressure drop of the whole bank [Pa]
    DP_bank = f * (A_o / A_c) * (G_c ** 2) / (2 * rho)

    # Return total pressure drop scaled by series banks
    n_series = geom.get('n_series', 1)
    return n_series * DP_bank
