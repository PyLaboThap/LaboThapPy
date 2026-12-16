# -*- coding: utf-8 -*-
"""
Shell-side heat transfer coefficient of shell & tube heat exchangers, in the
(AS, geom, cond) formalism of the BPHE correlations.

cond : dictionary of the cell conditions built by the model (_cond_dict). The shell correlations read
       m_dot (flow of the whole side), mu, mu_w (optional: without it mu_w = mu), Pr, k, cp.
geom : geometry of the side: all the heat exchanger parameters (D_t_o, PR, D_s,
       B, theta, ...). n_parallel (optional, default 1) divides the flow rate.
"""

import warnings

import numpy as np

from labothappy.correlations.convection.pipe_HTC_correlation_bank import _sat_props
from labothappy.correlations.convection.BPHE_HTC_correlation_bank import BPHE_cooper_boiling_HTC
from labothappy.correlations.convection.correlation_warnings import ValidityRangeWarning
from labothappy.correlations.convection.correlation_warnings import AssumedParameterWarning
from labothappy.correlations.convection.correlation_warnings import FluidWarning

#%% GEOMETRY HELPERS

def s_max_kern(D_t_o, PR, D_s, B, theta): # Maximum flow section (m**2)
    """
    Input
    -----
    
    D_t_o         : Tube outside diameter [m]
    PR     : Tube PR (tube spacing/tube outside diameter) [-]
    D_s        : Shell inside diameter [m]
    B : Spacing between two baffles [m]
    theta     : Angle of tube layout [°]
    
    Output
    ------
    
    s_max : Maximum flow area in the tube bank [m^2]
    
    Reference
    ---------
    https://cheguide.com/heat_exchanger_rating.html
    
    """
    
    p_T = D_t_o * PR # Tube Pitch
    s_max = (D_s / p_T)*(p_T -  D_t_o) * B

    return s_max


def s_max(D_t_o, PR, D_s, D_OTL, B, theta): # Maximum flow section (m**2)
    """
    Input
    -----
    
    D_t_o         : Tube outside diameter [m]
    PR     : Tube PR (tube spacing/tube outside diameter) [-]
    D_s        : Shell inside diameter [m]
    D_OTL           : Outer tube limit diameter [m]
    B : Spacing between two baffles [m]
    theta     : Angle of tube layout [°]: 0 or 90 square inline, 45 square staggered, 60 triangular staggered
    
    Output
    ------
    
    s_max : Maximum flow area in the tube bank [m^2]
    
    Reference
    ---------
    https://cheguide.com/heat_exchanger_rating.html
    
    """
    
    p_T = D_t_o * PR
    
    # TODO: the three effective pitch factors below are kept from the previous version and are not
    #       verified; the labels of 45 and 60 were swapped in the previous version of this function.
    if theta == 0 or theta == 90: # Square inline tube arrangement
    
        p_T_eff = p_T
    
    elif theta == 45: # Square staggered tube arrangement
    
        p_T_eff = (2**(1/2))*p_T
    
    elif theta == 60: # Triangular staggered tube arrangement
    
        p_T_eff = (2/3**(1/2))*p_T
    
    else:
        raise ValueError("Tube arrangement shall be either square inline (theta = 0 or 90), "
                         "square staggered (theta = 45) or triangular staggered (theta = 60)")

    # (the bundle-to-shell gap term is not divided by p_T_eff: both terms are lengths)
    s_max = B * ((D_s - D_OTL) + (D_OTL - D_t_o)*(p_T - D_t_o)/p_T_eff)
    
    return s_max


def s_L(BC, D_s, n_t, D_t_o):
    """
    Input
    -----
    
    BC      : Baffle cut [% of the shell diameter]
    D_s        : Shell inside diameter [m]
    n_t         : Number of tubes [-]
    D_t_o         : Tube outside diameter [m]
    
    Output
    ------
    
    s_L : Flow area in the longitudinal shell direction (baffle window) [m^2]:
          the fraction BC of the shell section, minus the tubes in it (uniform tube density)
    
    Reference
    ---------
    https://cheguide.com/heat_exchanger_rating.html
    
    """
    return (BC/100)*(np.pi/4)*(D_s**2 - n_t*D_t_o**2)


def d_h(D_t_o, PR, theta): # Hydraulic diameter (m)
    """
    Input
    -----
    
    D_t_o         : Tube outside diameter [m]
    PR     : Tube PR (tube spacing/tube outside diameter) [-]
    theta     : Angle of tube layout [°]
    
    Output
    ------
    
    D_h : Flow Hydraulic diameter in tube banks [m]
    
    Reference
    ---------
    https://cheguide.com/heat_exchanger_rating.html
    
    """
    
    p_T = D_t_o * PR # Tube Pitch

    if theta == 0 or theta == 45 or theta == 90: # Squared tube arrangement
    
        D_h = 4*( (p_T**2 - np.pi*(D_t_o**2 / 4)) / (np.pi*D_t_o) )

    else:
    
        D_h = 2 * (3**(1/2) / np.pi) * (p_T**2 / D_t_o) - D_t_o
        
    return D_h

#%% KERN

def STHE_kern_shell_HTC(AS, geom, cond):
    """
    Kern shell-side heat transfer coefficient [W/(m^2 K)].

    cond : m_dot (flow of the whole side) [kg/s], mu, mu_w (optional) [Pa s], Pr, k [W/(m K)]
    geom : D_t_o, PR, D_s, B, theta; n_parallel (optional)

    Reference
    ---------
    Process Heat Transfer - D. Q. Kern
    """
    m_dot = cond['m_dot'] / geom.get('n_parallel', 1)        # flow rate per shell
    mu, Pr, k = cond['mu'], cond['Pr'], cond['k']
    mu_w = cond.get('mu_w', mu)

    S_T = s_max_kern(geom['D_t_o'], geom['PR'], geom['D_s'],
                     geom['B'], geom['theta'])          # m^2
    D_hydro = d_h(geom['D_t_o'], geom['PR'], geom['theta'])

    # Reynolds number on the equivalent diameter and the cross-flow mass velocity
    Re = (m_dot / S_T) * D_hydro / mu

    # McAdams (with baffles)
    Nu = 0.36 * Pr**(1/3) * Re**0.55 * (mu / mu_w)**0.14

    return Nu * k / D_hydro

#%% DONOHUE

def STHE_donohue_shell_HTC(AS, geom, cond):
    """
    Donohue shell-side heat transfer coefficient [W/(m^2 K)]. No viscosity correction.

    cond : m_dot (flow of the whole side) [kg/s], mu [Pa s], Pr, k [W/(m K)]
    geom : D_t_o, PR, D_s, B, theta, BC [%], n_t;
           n_parallel (optional)

    Reference
    ---------
    Process Heat Transfer - D. Q. Kern
    """
    m_dot = cond['m_dot'] / geom.get('n_parallel', 1)        # flow rate per shell
    mu, Pr, k = cond['mu'], cond['Pr'], cond['k']
    d_o = geom['D_t_o']

    # Cross-flow section (Kern) and longitudinal section (baffle window)
    S_T = s_max_kern(d_o, geom['PR'], geom['D_s'],
                     geom['B'], geom['theta'])          # m^2
    S_L = s_L(geom['BC'], geom['D_s'], geom['n_t'], d_o)   # m^2

    # Re = rho V_R d_o / mu with V_R = sqrt(V_L V_T) and V = m_dot / (rho S): the density cancels
    Re = m_dot * d_o / (mu * np.sqrt(S_T * S_L))

    Nu = 0.22 * Re**0.6 * Pr**0.33

    return Nu * k / d_o

#%% BELL-DELAWARE

def bell_delaware_coefs(layout_angle, Re):
    """

    Parameters
    ----------
    layout_angle : Tube layout angle
    Re : Reynolds number

    Returns
    -------
    a : coefficients
    b : coefficients
        
    Reference
    -------   
    https://cheguide.com/heat_exchanger_rating.html

    """
    # Define the breakpoints and corresponding 'a' and 'b' values
    breakpoints = [1, 10, 1e2, 1e3, 1e4, 1e5]
    
    if layout_angle == 0 or layout_angle == 90: # Squared Inline tube arrangement
        a_values = [
            [0.97, -0.667, 1.187, 0.37],
            [0.97, -0.667, 1.187, 0.37],
            [0.9, -0.631, 1.187, 0.37],
            [0.408, -0.46, 1.187, 0.37],
            [0.107, -0.266, 1.187, 0.37],
            [0.37, -0.395, 1.187, 0.37],
        ]
        
        b_values = [
            [35, -1, 6.3, 0.378],
            [35, -1, 6.3, 0.378],
            [32.1, -0.963, 6.3, 0.378],
            [6.09, -0.602, 6.3, 0.378],
            [0.0815, 0.022, 6.3, 0.378],
            [0.391, -0.148, 6.3, 0.378],
        ]
        
    elif layout_angle == 45: # Squared Staggered tube arrangement: 
        a_values = [
            [1.55, -0.667, 1.93, 0.5],
            [1.55, -0.667, 1.93, 0.5],
            [0.498, -0.656, 1.93, 0.5],
            [0.73, -0.5, 1.93, 0.5],
            [0.37, -0.396, 1.93, 0.5],
            [0.37, -0.396, 1.93, 0.5],
        ]   
        b_values = [
            [32, -1, 6.59, 0.52],
            [32, -1, 6.59, 0.52],
            [26.2, -0.913, 6.59, 0.52],
            [3.5, -0.476, 6.59, 0.52],
            [0.333, -0.136, 6.59, 0.52],
            [0.303, -0.126, 6.59, 0.52],
        ]
    
    elif layout_angle == 60: # Triangular Staggered tube arrangement
        a_values = [
            [1.4, -0.667, 1.45, 0.519],
            [1.4, -0.667, 1.45, 0.519],
            [1.36, -0.657, 1.45, 0.519],
            [0.593, -0.477, 1.45, 0.519],
            [0.321, -0.388, 1.45, 0.519],
            [0.321, -0.388, 1.45, 0.519],
        ]
        b_values = [
            [48, -1, 7, 0.5],
            [48, -1, 7, 0.5],
            [45.1, -0.973, 7, 0.5],
            [4.57, -0.476, 7, 0.5],
            [0.486, -0.152, 7, 0.5],
            [0.372, -0.123, 7, 0.5],
        ]
    
    else:
        raise ValueError("Tube arrangement shall be either square inline (theta = 0 or 90), "
                         "square staggered (theta = 45) or triangular staggered (theta = 60)")

    # Interpolate on the log scale
    log_Re = np.log10(Re)
    log_breakpoints = np.log10(breakpoints)
    
    a = np.zeros_like(a_values[0])
    b = np.zeros_like(b_values[0])
    
    for i in range(len(a)):
        a[i] = np.interp(log_Re, log_breakpoints, [a_values[j][i] for j in range(len(a_values))])
        b[i] = np.interp(log_Re, log_breakpoints, [b_values[j][i] for j in range(len(b_values))])
    
    return a, b


def STHE_bell_delaware_shell_HTC(AS, geom, cond):
    """
    Bell-Delaware shell-side heat transfer coefficient [W/(m^2 K)].

    cond : m_dot (flow of the whole side) [kg/s], mu, mu_w (optional) [Pa s], cp [J/(kg K)], Pr
    geom : D_t_o, PR, D_s, D_OTL, B, theta, BC [%],
           delta_TB, delta_BS, n_t, N_strips, L_t, TS_t, B_i, B_o;
           n_parallel (optional)

    References
    -------
    https://cheguide.com/heat_exchanger_rating.html

    + 

    https://fr.scribd.com/document/351507985/Shell-and-Tube-HX

    theta : 
        30° or 60° (depends on definition) - Clean fluid (laminar + turbulent) (best for compactness)
        45° - Fouled + Laminar
        0 or 90° - Fouled + Turbulent (best for maintenance)
    """
    m_dot_shell = cond['m_dot'] / geom.get('n_parallel', 1)  # flow rate per shell
    mu, cp, Pr = cond['mu'], cond['cp'], cond['Pr']
    mu_w = cond.get('mu_w', mu)
    p = geom                                                  # geometry (all the heat exchanger parameters)

    "1) HTC"
    
    "1.1) Ideal HTC"

    # Effective sections and hydraulic diameter
    S_m = s_max(p['D_t_o'], p['PR'], p['D_s'], p['D_OTL'], p['B'], p['theta']) # m^2
    
    # Transversal to tube Flow speed and Reynolds number
    G_s = m_dot_shell/S_m
    
    Re = G_s*(p['D_t_o']/mu)
        
    # Coefficients required for modelling tube bank flow
    a_vec, b_vec = bell_delaware_coefs(p['theta'], Re)
    a = a_vec[2]/(1+0.14*Re**a_vec[3])
    j_i = a_vec[0]*(1.33/p['PR'])**a * Re**a_vec[1]
        
    # Ideal Tube bank heat transfer coefficient
    h_id = j_i * cp * (m_dot_shell/S_m) * (Pr)**(-2/3) * (mu/mu_w)**0.14 
        
    "1.2) Correction factor for Baffle Window Flow : J_c"
    
    # Diameter effectively covered by the tube
    D_CTL = p['D_OTL'] - p['D_t_o']
    
    theta_CTL = 2*np.arccos((p['D_s'] * (1 - 2*p['BC']/100))/D_CTL)
    F_w = (theta_CTL - np.sin(theta_CTL))/(2*np.pi)
    F_c = 1 - 2*F_w
    
    J_c = 0.55 + 0.72*F_c
    
    "1.3) Correction factor for Baffle Leakage : J_l"
    theta_ds = 2*np.arccos(1-2*(p['BC']/100))
    
    # Clearances (tube to baffle and shell to baffle)
    S_tb = (np.pi/4)*((p['D_t_o'] + p['delta_TB'])**2 - p['D_t_o']**2)*p['n_t']*(1-F_w) # delta_TB - max - 0.794 mm in TEMA stdrads and between 0.397 mm 
    S_sb = 0.00436 * p['D_s'] * p['delta_BS'] * (180/np.pi) * (2*np.pi - theta_ds) # - L_sb = 2 mm if D_s < 0.4m and = 1.6 + 0.004*D_s
    
    r_L = (S_sb + S_tb)/S_m
    r_S = S_sb /(S_sb + S_tb)

    J_l = 0.44*(1-r_S) + (1 - 0.44*(1-r_S))*np.e**(-2.2*r_L)
        
    "1.4) Correction factor for Bundle Bypass effects : J_b"
    
    # Tube pitch
    P_T = p['D_t_o']*p['PR']

    # Tube pitch relative to the flow    
    if p['theta'] == 0 or p['theta'] == 90: # Square inline tube arrangement
        P_p = P_T # for 90° layout
    elif p['theta'] == 60: # Triangular staggered tube arrangement
        P_p = P_T * (3**(0.5)/2) 
    elif p['theta'] == 45: # Square staggered tube arrangement
        P_p = P_T / (2**(0.5)) 
    else:
        raise ValueError(f"Unknown theta {p['theta']!r}: 0 or 90, 45 or 60.")
    
    # Number of effective tube rows crossed between two baffles
    N_tcc = (p['D_s']/P_p)*(1 - 2*p['BC']/100)
    
    # Number of sealing strips
    N_ss = p['N_strips']
    
    # Sealing strips ratio
    r_ss = N_ss/N_tcc

    if r_ss > 0.5:
        J_b = 1
    else:
        # Bypass flow area
        S_b = p['B'] * (p['D_s'] - p['D_OTL'] - p['D_t_o']/2) # TODO: check the - D_t_o/2
        
        if Re < 100:
            C_j = 1.35
        else:
            C_j = 1.25
            
        J_b = np.e**(-C_j*(S_b / S_m)*(1 - (2*r_ss)**(1/3)))
    
    "1.5) Correction factor for adverse temperature gradient : J_r"
    
    # Effective number of baffles
    N_B = 1 + int((p['L_t'] - p['TS_t'] - p['B_i'] - p['B_o']) / p['B'])
    
    # Number of effective tube rows crossed in the main flow region ?
    N_tcw = (0.8/P_p)*(p['D_s']*(p['BC']/100) - ((p['D_s']-(p['D_OTL']-p['D_t_o']))/2))
            
    if Re >= 100:
        J_r = 1
    else:
        N_C = (N_tcw + N_tcc)*(1 + N_B)
        J_rl = (10/N_C)**0.18   

        if Re <= 20:
            J_r = J_rl
        else:
            J_r = J_rl + (20-Re)*(J_rl - 1)/80


    "1.6) Correction factor for unequal baffle spacing : J_s"
    
    if Re >= 100:
        n1 = 0.6
    else:
        n1 = 1/3
        
    J_s = ((N_B-1)+(p['B_i']/ p['B'])**(1-n1) + (p['B_o']/p['B'])**(1-n1))/((N_B-1)+(p['B_i']/p['B']) + (p['B_o']/p['B']))
    
    "1.7) Final Heat Transfer Coefficient"
    
    h = h_id*J_c*J_l*J_b*J_r*J_s

    return h

#%% SHELL-SIDE BOILING (pool boiling on the tubes, no bundle factor)

def STHE_mostinski_boiling_HTC(AS, geom, cond):
    """
    Nucleate pool boiling heat transfer coefficient on the shell side of a shell & tube
    evaporator using the Mostinski reduced-pressure corresponding states method.

    Parameters
    ----------
    AS : CoolProp abstract state object
        Fluid property provider.
    geom : dict
        Geometry dictionary (not used by this method, required for interface consistency).
    cond : dict
        Condition dictionary containing:
        - p : saturation pressure [Pa]
        - q : local heat flux on the outer tube surface [W/m^2]

    Returns
    -------
    h : float
        Boiling heat transfer coefficient [W/(m^2 K)].

    Reference
    ---------
    Mostinski, I.L. (1963) Application of the rule of corresponding states for the calculation
    of heat transfer and critical heat flux. Teploenergetika 4, 66 (English abstract:
    Br. Chem. Eng. 8(8), 586, 1963). As presented in Cao, E. (2009) Heat Transfer in Process
    Engineering, McGraw-Hill, and in Serth, R.W. (2014) Process Heat Transfer, 2nd ed.,
    Academic Press.

    Implementation follows the independent implementation in the ht library (C. Bell),
    ht.boiling_nucleic.Montinsky (heat-flux form), which cites the references above. The
    constant 0.00417 requires the critical pressure in kPa (some sources write 3.7e-5 or
    3.596e-5 with p_crit in Pa).

    Validity
    --------
    Single tube / pool boiling; NO tube-bundle factor is applied (the bundle effect of kettle
    reboilers is not included: labothappy limitation).
    Independent of geometry, mass flux, and quality (geom, cond['x'] not used).
    """
    # 1) Read saturation pressure and local heat flux from conditions dictionary
    p_sat = cond['p']
    q = cond['q']

    # 2) Obtain critical pressure from the abstract state and compute reduced pressure
    p_crit = AS.p_critical()
    p_red = p_sat / p_crit

    # 3) Check that the reduced pressure is within the valid range ]0, 1[
    if not 0.0 < p_red < 1.0:
        raise ValueError(f"Mostinski: reduced pressure {p_red:.3f} outside ]0, 1[.")

    # 4) Check that the heat flux is finite and strictly positive
    if not (np.isfinite(q) and q > 0.0):
        raise ValueError(f"Mostinski: heat flux q = {q} must be finite and > 0.")

    # 5) Convert critical pressure from Pa to kPa
    p_crit_kPa = p_crit / 1000.0

    # 6) Compute the pressure factor F_p as a function of reduced pressure
    term_one = 1.8 * p_red**0.17
    term_two = 4.0 * p_red**1.2
    term_three = 10.0 * p_red**10
    F_p = term_one + term_two + term_three

    # 7) Compute the nucleate boiling heat transfer coefficient
    h = 0.00417 * p_crit_kPa**0.69 * q**0.7 * F_p

    # 8) Return the heat transfer coefficient
    return h
# VDI Heat Atlas 2010, H2 Table 1, column alpha_0,exp (update 2009), fluids without superscript d/f
_ALPHA_0_GORENFLO = {
    'methane': 7200.0,
    'ethylene': 4200.0,
    'ethane': 4600.0,
    'propylene': 4200.0,
    'n-propane': 4300.0,
    'n-butane': 3600.0,
    'isobutane': 3700.0,
    'n-pentane': 3300.0,
    'isopentane': 3200.0,
    'n-hexane': 3200.0,
    'cyclohexane': 3000.0,
    'n-heptane': 2900.0,
    'methanol': 5400.0,
    'ethanol': 4350.0,
    'acetone': 3300.0,
    'carbondioxide': 5500.0,
    'r23': 4800.0,
    'r32': 5000.0,
    'r125': 4400.0,
    'r134a': 4200.0,
    'r143a': 4700.0,
    'r152a': 4600.0,
    'r227ea': 4100.0,
    'r507a': 4200.0,
    'water': 5600.0,
    'ammonia': 7000.0,
}


def STHE_gorenflo_boiling_HTC(AS, geom, cond):
    """
    Nucleate pool boiling heat transfer coefficient on the outer surface of a single tube
    (shell side of a shell & tube evaporator, no tube-bundle factor) using the VDI Heat Atlas
    method of Gorenflo (2010).

    Parameters
    ----------
    AS : CoolProp AbstractState
        CoolProp abstract state object for property evaluation.
    geom : dict
        Geometry dictionary containing:
        - Ra : arithmetic mean roughness of the heated surface [m]
          (optional, default 0.4e-6 m = VDI reference Ra_0, with an AssumedParameterWarning).
        - b_wall : thermal effusivity (k rho c)^0.5 of the wall material [W s^0.5 / (m^2 K)]
          (optional, default copper 35350, with an AssumedParameterWarning).
    cond : dict
        Condition dictionary containing:
        - p : saturation pressure [Pa].
        - q : local heat flux on the outer tube surface [W/m^2].

    Returns
    -------
    h : float
        Nucleate pool boiling heat transfer coefficient on the outer tube surface [W/(m^2 K)],
        defined with the mean wall superheat (Eq. 1 of H2).

    Reference
    ---------
    Gorenflo, D., Kenning, D. (2010) H2 Pool Boiling. In: VDI Heat Atlas, 2nd ed., Springer,
    Berlin Heidelberg, pp. 757-792, doi:10.1007/978-3-540-77877-6_34. Section 3 (Nucleate
    boiling of pure substances), Eqs. (5), (6), (6a), (6b), (7), (7a), (7b), (8), (9a), (9b),
    (9c), Table 1.

    Fluids: alpha_0 from Table 1 (alpha_0,exp, update 2009) for the fluids of _ALPHA_0_GORENFLO,
    otherwise from Eq. (8) with CoolProp properties. Water: Eqs. (6b), (7b). Cryogenic fluids
    (N2, O2, Ar, Ne, H2): former equations of Fig. 8 (not updated). All other fluids: updated
    Eqs. (6a), (7a). Helium: not covered (ValueError).

    Accuracy & Validity
    -------------------
    - Accuracy: alpha_0,calc within about +-10 % mean deviation (+-15 % for fluids not updated).
    - q must stay well below the critical heat flux (not checked).
    - Single horizontal tube, no bundle effect.
    - Validity limits checked: reduced pressure p_red <= 0.9, pressure p >= 1.0e4 Pa,
      roughness Ra within [0.1e-6, 10e-6] m, wall effusivity b_wall <= b_Cu.

    Definitions
    -----------
    - q = heat flux on the outer tube surface (per unit outer area), local.
    - p = saturation pressure.
    - properties for Eq. (8) evaluated at p* = 0.1 (not at the operating pressure).
    """
    # 1) Read saturation pressure and local heat flux, obtain critical pressure and fluid name
    p = cond['p']
    q = cond['q']
    p_crit = AS.p_critical()
    p_red = p / p_crit
    fluid = AS.fluid_names()[0].lower()

    # Helium check
    if fluid == 'helium':
        raise ValueError("Gorenflo: helium is not covered (reference heat flux 1 kW/m^2).")

    # Check reduced pressure range and heat flux finiteness/positivity
    if not 0.0 < p_red < 1.0:
        raise ValueError(f"Gorenflo: reduced pressure p_red = {p_red:.3f} outside ]0, 1[.")
    if not (np.isfinite(q) and q > 0.0):
        raise ValueError(f"Gorenflo: heat flux q = {q} must be finite and > 0.")

    # 2) Reference heat transfer coefficient alpha_0 [W/(m^2 K)]
    if fluid in _ALPHA_0_GORENFLO:
        alpha_0 = _ALPHA_0_GORENFLO[fluid]
    else:
        p_ref = 0.1 * p_crit
        # Eq. (8): properties at the reference pressure p* = 0.1 (cond overrides not used: they
        # belong to the operating pressure)
        ref_props = _sat_props(AS, p_ref)
        rho_l = ref_props['rho_l']
        rho_v = ref_props['rho_v']
        h_lv = ref_props['h_lv']
        T_sat = ref_props['T_sat']
        sigma = ref_props['sigma']
        if sigma is None:
            raise ValueError(f"Gorenflo: no surface tension for fluid '{fluid}'.")
        dp_dT = h_lv / (T_sat * (1.0 / rho_v - 1.0 / rho_l))
        P_f = dp_dT / sigma
        P_f_um = P_f * 1e-6
        alpha_0 = 3.58e3 * (P_f_um ** 0.6)

    # 3) Exponent n and pressure function F_p (three fluid groups)
    if fluid == 'water':
        # Water: Eq. (6b) and Eq. (7b)
        n = 0.9 - 0.3 * (p_red ** 0.15)
        F_p = 1.73 * (p_red ** 0.27) + (6.1 + 0.68 / (1.0 - p_red ** 2)) * (p_red ** 2)
    elif fluid in ('nitrogen', 'oxygen', 'argon', 'neon', 'hydrogen'):
        # Cryogenic fluids: former equations, not updated (H2 Fig. 8)
        n = 0.9 - 0.3 * (p_red ** 0.3)
        F_p = 1.2 * (p_red ** 0.27) + (2.5 + 1.0 / (1.0 - p_red)) * p_red
    else:
        # All other fluids: updated Eq. (6a) and Eq. (7a)
        n = 0.95 - 0.3 * (p_red ** 0.3)
        F_p = 0.7 * (p_red ** 0.2) + 4.0 * p_red + 1.4 * p_red / (1.0 - p_red)

    # 4) Heat flux function F_q (Eq. 6)
    q_0 = 20000.0
    F_q = (q / q_0) ** n

    # 5) Wall function F_W (Eqs. 9a, 9b, 9c)
    Ra_0 = 0.4e-6
    b_Cu = 35350.0

    if 'Ra' in geom:
        Ra = geom['Ra']
    else:
        Ra = Ra_0
        warnings.warn(
            "Gorenflo: geom['Ra'] not given, Ra = 0.4 um (VDI reference) assumed",
            AssumedParameterWarning
        )

    if 'b_wall' in geom:
        b_wall = geom['b_wall']
    else:
        b_wall = b_Cu
        warnings.warn(
            "Gorenflo: geom['b_wall'] not given, copper wall assumed (F_WM = 1); "
            "steel walls give lower values (about x 0.62 for mild steel)",
            AssumedParameterWarning
        )

    F_WR = (Ra / Ra_0) ** (2.0 / 15.0)
    F_WM = (b_wall / b_Cu) ** 0.5
    F_W = F_WR * F_WM

    # 6) Eq. (5): nucleate pool boiling heat transfer coefficient
    h = alpha_0 * F_q * F_p * F_W

    # Validity checks (single ValidityRangeWarning collecting problems)
    out = []
    if p_red > 0.9:
        out.append(f"Reduced pressure p_red = {p_red:.4f} > 0.9 (upper limit of Eqs. 6-7).")
    if p < 1.0e4:
        out.append(f"Pressure p = {p:.1f} Pa < 1.0e4 Pa (recommended lower limit 0.1 bar).")
    if not (0.1e-6 <= Ra <= 10e-6):
        out.append(f"Roughness Ra = {Ra:.2e} m outside valid range [0.1e-6, 10e-6] m.")
    if b_wall > b_Cu:
        out.append(f"Wall effusivity b_wall = {b_wall:.1f} > b_Cu = {b_Cu} W s^0.5/(m^2 K).")

    if out:
        warnings.warn("Gorenflo validity range exceeded: " + " ".join(out), ValidityRangeWarning)

    return h


# Stephan & Abdelsalam (1980), fluids of Figs. 6-8
_SA_HYDROCARBONS = (
    'n-pentane', 'n-heptane', 'n-hexane', 'ethanol', 'methanol',
    'benzene', 'acetone'
)
_SA_CRYOGENIC = (
    'helium', 'hydrogen', 'neon', 'nitrogen', 'argon', 'oxygen', 'methane',
    'ethane', 'ethylene'
)
_SA_REFRIGERANTS = (
    'ammonia', 'r40', 'r21', 'r113', 'r114', 'r13', 'carbondioxide',
    'rc318', 'isobutane', 'r11', 'r12', 'r22', 'n-propane', 'n-butane'
)


def STHE_stephan_abdelsalam_boiling_HTC(AS, geom, cond):
    """
    Nucleate POOL boiling heat transfer coefficient on the outer surface of a tube
    (shell side of a shell & tube evaporator, single tube, NO tube-bundle factor),
    correlations of Stephan & Abdelsalam (1980).

    Parameters
    ----------
    AS : CoolProp AbstractState
        CoolProp abstract state object for property evaluation. Pure fluids only.
    geom : dict
        Geometry dictionary containing:
        - fluid_group : str, optional
            One of 'water', 'hydrocarbon', 'cryogenic', 'refrigerant', 'general'.
            If absent: automatic choice from the fluid name (see Fluid groups below).
        - R_p : float, optional
            Mean roughness of the heating surface according to DIN 4762 (NOT Ra) [m].
            If absent: R_p = 1e-6 m (the value of the paper's data base) and an
            AssumedParameterWarning is emitted.
        - b_wall : float, optional
            Thermal effusivity (k rho c)^0.5 of the heater surface material
            [W s^0.5/(m^2 K)]. Same key and default as Gorenflo. Used ONLY by the
            cryogenic equation. If absent (and group is 'cryogenic'):
            b_wall = 35350 (copper at room temperature) and an AssumedParameterWarning
            is emitted.
    cond : dict
        Condition dictionary containing:
        - p : saturation pressure [Pa]
        - q : local heat flux on the outer tube surface [W/m^2]
        Optional overrides passed to `_sat_props(AS, p, cond)`:
        - mu_l : liquid dynamic viscosity [Pa s]
        - k_l : liquid thermal conductivity [W/(m K)]
        - sigma : surface tension [N/m]

    Returns
    -------
    h : float
        Nucleate pool boiling heat transfer coefficient on the outer tube surface
        [W/(m^2 K)], defined as alpha = q / (T_w - T_sat) (paper nomenclature).
        Heat-flux form (q given). Fully developed nucleate pool boiling on horizontal
        surfaces, saturated liquid, single tube / pool: NO tube-bundle factor, no
        subcooling, q must stay below the critical heat flux (not checked).

    Reference
    ---------
    Stephan, K., Abdelsalam, M. (1980) Heat-transfer correlations for natural
    convection boiling. Int. J. Heat Mass Transfer 23(1), 73-87,
    doi:10.1016/0017-9310(80)90140-4.
    Eqs. (6) water, (7) hydrocarbons, (8) cryogenic fluids, (9) refrigerants,
    (10) all substances; dimensionless numbers p. 82; break-off diameter in the
    nomenclature; roughness factor p. 84.
    ht.boiling_nucleic.Stephan_Abdelsalam (C. Bell) was used as an independent
    check for Eqs. (7), (9), (10) only: its code computes X3 with the enthalpy
    of evaporation instead of c_p T_sat (paper p. 82), which changes Eqs. (6)
    and (8).

    Properties
    ----------
    Saturated liquid and vapour at p (bulk saturation state, not wall temperature),
    obtained from `_sat_props(AS, p, cond)`. Thermal diffusivity of the liquid:
    a_l = k_l / (rho_l * cp_l) [m^2/s]. ALL quantities in SI units (J, not kJ:
    the nomenclature of the paper says kJ, but the J values reproduce the
    constants c1 and c4 of the paper's Figs. 5 and 8).

    Fluid groups (automatic choice, lower-case CoolProp name)
    ---------------------------------------------------------
    Rules, in this order:
    1. if len(AS.fluid_names()) > 1: ValueError "Stephan_Abdelsalam: pure fluids only".
    2. if geom has 'fluid_group': use it (ValueError if not one of the five names).
    3. 'water' -> 'water'; name in a tuple -> that group.
    4. otherwise, name starting with 'r' followed by a digit (e.g. 'r134a',
       'r245fa', 'r1234yf') -> 'refrigerant' AND a FluidWarning
       "Stephan_Abdelsalam: <name> is not in the data base of the paper,
       refrigerant equation (9) used".
    5. otherwise -> 'general' AND a FluidWarning
       "Stephan_Abdelsalam: <name> not classified, general equation (10) used".

    Contact angle beta [deg] (paper p. 78: values assumed by the authors)
    ---------------------------------------------------------
    water 45; hydrocarbons 35; refrigerants 35; cryogenic fluids 1.
    For the group 'general': the angle of the fluid's own group if the fluid
    is water or is in one of the three tuples; otherwise 35 (no extra warning:
    the FluidWarning of rule 5 is enough).

    Equations (paper)
    -----------------
    1. Laplace constant: b = (2 sigma / (g (rho_l - rho_v)))^0.5 [m], g = 9.81 m/s^2.
    2. Bubble break-off diameter: d = 0.0146 * beta * b [m], beta in DEGREES.
       (The nomenclature prints 0.146: misprint; 0.0146 = Fritz, and 0.0146
       reproduces Figs. 5 and 8.)
    3. Dimensionless numbers (paper p. 82):
       X1 = q d / (k_l T_sat)
       X2 = a_l^2 rho_l / (sigma d)
       X3 = cp_l T_sat d^2 / a_l^2
       X4 = h_lv d^2 / a_l^2
       X5 = rho_v / rho_l
       X6 = (mu_l / rho_l) / a_l          (= nu'/a' = liquid Prandtl number)
       X9 = (rho c lambda)_wall / (rho_l cp_l k_l) = b_wall^2 / (rho_l cp_l k_l)
            (cryogenic only)
       X13 = (rho_l - rho_v) / rho_l
    4. Nusselt number Nu = alpha d / k_l, by group:
       water       Eq. (6):  Nu = 0.246e7 X1^0.673 X4^-1.58 X3^1.26 X13^5.22
       hydrocarbon Eq. (7):  Nu = 0.0546 (X5^0.5 X1)^0.67 X13^-4.33 X4^0.248
       cryogenic   Eq. (8):  Nu = 4.82 X1^0.624 X9^0.117 X5^0.257 X3^0.374 X4^-0.329
       refrigerant Eq. (9):  Nu = 207 X1^0.745 X5^0.581 X6^0.533
       general     Eq. (10): Nu = 0.23 X1^0.674 X5^0.297 X4^0.371 X13^-1.73 X2^0.35
       (Eq. 10 uses X4 = h_lv d^2/a^2, NOT X3, as printed in the paper.)
    5. alpha = Nu k_l / d.
    6. Roughness (p. 84): alpha is multiplied by (R_p / 1e-6)^0.133 (R_p in um in
       the paper, valid 0.1 <= R_p <= 10 um; the equations correspond to R_p = 1 um).
    7. Return h = alpha [W/(m^2 K)].

    Accuracy (mean absolute error given by the paper)
    -------------------------------------------------
    water 11.3 %, hydrocarbons 12.2 %, cryogenic 14.3 %, refrigerants 10.57 %,
    general 22.3 %. The paper recommends the individual equations rather than
    Eq. (10).

    Data base
    ---------
    2806 data points of 72 papers (Table 1), 0.0001 <= p/p_c <= 0.97.

    Validity checks
    ---------------
    - ValueError: p_red = p / AS.p_critical() not in ]0, 1[; q not finite or <= 0.
    - One ValidityRangeWarning collecting all problems (message prefix
      "Stephan_Abdelsalam validity range exceeded: "):
      * p_red outside the range of the group (paper, below each equation):
        water 1e-4 .. 0.886; hydrocarbon 5.7e-3 .. 0.9; cryogenic 4e-3 .. 0.97;
        refrigerant 3e-3 .. 0.78; general 1e-4 .. 0.97.
      * R_p outside [0.1e-6, 10e-6] m.
    """
    # 1) Read saturation pressure and local heat flux, obtain critical pressure and fluid name
    p = cond['p']
    q = cond['q']
    p_crit = AS.p_critical()
    p_red = p / p_crit
    fluid_names = AS.fluid_names()
    if len(fluid_names) > 1:
        raise ValueError("Stephan_Abdelsalam: pure fluids only")
    fluid = fluid_names[0].lower()

    # Check reduced pressure range and heat flux finiteness/positivity
    if not 0.0 < p_red < 1.0:
        raise ValueError(f"Stephan_Abdelsalam: reduced pressure p_red = {p_red:.3f} "
                         f"outside ]0, 1[.")
    if not (np.isfinite(q) and q > 0.0):
        raise ValueError(f"Stephan_Abdelsalam: heat flux q = {q} must be finite and > 0.")

    # 2) Determine fluid group
    valid_groups = ('water', 'hydrocarbon', 'cryogenic', 'refrigerant', 'general')
    if 'fluid_group' in geom:
        fluid_group = geom['fluid_group']
        if fluid_group not in valid_groups:
            raise ValueError(f"Stephan_Abdelsalam: geom['fluid_group'] = {fluid_group!r} "
                             f"not one of {valid_groups}")
    else:
        # Automatic choice
        if fluid == 'water':
            fluid_group = 'water'
        elif fluid in _SA_HYDROCARBONS:
            fluid_group = 'hydrocarbon'
        elif fluid in _SA_CRYOGENIC:
            fluid_group = 'cryogenic'
        elif fluid in _SA_REFRIGERANTS:
            fluid_group = 'refrigerant'
        elif fluid[0] == 'r' and len(fluid) > 1 and fluid[1].isdigit():
            fluid_group = 'refrigerant'
            warnings.warn(
                f"Stephan_Abdelsalam: {fluid} is not in the data base of the paper, "
                f"refrigerant equation (9) used",
                FluidWarning
            )
        else:
            fluid_group = 'general'
            warnings.warn(
                f"Stephan_Abdelsalam: {fluid} not classified, general equation (10) used",
                FluidWarning
            )

    # 3) Contact angle beta [deg] (paper p. 78)
    if fluid_group == 'water':
        beta = 45.0
    elif fluid_group == 'hydrocarbon':
        beta = 35.0
    elif fluid_group == 'refrigerant':
        beta = 35.0
    elif fluid_group == 'cryogenic':
        beta = 1.0
    else:  # general
        if fluid == 'water':
            beta = 45.0
        elif fluid in _SA_HYDROCARBONS:
            beta = 35.0
        elif fluid in _SA_CRYOGENIC:
            beta = 1.0
        elif fluid in _SA_REFRIGERANTS:
            beta = 35.0
        else:
            beta = 35.0

    # 4) Obtain saturation properties at pressure p
    sat_props = _sat_props(AS, p, cond)
    rho_l = sat_props['rho_l']
    rho_v = sat_props['rho_v']
    cp_l = sat_props['cp_l']
    k_l = sat_props['k_l']
    mu_l = sat_props['mu_l']
    h_lv = sat_props['h_lv']
    T_sat = sat_props['T_sat']
    sigma = sat_props['sigma']
    if sigma is None:
        raise ValueError(f"Stephan_Abdelsalam: no surface tension for fluid '{fluid}'.")

    # Thermal diffusivity of the liquid
    a_l = k_l / (rho_l * cp_l)

    # 5) Laplace constant b [m] (paper nomenclature)
    g = 9.81
    b = (2.0 * sigma / (g * (rho_l - rho_v))) ** 0.5

    # 6) Bubble break-off diameter d [m] (paper nomenclature, Fritz form)
    # Nomenclature prints 0.146: misprint; 0.0146 = Fritz, reproduces Figs. 5 and 8
    d = 0.0146 * beta * b

    # 7) Dimensionless numbers (paper p. 82)
    X1 = q * d / (k_l * T_sat)
    X2 = (a_l ** 2) * rho_l / (sigma * d)
    X3 = cp_l * T_sat * (d ** 2) / (a_l ** 2)
    X4 = h_lv * (d ** 2) / (a_l ** 2)
    X5 = rho_v / rho_l
    X6 = (mu_l / rho_l) / a_l  # = liquid Prandtl number
    X13 = (rho_l - rho_v) / rho_l

    # X9 only for cryogenic group (needs b_wall)
    if fluid_group == 'cryogenic':
        if 'b_wall' in geom:
            b_wall = geom['b_wall']
        else:
            b_wall = 35350.0  # copper at room temperature
            warnings.warn(
                "Stephan_Abdelsalam: geom['b_wall'] not given, copper (room temperature) "
                "assumed; the paper uses the wall properties at the saturation temperature",
                AssumedParameterWarning
            )
        X9 = (b_wall ** 2) / (rho_l * cp_l * k_l)
    else:
        X9 = None  # not used

    # 8) Nusselt number by group
    if fluid_group == 'water':
        # Eq. (6)
        Nu = 0.246e7 * (X1 ** 0.673) * (X4 ** -1.58) * (X3 ** 1.26) * (X13 ** 5.22)
    elif fluid_group == 'hydrocarbon':
        # Eq. (7)
        Nu = 0.0546 * ((X5 ** 0.5) * X1) ** 0.67 * (X13 ** -4.33) * (X4 ** 0.248)
    elif fluid_group == 'cryogenic':
        # Eq. (8)
        Nu = (4.82 * (X1 ** 0.624) * (X9 ** 0.117) * (X5 ** 0.257) *
              (X3 ** 0.374) * (X4 ** -0.329))
    elif fluid_group == 'refrigerant':
        # Eq. (9)
        Nu = 207.0 * (X1 ** 0.745) * (X5 ** 0.581) * (X6 ** 0.533)
    else:  # general
        # Eq. (10) - uses X4 = h_lv d^2/a^2, NOT X3
        Nu = (0.23 * (X1 ** 0.674) * (X5 ** 0.297) * (X4 ** 0.371) *
              (X13 ** -1.73) * (X2 ** 0.35))

    # 9) Heat transfer coefficient alpha = Nu * k_l / d
    alpha = Nu * k_l / d

    # 10) Roughness correction (paper p. 84)
    # R_p in um in the paper, valid 0.1 <= R_p <= 10 um; equations correspond to R_p = 1 um
    if 'R_p' in geom:
        R_p = geom['R_p']
    else:
        R_p = 1.0e-6  # 1 um, the value of the paper's data base
        warnings.warn(
            "Stephan_Abdelsalam: geom['R_p'] not given, R_p = 1 um (data base of the paper) "
            "assumed",
            AssumedParameterWarning
        )
    roughness_factor = (R_p / 1.0e-6) ** 0.133
    alpha = alpha * roughness_factor

    # 11) Validity checks (single ValidityRangeWarning collecting problems)
    out = []

    # Reduced pressure ranges per group (paper, below each equation)
    if fluid_group == 'water':
        p_red_min, p_red_max = 1e-4, 0.886
    elif fluid_group == 'hydrocarbon':
        p_red_min, p_red_max = 5.7e-3, 0.9
    elif fluid_group == 'cryogenic':
        p_red_min, p_red_max = 4e-3, 0.97
    elif fluid_group == 'refrigerant':
        p_red_min, p_red_max = 3e-3, 0.78
    else:  # general
        p_red_min, p_red_max = 1e-4, 0.97

    if not (p_red_min <= p_red <= p_red_max):
        out.append(f"Reduced pressure p_red = {p_red:.4f} outside group range "
                   f"[{p_red_min:.4f}, {p_red_max:.4f}].")

    # Roughness range
    if not (0.1e-6 <= R_p <= 10e-6):
        out.append(f"Roughness R_p = {R_p:.2e} m outside valid range [0.1e-6, 10e-6] m.")

    if out:
        warnings.warn("Stephan_Abdelsalam validity range exceeded: " + " ".join(out),
                      ValidityRangeWarning)

    # 12) Return h = alpha [W/(m^2 K)]
    return alpha


#%% TWO-PHASE : SHELL-SIDE CONDENSATION AND BUNDLE BOILING

def STHE_rose_kern_condensing_HTC(AS, geom, cond):
    """
    Mean condensation heat transfer coefficient on the outer surface of the tubes
    of a horizontal tube bundle (shell-side condensation, vapour in downward/cross
    flow) at cell conditions, using the single-tube Rose / Fujii / Nusselt
    correlations times the Kern inundation factor.

    Parameters
    ----------
    AS : CoolProp AbstractState
        CoolProp abstract state object for property evaluation.
    geom : dict
        Geometry dictionary containing:
        - D_t_o : Tube outside diameter [m]
        - PR : Tube pitch-to-diameter ratio [-]
        - D_s : Shell inside diameter [m]
        - B : Spacing between baffles [m]
        - theta : Angle of tube layout [deg] (0, 45 or 90 for square, others for triangular)
        - N_rows : Number of tube rows in a column (optional) [-]
        - n_parallel : Number of parallel paths (optional, default 1) [-]
    cond : dict
        Condition dictionary containing:
        - m_dot : Flow rate of the whole shell side [kg/s]
        - p : Pressure [Pa]
        - x : Vapour quality [-]
        - T_w : Wall temperature [K]

    Returns
    -------
    h : float
        Mean condensation heat transfer coefficient [W/(m^2 K)] based on the
        outer tube surface area (pi * D * L), bundle-averaged (inundation included).

    References
    ----------
    - Bonneau, Josset, Melot, Auvity (2019), Synthesis of heat transfer correlations
      for condensation outside horizontal tube bundles, Nuclear Engineering and Design 349,
      doi 10.1016/j.nucengdes.2019.04.005, section 4 (recommendations); equation numbers
      below are those of Bonneau 2019.
    - Rose, J.W. (1984), Int. J. Heat Mass Transfer 27(1), 39-47.
    - Fujii et al. (1979), as given by Bonneau 2019 Eq. 70.
    - Nusselt, W. (1916), VDI-Z. 60, 541-546, 569-575.
    - Kern, D.Q. (1958), inundation factor N^(-1/6), as given by Bonneau 2019 Eq. 110.

    Validity
    --------
    - Fluids: steam and refrigerants (Bonneau 2019 database).
    - Rose single-tube correlations: F < 1e3 (gravity-controlled domain for F > 1e3).
    - See Bonneau 2019 section 4 for detailed validity limits.

    Definitions
    -----------
    - Nu and Re evaluated on the tube outer diameter (D_t_o = D).
    - Liquid properties evaluated at saturation temperature via _sat_props.
    - dT = T_sat - T_w.
    - U = G * x / rho_v, where G is the mass flux on the Kern cross-flow area
      at the shell centre line (labothappy assumption).
    - Inundation (labothappy assumption): without geom['N_rows'], the tubes of each vertical
      column are counted from D_s, the pitch and the layout (square 0: vertical pitch p,
      column spacing p; rotated square 45: sqrt(2) p, p / sqrt(2); triangular: sqrt(3) p, p / 2)
      and the Kern factor N^(-1/6) is averaged over the columns, weighted by their tube count.
    """
    # 1) Retrieve geometry and flow conditions
    m_dot = cond['m_dot']
    n_parallel = geom.get('n_parallel', 1)
    m_dot_shell = m_dot / n_parallel
    
    D_t_o = geom['D_t_o']
    PR = geom['PR']
    D_s = geom['D_s']
    B = geom['B']
    theta = geom['theta']
    
    S = s_max_kern(D_t_o, PR, D_s, B, theta)
    G = m_dot_shell / S
    
    x = cond['x']
    if x < 0.0 or x > 1.0:
        warnings.warn(f"Vapour quality x = {x} outside [0, 1], clipping to bounds.",
                      ValidityRangeWarning)
        x = np.clip(x, 0.0, 1.0)
        
    g = 9.81

    # 2) Obtain saturation properties at pressure p
    s = _sat_props(AS, cond['p'], cond)
    rho_l = s['rho_l']
    mu_l = s['mu_l']
    k_l = s['k_l']
    cp_l = s['cp_l']
    Pr_l = s['Pr_l']
    rho_v = s['rho_v']
    mu_v = s['mu_v']
    h_lv = s['h_lv']
    T_sat = s['T_sat']

    # 3) Temperature difference and check
    dT = T_sat - cond['T_w']
    if dT <= 0.0:
        raise ValueError(f"No condensation possible: dT = {dT} K <= 0.")

    # 4) Vapour velocity approaching the tubes
    U = G * x / rho_v

    # 5) Dimensionless groups (Bonneau nomenclature p. 2, liquid properties)
    Ja = cp_l * dT / h_lv
    H = Ja / Pr_l
    R = np.sqrt(rho_l * mu_l / (rho_v * mu_v))
    P = (Pr_l / Ja) * (rho_v / rho_l)
    Re_t = rho_l * U * D_t_o / mu_l
    Fr = U**2 / (g * D_t_o)
    
    if U <= 0.0:
        F = np.inf
    else:
        F = Pr_l / (Fr * Ja)

    # 6) Single-tube Nusselt number Nu_1 = h_1 * D / k_l
    D = D_t_o
    if U <= 0.0 or F > 1000.0:
        # a) Nusselt Eq. 12 (gravity-controlled)
        Nu_1 = 0.728 * (rho_l**2 * g * D**3 * h_lv / (mu_l * k_l * dT))**0.25
    elif P > 10.0:
        # b) Fujii Eq. 70
        chi = 0.90 * (1.0 + 1.0 / (R * H))**(1.0 / 3.0)
        Nu_1 = (chi**4.0 + 0.276 * F)**0.25 * Re_t**0.5
    elif P <= F / 8.0:
        # c) Rose Eq. 90
        numerator = 0.9 * (1.0 + 1.0 / (R * H))**(1.0 / 3.0) + 0.728 * F**0.5
        denominator = (1.0 + 3.44 * F**0.5 + F)**0.25
        Nu_1 = (numerator / denominator) * Re_t**0.5
    else:
        # d) Rose Eq. 94
        pressure_term = (1.0 + 1.81 * P)**0.209
        numerator = 0.636 * pressure_term * (1.0 + 1.0 / (R * H))**(1.0 / 3.0) + 0.728 * F**0.5
        denominator = (1.0 + 3.51 * F**0.53 + F)**0.25
        Nu_1 = (numerator / denominator) * Re_t**0.5

    h_1 = Nu_1 * k_l / D

    # 7) Inundation factor (Kern Eq. 110)
    if 'N_rows' in geom:
        F_inund = geom['N_rows']**(-1.0 / 6.0)
    else:
        p_val = PR * D_t_o
        if theta == 0 or theta == 90:
            s_v = p_val
            s_c = p_val
        elif theta == 45:
            s_v = np.sqrt(2.0) * p_val
            s_c = p_val / np.sqrt(2.0)
        else:
            s_v = np.sqrt(3.0) * p_val
            s_c = p_val / 2.0

        R_c = (D_s - D_t_o) / 2.0
        
        sum_numerator = 0.0
        sum_denominator = 0.0
        j = 0
        while j * s_c <= R_c:
            X = j * s_c
            n_j = np.floor(2.0 * np.sqrt(R_c**2 - X**2) / s_v) + 1.0
            if j == 0:
                sum_numerator = sum_numerator + n_j * n_j**(-1.0 / 6.0)
                sum_denominator = sum_denominator + n_j
            else:
                sum_numerator = sum_numerator + 2.0 * n_j * n_j**(-1.0 / 6.0)
                sum_denominator = sum_denominator + 2.0 * n_j
            j = j + 1
            
        F_inund = sum_numerator / sum_denominator

    # 8) Mean heat transfer coefficient over the bundle
    h = h_1 * F_inund

    return h


def STHE_shah_bundle_boiling_HTC(AS, geom, cond):
    """
    Local boiling heat transfer coefficient on the outer surface of tubes in a horizontal
    plain-tube bundle (shell-side flow boiling / kettle and flooded evaporators) [W/m2/K].

    Parameters
    ----------
    AS : CoolProp abstract state object
        Fluid property provider.
    geom : dict
        Geometry dictionary containing:
        - D_t_o : tube outside diameter [m]
        - PR : tube pitch / tube outside diameter [-]
        - D_s : shell inside diameter [m]
        - B : central baffle spacing [m]
        - theta : angle of tube layout [°] (0, 45 or 90 = square, 60 = triangular)
        - n_parallel : optional, number of parallel shells [-] (default 1)
    cond : dict
        Condition dictionary containing:
        - m_dot : total mass flow rate on the shell side [kg/s]
        - p : saturation pressure [Pa]
        - x : local (cell mean) vapour quality [-]
        - q : local heat flux on the outer tube surface [W/m^2]

    Returns
    -------
    h : float
        Local boiling heat transfer coefficient on the nominal outer area [W/(m^2 K)].

    Reference
    ---------
    Shah, M.M. (2017), A correlation for heat transfer during boiling on bundles of horizontal
    plain and enhanced tubes, International Journal of Refrigeration 78, doi 10.1016/j.ijrefrig.
    2017.03.010, Eqs. 13-20 (modified correlation, section 3.2).
    Cooper, M.G. (1984), Advances in Heat Transfer 16, 157-239 (h_cooper).

    Validity Range (Shah 2017 Table 1)
    ---------------------------------
    p_red : 0.005 - 0.2866
    G : 0.15 - 1391 kg/(m^2 s)
    q : 1e3 - 1e6 W/m^2
    x : 0 - 0.98
    D : 3e-3 - 25.4e-3 m
    PR : 1.17 - 2.0
    Re_L : 7 - 52117
    Database: 2173 data points, 12 fluids (water, ammonia, R-11, R-12, R-22, R-113,
    R-134a, R-236fa, R-410A, R-507A, isobutane, n-pentane; Shah 2017 Table 1).
    Mean absolute deviation 15.2 %.

    Definitions
    -----------
    Re_L = G * D / mu_l (all mass as liquid, tube OD).
    Bo and Fr are defined with G (labothappy: Kern cross-flow area at shell centre line).
    All fluid properties are evaluated at saturation temperature corresponding to pressure p.
    q is the heat flux on the outer tube surface.
    x is the local (cell mean) vapour quality.
    h_cooper is the Cooper (1984) original pool boiling heat transfer coefficient using M^-0.5
    and roughness term through the existing library function BPHE_cooper_boiling_HTC.
    """
    # 1) Shell-side mass flux and geometry definitions
    m_dot_shell = cond['m_dot'] / geom.get('n_parallel', 1)
    S = s_max_kern(geom['D_t_o'], geom['PR'], geom['D_s'],
                     geom['B'], geom['theta'])
    G = m_dot_shell / S
    x = cond['x']
    D = geom['D_t_o']
    g = 9.81

    # Check quality bounds
    if x < 0.0 or x > 1.0:
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: quality x = {x} outside [0, 1]. Clipped.",
                      ValidityRangeWarning)
        x = np.clip(x, 0.0, 1.0)

    # 2) Validate heat flux
    q = abs(cond['q'])
    if not np.isfinite(q) or q <= 0.0:
        raise ValueError(f"STHE_shah_bundle_boiling_HTC: heat flux q = {q} must be finite and > 0.")

    # 3) Compute Cooper pool boiling heat transfer coefficient before saturation properties
    cond_cooper = dict(cond)
    cond_cooper['q'] = q
    h_cooper = BPHE_cooper_boiling_HTC(AS, geom, cond_cooper)

    # 4) Obtain saturation properties and critical pressure
    p_critical = AS.p_critical()
    p_red = cond['p'] / p_critical
    sat_props = _sat_props(AS, cond['p'], cond)
    rho_l = sat_props['rho_l']
    mu_l = sat_props['mu_l']
    k_l = sat_props['k_l']
    Pr_l = sat_props['Pr_l']
    h_lv = sat_props['h_lv']

    # 5) Dimensionless numbers: Boiling number, Froude number, and modified Y parameter (Eq. 13)
    Bo = q / (G * h_lv)
    Fr = (G ** 2) / ((rho_l ** 2) * g * D)
    Y = Bo * (Fr ** 0.3)

    # 6) Plain tube factor
    F_pb = 1.0

    # Liquid-only Reynolds number (Eq. 20), also used in the validity check
    Re_L = G * D / mu_l

    # 7) High-Y branch (Eq. 14)
    if Y > 0.008:
        h = F_pb * h_cooper

    # 8) Low-Y branch (Y <= 0.008): maximum of Eq. 14, Eq. 20, Eq. 15, and Eq. 16
    else:
        # Eq. 14: h_14
        h_14 = F_pb * h_cooper

        # Liquid-only coefficient (Eq. 20)
        h_LT = 0.21 * (Re_L ** 0.62) * (Pr_l ** 0.4) * k_l / D

        # Eq. 15: phi0 components (Eqs. 17, 18, 19)
        phi_17 = 443.0 * (Bo ** 0.65) * F_pb
        phi_18 = 31.0 * (Bo ** 0.33) * F_pb
        phi_19 = 1.0
        phi0 = max(phi_17, phi_18, phi_19)
        h_15 = phi0 * h_LT

        # Eq. 16 (only if x > 0)
        if x > 0.0:
            Z = (((1.0 - x) / x) ** 0.8) * (p_red ** 0.4)
            phi = 2.3 / ((Z ** 0.08) * (Fr ** 0.22))
            h_16 = phi * h_LT
            h = max(h_14, h_15, h_16)
        else:
            h = max(h_14, h_15)

    # 9) Validity checks (Shah 2017 Table 1)
    if not (0.005 <= p_red <= 0.2866):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: reduced pressure p_red = {p_red:.4f} "
                      f"is outside validity range [0.005, 0.2866].", ValidityRangeWarning)
    if not (0.15 <= G <= 1391.0):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: mass flux G = {G:.2f} kg/(m^2 s) "
                      f"is outside validity range [0.15, 1391].", ValidityRangeWarning)
    if not (1e3 <= q <= 1e6):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: heat flux q = {q:.1f} W/m^2 "
                      f"is outside validity range [1e3, 1e6].", ValidityRangeWarning)
    if not (0.0 <= x <= 0.98):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: quality x = {x:.3f} "
                      f"is outside validity range [0, 0.98].", ValidityRangeWarning)
    if not (3e-3 <= D <= 25.4e-3):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: tube OD D = {D:.5f} m "
                      f"is outside validity range [3e-3, 25.4e-3].", ValidityRangeWarning)
    if not (1.17 <= geom['PR'] <= 2.0):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: pitch ratio = {geom['PR']:.2f} "
                      f"is outside validity range [1.17, 2.0].", ValidityRangeWarning)
    if not (7.0 <= Re_L <= 52117.0):
        warnings.warn(f"STHE_shah_bundle_boiling_HTC: liquid Reynolds number Re_L = {Re_L:.1f} "
                      f"is outside validity range [7, 52117].", ValidityRangeWarning)

    # Return final heat transfer coefficient
    return h
