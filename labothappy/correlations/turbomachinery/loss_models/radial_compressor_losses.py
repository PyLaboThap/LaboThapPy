# -*- coding: utf-8 -*-
"""
Created on Mon Aug 25 09:04:20 2025

@author: Basile

Loss and slip correlations of the radial (centrifugal) compressor mean-line model.

Reference of the set (2026-12-24 rewrite): Meroni A, Zuhlsdorf B, Elmegaard B, Haglind F. Design of centrifugal
compressors for heat pump systems. Applied Energy 2018;232:139-156, Table 4, reproduced in Meroni A, PhD thesis,
DTU 2018 (DCAMM S251), Table 4.2 and Appendix C (eq. C.1-C.24). Original references are given in each function.

Conventions
- Angles in rad, measured from the MERIDIONAL direction, given as magnitudes (backsweep beta2b > 0).
- Every loss is a specific enthalpy rise [J/kg].
- Internal losses (incidence, skin friction, blade loading, clearance, mixing) lower the impeller exit total pressure;
  external losses (disc friction, recirculation) raise the work at constant pressure (Kovar et al., Energies
  2021;14:8545, sec. 3, after Oh et al. 1997). Meroni (thesis p. 154) counts the mixing loss as external; internal
  gives the measured work of the Eckardt impellers O and A (Basile 2026-12-24).
- Z: impeller blade number; with splitter blades, effective number Z_full + LR_splitter * Z_splitter (chosen by the
  caller; Meroni does not print how splitters enter each correlation).
"""

import numpy as np


#%% Slip factor

def slip_factor_wiesner(beta2b, Z, r1_r2):
    """
    Slip factor sigma [-] of the impeller exit (Wiesner, with the limit for large inlet-to-exit radius ratios).

    beta2b : impeller exit blade angle from the meridional direction [rad] (magnitude, 0 = radial blades)
    Z      : effective number of blades [-]
    r1_r2  : inlet to exit radius ratio [-]

    Reference: Wiesner FJ. A review of slip factors for centrifugal impellers. J Eng Power 1967;89(4):558-566,
    as written by Meroni (thesis) eq. C.21-C.24.
    Correction above the limit: sigma*(1 - ((r1/r2 - lim)/(1 - lim))**sqrt((90 - beta2b_deg)/10)). Meroni prints
    "1 - sigma_lim" in the denominator of C.24; Wiesner's form 1 - (r1/r2)_lim is used here (Basile, 2026-12-24).
    """
    beta2b_deg = np.degrees(beta2b)

    # Eq. C.21: Wiesner slip factor
    sigma = 1 - np.sqrt(np.cos(beta2b))/Z**0.7

    # Eq. C.22-C.23: limiting radius ratio
    sigma_star = np.sin(np.radians(19 + 0.2*(90 - beta2b_deg)))
    r1_r2_lim = (sigma - sigma_star)/(1 - sigma_star)

    # Eq. C.24: correction above the limit
    if r1_r2 > r1_r2_lim:
        exponent = np.sqrt((90 - beta2b_deg)/10)
        ratio = (r1_r2 - r1_r2_lim)/(1 - r1_r2_lim)
        sigma = sigma*(1 - ratio**exponent)

    return sigma


#%% Friction coefficient

def fanning_friction_coefficient(Re, k_s, d_h):
    """
    Fanning friction coefficient C_f [-] (= Darcy factor / 4) of a channel.

    Re  : Reynolds number based on d_h [-]
    k_s : surface roughness [m]
    d_h : hydraulic diameter [m]

    Darcy factor: laminar 64/Re below Re = 2300, Swamee-Jain explicit form of Colebrook above Re = 5000,
    linear in between. (Meroni uses a correlation of Schlichting adapted by Aungier, formula not printed; choice of
    Basile 2026-12-24: friction from Re instead of the fixed 0.004 of the former code.)
    """
    relative_roughness = k_s/d_h

    if Re < 2300:
        f_darcy = 64/Re
    elif Re < 5000:
        f_laminar = 64/2300
        f_turbulent = 0.25/np.log10(relative_roughness/3.7 + 5.74/5000**0.9)**2
        t = (Re - 2300)/(5000 - 2300)
        f_darcy = (1 - t)*f_laminar + t*f_turbulent
    else:
        f_darcy = 0.25/np.log10(relative_roughness/3.7 + 5.74/Re**0.9)**2

    return f_darcy/4


#%% Impeller geometry used by the losses

def impeller_blade_length(r1s, r1h, r2, b2, L_z, beta1bs, beta1bh, beta2b):
    """
    Mean blade length L_b [m] of the impeller (Jansen 1967), Meroni eq. C.4. BLADE angles [rad].
    """
    meridional_length = (np.pi/8)*(2*r2 - (r1s + r1h) - b2 + 2*L_z)
    angle_factor = 2/((np.cos(beta1bs) + np.cos(beta1bh))/2 + np.cos(beta2b))
    return meridional_length*angle_factor


def impeller_hydraulic_diameter(r1s, r1h, r2, b2, Z, beta1bs, beta2b):
    """
    Mean hydraulic diameter d_hb [m] of the impeller passage (Galvas 1973), Meroni eq. C.5. BLADE angles [rad].
    """
    hub_shroud_ratio = r1h/r1s

    # Exit term
    exit_term = 2*r2/(Z/(np.pi*np.cos(beta2b)) + 2*r2/b2)

    # Inlet term
    inlet_denominator = (2/(1 - hub_shroud_ratio)
                         + 2*Z/(np.pi*(1 + hub_shroud_ratio))
                         * np.sqrt(1 + np.tan(beta1bs)**2*(1 + hub_shroud_ratio**2/2)))
    inlet_term = 2*r1s/inlet_denominator

    return exit_term + inlet_term


#%% Impeller internal losses

def impeller_incidence_loss(w1, beta1, beta1_opt):
    """
    Incidence loss [J/kg] (Galvas 1973), Meroni eq. C.1-C.2.

    w1        : inlet relative velocity [m/s]
    beta1     : inlet relative flow angle [rad]
    beta1_opt : optimal flow angle [rad] = arctan(A1/A_th1 tan(beta1b)) (eq. C.1, computed by the caller)
    """
    return 0.5*w1**2*np.sin(abs(beta1_opt - beta1))**2


def impeller_skin_friction_loss(C_f, L_b, d_hb, w1, w_th, w2):
    """
    Skin friction loss [J/kg] (Galvas 1973; mean velocity of Aungier 1995), Meroni eq. C.3 and C.6.

    C_f  : Fanning friction coefficient [-]
    L_b  : blade length [m] (impeller_blade_length)
    d_hb : hydraulic diameter [m] (impeller_hydraulic_diameter)
    w1, w_th, w2 : relative velocities at the inlet, inducer throat and exit [m/s]
    """
    # Eq. C.6: mean relative velocity, the larger of the inlet and throat averages
    w_mean_inlet = np.sqrt((w1**2 + w2**2)/2)
    w_mean_throat = np.sqrt((w_th**2 + w2**2)/2)
    w_mean = max(w_mean_inlet, w_mean_throat)

    # Eq. C.3
    return 4*C_f*(L_b/d_hb)*w_mean**2


def impeller_diffusion_factor(w1s, w2, Dh_euler, u2, Z, r1s, r2, splitters):
    """
    Diffusion factor D_f [-] (Coppage et al. 1956) used by the blade loading and recirculation losses.

    w1s      : inlet shroud relative velocity [m/s]
    w2       : exit relative velocity [m/s]
    Dh_euler : Euler work [J/kg]
    u2       : exit blade speed [m/s]
    splitters: True when the impeller has splitter blades (c_df 0.6 instead of 0.75, Meroni eq. C.8)

    Form of Kovar et al. 2021 eq. 26 (W2/W1s in the first term); Meroni eq. C.7 prints W2/W1 there.
    """
    c_df = 0.6 if splitters else 0.75
    blade_term = Z/np.pi*(1 - r1s/r2) + 2*r1s/r2
    return 1 - w2/w1s + c_df*(Dh_euler/u2**2)*(w2/w1s)/blade_term


def impeller_blade_loading_loss(D_f, u2):
    """
    Blade loading loss [J/kg] (Coppage et al. 1956), Meroni eq. C.9. D_f: diffusion factor [-], u2 [m/s].
    """
    return 0.05*D_f**2*u2**2


def impeller_clearance_loss(eps_a, eps_r, b2, vu2, vm1, Z, r1s, r1h, r2, rho1, rho2):
    """
    Tip clearance loss [J/kg] (Jansen 1967), Meroni eq. C.10.

    eps_a, eps_r : axial and radial clearances [m]
    b2           : exit blade height [m]
    vu2          : exit absolute tangential velocity [m/s]
    vm1          : inlet absolute meridional velocity [m/s]
    rho1, rho2   : inlet and exit static densities [kg/m3]
    """
    eps_mean = (eps_a + eps_r)/2
    root_argument = (4*np.pi/(b2*Z)*(r1s**2 - r1h**2)/((r2 - r1s)*(1 + rho2/rho1))
                     * abs(vu2)*vm1)
    return 0.6*eps_mean/b2*abs(vu2)*np.sqrt(root_argument)


def impeller_mixing_loss(alpha2, v2, chi=0.15, b_star=1.0):
    """
    Jet-wake mixing loss [J/kg] (Johnston and Dean 1966; wake fit of Japikse 1996), Meroni eq. C.11-C.12.

    alpha2 : exit absolute flow angle [rad]
    v2     : exit absolute velocity [m/s]
    chi    : secondary flow mass fraction [-] (0.15 in Meroni Table 4.2; Japikse: 0.15-0.35)
    b_star : diffuser inlet width / impeller exit width [-]
    """
    # Eq. C.12: wake fraction from chi = 0.93 eps_w^2 + 0.07 eps_w
    eps_w = (-0.07 + np.sqrt(0.07**2 + 4*0.93*chi))/(2*0.93)

    # Eq. C.11
    angle_factor = 1/(1 + np.tan(alpha2)**2)
    width_factor = ((1 - eps_w - b_star)/(1 - eps_w))**2
    return angle_factor*width_factor*0.5*v2**2


#%% Impeller external losses (work at constant pressure)


def impeller_disc_friction_loss(rho1, rho2, u2, r2, mu2, eps_b, b2, m_dot):
    """
    Disc friction loss [J/kg] (Daily and Nece 1960), Meroni eq. C.13-C.15.

    rho1, rho2 : inlet and exit static densities [kg/m3]
    mu2        : exit viscosity [Pa s]
    eps_b      : backface clearance [m]
    m_dot      : mass flow [kg/s]
    """
    Re2 = rho2*u2*r2/mu2
    if Re2 < 3e5:
        K_f = 3.7*(eps_b/b2)**0.1/Re2**0.5
    else:
        K_f = 0.102*(eps_b/b2)**0.1/Re2**0.2
    rho_mean = (rho1 + rho2)/2
    return 0.25*rho_mean*u2**3*r2**2*K_f/m_dot


def impeller_recirculation_loss(alpha2, D_f, u2):
    """
    Recirculation loss [J/kg] (Oh et al. 1997), Meroni eq. C.16. alpha2 in rad (Meroni Table 4.2, note a).
    """
    return 8e-5*np.sinh(3.5*alpha2**3)*D_f**2*u2**2


#%% Vaned diffuser losses

def vaned_diffuser_incidence_loss(alpha3, alpha3b, v3):
    """
    Incidence loss of the vaned diffuser [J/kg] (Conrad et al. 1980), Meroni eq. C.17. ABSOLUTE flow (stator).

    alpha3  : absolute flow angle at the vane inlet [rad]
    alpha3b : vane inlet angle [rad]
    v3      : absolute velocity at the vane inlet [m/s]
    """
    return 0.6*np.sin(abs(alpha3 - alpha3b))**2*0.5*v3**2


def vaned_diffuser_friction_loss(C_f, vm_vd, r3, r5, alpha3b, alpha5b, o4, b4, o5, b5):
    """
    Friction loss of the vaned diffuser [J/kg] (Conrad et al. 1980), Meroni eq. C.18-C.20.

    C_f       : Fanning friction coefficient [-]
    vm_vd     : mean velocity in the vanes [m/s] = (C5 + max(C3, C4))/2 (eq. C.19, computed by the caller)
    r3, r5    : vane inlet and outlet radii [m]
    alpha3b, alpha5b : vane inlet and outlet angles [rad]
    o4, b4    : throat opening and width [m];  o5, b5: outlet opening and width [m]
    """
    blade_length = (r5 - r3)/np.cos((alpha3b + alpha5b)/2)
    hydraulic_diameter = o4*b4/(o4 + b4) + o5*b5/(o5 + b5)
    return 2*C_f*vm_vd**2*blade_length/hydraulic_diameter
