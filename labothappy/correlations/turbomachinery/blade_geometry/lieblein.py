"""
Reference (minimum-loss) incidence and deviation of compressor cascades by Lieblein's rules, NASA SP-36 chapter VI,
and the camber and setting of a NACA 65-(C_l0)10 section that gives a required turning at that reference point.
Used for the de-swirl stator of the axial turbine when the inlet angle is below the 30 deg of NACA RM L51G31.

Source: Lieblein, "Experimental flow in two-dimensional cascades", chapter VI of NASA SP-36 (Johnsen & Bullock ed.,
"Aerodynamic design of axial-flow compressors", 1965, NTRS 19650013744; page numbers of the book):
  - p. 186-187, eq. 57 and Figs. 124-125: angles from the tangents to the mean camber line at the edges,
        air turning  delta_beta = beta1 - beta2 = phi + i - delta;
    the 65-(A10) mean line (infinite slope at the edges) is replaced by its EQUIVALENT CIRCULAR ARC, through the
    leading edge, the trailing edge and the point of maximum camber at mid-chord (Fig. 125); Fig. 126 gives the
    equivalent camber phi versus the isolated-airfoil design lift coefficient C_l0;
  - p. 193-199, eqs. 261-262, Figs. 137, 138, 142: reference incidence
        i = i0 + n phi,  i0 = (K_i)_sh (K_i)_t (i0)_10;
  - p. 210-219, eqs. 268-271, Figs. 161-164, 172: reference deviation
        delta = delta0 + m phi  (eq. 268),  m = m_sigma=1 / sigma^b  (eq. 269, alternative form),
        delta0 = (K_delta)_sh (K_delta)_t (delta0)_10;
  - p. 222, eq. 274: camber for a required turning at the reference point
        phi = (delta_beta - (i0 - delta0)) / (1 - m + n);
  - p. 215, eq. 272: blade-chord angle (stagger, from the axial direction) of a circular-arc blade
        gamma = beta1 - i - phi / 2;
  - shape factors (K)_sh: 1.0 for the 65-series (p. 222); (K)_t = 1 at t/c = 0.10 (Figs. 142, 172; "preliminary",
    from limited data, p. 216);
  - p. 71, eq. 54: diffusion factor D = (1 - V2/V1) + delta_V_theta / (2 sigma V1); p. 211: D above about
    0.62 indicates boundary-layer separation in the data of Fig. 165.
Range (what the charts are): the deduced curves come from the low-speed 65-(A10) data of NACA RM L51G31 (ref. 39:
beta1 30 to 70 deg, sigma 0.5 to 1.5) and were EXTRAPOLATED by Lieblein to beta1 = 0 .. 70 deg and sigma = 0.4 .. 2.0
(p. 195: "caution should be exercised in any further extrapolation"; n at beta1 = 0 is "an arbitrary fairing";
the extrapolation of m to beta1 = 0 is guided by the guide-vane data of ref. 213, p. 211). Low-speed rules: no
Mach number effect on the reference incidence of thick-nose blades over the Mach range of the data (p. 200,
Figs. 143-144), little effect on the deviation up to the limiting Mach number (p. 216-217); blade-chord Reynolds
number of about 2.5e5 and above (p. 216). This module raises ValueError outside the charts (beta1 in [0, 70] deg,
[5, 70] deg for delta0 (Fig. 161 not readable below), sigma in [0.4, 2.0], t/c in [0, 0.12]) and flags
(extrapolated_by_Lieblein) and warns inside the charts but outside the measured range.

Angles in degrees, cascade convention of SP-36: beta1, beta2 from the axial direction, positive turning beta1 - beta2
> 0 towards the axis (decelerating cascade). Negative angles (other tangential sense) are handled by symmetry.
"""

import warnings

import numpy as np
from scipy.interpolate import PchipInterpolator

from . import lieblein_cascade_data as _data

BETA1_MEASURED = (30.0, 70.0)    # RM L51G31 (ref. 39 of SP-36 chapter VI)
SIGMA_MEASURED = (0.5, 1.5)


def _family(table, sigmas, xs, beta1, sigma, what):
    """PCHIP along each digitized curve, then linear between the two neighbouring solidity curves."""
    if not xs[0] <= beta1 <= xs[-1]:
        raise ValueError(f"Lieblein (NASA SP-36) {what}: beta1 = {beta1:.2f} deg outside the chart "
                         f"[{xs[0]}, {xs[-1]}]")
    if not sigmas[0] <= sigma <= sigmas[-1]:
        raise ValueError(f"Lieblein (NASA SP-36) {what}: solidity {sigma:.3f} outside the chart "
                         f"[{sigmas[0]}, {sigmas[-1]}]")
    j = int(np.searchsorted(sigmas, sigma))
    if j < len(sigmas) and sigmas[j] == sigma:
        return float(PchipInterpolator(xs, table[sigmas[j]])(beta1))
    s0, s1 = sigmas[j - 1], sigmas[j]
    w = (sigma - s0)/(s1 - s0)
    return float((1 - w)*PchipInterpolator(xs, table[s0])(beta1) + w*PchipInterpolator(xs, table[s1])(beta1))


def i0_10(beta1, sigma):
    """(i0)_10 [deg], zero-camber reference incidence, 10 % thick 65-series (SP-36 Fig. 137)."""
    return _family(_data.I0_10, _data.SIGMAS, _data.BETA1, beta1, sigma, "(i0)10, Fig. 137")


def n_slope(beta1, sigma):
    """n [-], slope of the reference incidence with camber (SP-36 Fig. 138; negative)."""
    return _family(_data.N_SLOPE, _data.SIGMAS, _data.BETA1, beta1, sigma, "n, Fig. 138")


def delta0_10(beta1, sigma):
    """(delta0)_10 [deg], zero-camber reference deviation, 10 % thick 65-series (SP-36 Fig. 161)."""
    return _family(_data.DELTA0_10, _data.SIGMAS, _data.BETA1_DELTA0, beta1, sigma, "(delta0)10, Fig. 161")


def m_slope(beta1, sigma):
    """m [-], slope of the reference deviation with camber, 65-(A10) as equivalent circular arc (SP-36 Fig. 162)."""
    return _family(_data.M_SLOPE, _data.SIGMAS_M, _data.BETA1, beta1, sigma, "m, Fig. 162")


def m_rule_269(beta1, sigma):
    """m = m_sigma=1 / sigma^b (SP-36 eq. 269, Figs. 163 and 164): alternative form of m_slope (checks)."""
    if not _data.BETA1[0] <= beta1 <= _data.BETA1[-1]:
        raise ValueError(f"Lieblein (NASA SP-36) eq. 269: beta1 = {beta1:.2f} deg outside [0, 70]")
    m1 = float(PchipInterpolator(_data.BETA1, _data.M_SIGMA1)(beta1))
    b = float(PchipInterpolator(_data.BETA1, _data.B_EXP)(beta1))
    return m1/sigma**b


def _thickness(table, t_c, what):
    if not _data.T_C[0] <= t_c <= _data.T_C[-1]:
        raise ValueError(f"Lieblein (NASA SP-36) {what}: t/c = {t_c:.4f} outside the chart [0, 0.12]")
    return float(PchipInterpolator(_data.T_C, table)(t_c))


def Ki_t(t_c):
    """(K_i)_t [-], thickness correction of the zero-camber incidence (SP-36 Fig. 142; 1 at t/c = 0.10)."""
    return _thickness(_data.KI_T, t_c, "(K_i)_t, Fig. 142")


def Kd_t(t_c):
    """(K_delta)_t [-], thickness correction of the zero-camber deviation (SP-36 Fig. 172; 1 at t/c = 0.10)."""
    return _thickness(_data.KD_T, t_c, "(K_delta)_t, Fig. 172")


def reference_incidence(beta1, sigma, phi, t_c=0.10, K_sh=1.0):
    """Reference (minimum-loss) incidence i = (K_i)_sh (K_i)_t (i0)_10 + n phi [deg] (SP-36 eqs. 261-262)."""
    return K_sh*Ki_t(t_c)*i0_10(beta1, sigma) + n_slope(beta1, sigma)*phi


def reference_deviation(beta1, sigma, phi, t_c=0.10, K_sh=1.0):
    """Reference deviation delta = (K_delta)_sh (K_delta)_t (delta0)_10 + m phi [deg] (SP-36 eqs. 268, 271)."""
    return K_sh*Kd_t(t_c)*delta0_10(beta1, sigma) + m_slope(beta1, sigma)*phi


def equivalent_camber(Cl0):
    """
    Camber phi [deg] of the equivalent circular arc of the NACA a = 1.0 mean line of design lift coefficient C_l0
    (SP-36 Figs. 125-126): arc through the edges and the mid-chord point of maximum camber
    y_max / c = C_l0 ln(2) / (4 pi) (mean line a = 1.0, NACA Report 824 eq. 6 at x = c/2), tan(phi / 4) = 2 y_max / c.
    """
    return float(np.degrees(4*np.arctan(2*Cl0*np.log(2)/(4*np.pi))))


def Cl0_from_equivalent_camber(phi):
    """Inverse of equivalent_camber: C_l0 of the a = 1.0 mean line whose equivalent arc has camber phi [deg]."""
    return float(np.tan(np.radians(phi)/4)*4*np.pi/(2*np.log(2)))


def diffusion_factor(beta1, beta2, sigma, vx_ratio=1.0):
    """
    Diffusion factor D = (1 - V2/V1) + delta_V_theta / (2 sigma V1) (SP-36 eq. 54) of a cascade with flow angles
    beta1 -> beta2 [deg, from axial] and axial velocity ratio V_x2 / V_x1 = vx_ratio.
    """
    b1, b2 = np.radians(beta1), np.radians(beta2)
    v2_v1 = vx_ratio*np.cos(b1)/np.cos(b2)
    dvt_v1 = np.sin(b1) - vx_ratio*np.cos(b1)*np.tan(b2)
    return float(1 - v2_v1 + dvt_v1/(2*sigma))


def lieblein_design(beta1, beta2, sigma, t_c=0.10, K_sh=1.0):
    """
    Camber and setting of a NACA 65-(C_l0) cascade of thickness t_c at Lieblein's reference (minimum-loss) point for
    the flow angles beta1 -> beta2 [deg, from axial] at solidity sigma (SP-36 eq. 274, then eqs. 261-262, 268-271,
    272): equivalent circular-arc camber phi, reference incidence i and deviation delta, metal angles
    kappa1 = beta1 - i and kappa2 = beta2 - delta, stagger gamma = kappa1 - phi/2 (eq. 272; the chord of the
    equivalent arc is the chord of the section, Fig. 125), C_l0 of the a = 1.0 mean line with that equivalent camber
    and alpha = beta1 - gamma (angle between the inlet flow and the chord, as naca65_design). Negative angles (other
    tangential sense) are handled by symmetry: phi, i, delta, delta_beta are those of the positive frame; kappa1,
    kappa2, stagger, alpha carry the sign of beta1.
    Raises ValueError outside the charts (module docstring) or for a turning that needs a negative camber.
    Returns a dict with the values above, D (eq. 54, constant axial velocity) and extrapolated_by_Lieblein
    (beta1 or sigma outside the measured range of RM L51G31, see the module docstring).
    """
    sgn = 1.0 if beta1 >= 0 else -1.0
    b1, b2 = sgn*beta1, sgn*beta2
    dbeta = b1 - b2
    i0 = K_sh*Ki_t(t_c)*i0_10(b1, sigma)
    d0 = K_sh*Kd_t(t_c)*delta0_10(b1, sigma)
    m, n = m_slope(b1, sigma), n_slope(b1, sigma)
    phi = (dbeta - (i0 - d0))/(1 - m + n)
    if phi < 0:
        raise ValueError(f"Lieblein (NASA SP-36) eq. 274: turning {dbeta:.2f} deg needs a negative camber "
                         f"({phi:.2f} deg) at beta1 = {b1:.1f} deg, sigma = {sigma:.3f}")
    i, delta = i0 + n*phi, d0 + m*phi
    k1, k2 = b1 - i, b2 - delta
    gamma = k1 - phi/2
    extrap = not (BETA1_MEASURED[0] <= b1 <= BETA1_MEASURED[1] and SIGMA_MEASURED[0] <= sigma <= SIGMA_MEASURED[1])
    if extrap:
        warnings.warn("Lieblein (NASA SP-36) charts used outside the measured range of RM L51G31 (beta1 30-70 deg, "
                      "sigma 0.5-1.5): values extrapolated by Lieblein (SP-36 p. 195, 'caution')", stacklevel=2)
    return dict(phi=phi, Cl0=Cl0_from_equivalent_camber(phi), i=i, delta=delta, i0=i0, delta0=d0, m=m, n=n,
                kappa1=sgn*k1, kappa2=sgn*k2, stagger=sgn*gamma, alpha=sgn*(b1 - gamma), delta_beta=dbeta,
                D=diffusion_factor(b1, b2, sigma), beta1=beta1, beta2=beta2, sigma=sigma, t_c=t_c,
                extrapolated_by_Lieblein=extrap)
