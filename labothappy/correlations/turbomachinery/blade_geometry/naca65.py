"""
NACA 65-series compressor blade sections (a = 1.0 mean line + 65-010 thickness) and their cascade setting from the
low-speed cascade data of NACA RM L51G31. Used for the de-swirl stator of the axial turbine (decelerating cascade).

Sources (copies and page images in Claude Logs/tmp/blade_geometry_sources_2026-12-17):
[1] Abbott, von Doenhoff & Stivers, "Summary of airfoil data", NACA Report 824 (1945):
    - p. 4-5, eq. 1-4: the cambered section is obtained by laying off the thickness PERPENDICULAR to the mean line,
          x_u = x - y_t sin(theta), y_u = y_c + y_t cos(theta), x_l = x + y_t sin(theta), y_l = y_c - y_t cos(theta),
      tan(theta) = dy_c/dx; for mean lines with a finite load at the leading edge the slope at x/c = 0.005 is used
      at the leading edge (p. 5);
    - p. 82: NACA 65-010 basic thickness form (ordinates, leading-edge radius 0.687 % c);
    - p. 97: NACA mean line a = 1.0, c_li = 1 (ordinates and slopes; all values scale with c_li, p. 6).
      The ordinates follow eq. 6 of the report (p. 6) for a = 1: y_c/c = -c_li/(4 pi) [x ln x + (1 - x) ln(1 - x)],
      dy_c/dx = c_li/(4 pi) ln((1 - x)/x) (x = x/c); checked against the table of p. 97 in the tests.
[2] Herrig, Emery & Erwin, "Systematic two-dimensional cascade tests of NACA 65-series compressor blades at low
    speeds", NACA RM L51G31 (1951):
    - p. 7 and Table I: blade sections = 65-010 thickness on the a = 1.0 mean line, camber C_l0 (isolated-airfoil
      design lift coefficient, first digit(s) after the dash in tenths: 65-810 is C_l0 = 0.8); the tests used the
      65(216)-010 form combined with y = 0.0015 x (Table I, first column, finite trailing edge), "considered
      interchangeable" with the derived 65-010 (Table I, second column = [1] p. 82);
    - Figures 108 to 111: design angle of attack and design turning versus camber, inlet angle, solidity
      (digitized in naca65_cascade_data.py).
Angles (cascade convention of [2]): beta_1, beta_2 flow angles from the axial direction; alpha = angle between
the inlet flow and the chord; turning theta = beta_1 - beta_2; stagger (chord from the axial direction)
gamma = beta_1 - alpha.

Coordinates: chord-based section with the leading edge at (0, 0) and the trailing edge at (c, 0); the cascade
section is rotated by the stagger, x axial (downstream), y tangential in the sense where a positive flow angle
has a positive tangential velocity.
"""

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from . import naca65_cascade_data as _data

# Stations x [% c] of the thickness tables ([1] p. 82, [2] Table I)
X_THICKNESS = (0.0, 0.5, 0.75, 1.25, 2.5, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
               55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0, 100.0)
# Half thickness y_t [% c]
THICKNESS_FORMS = {
    # NACA Report 824 p. 82 = RM L51G31 Table I second column (zero trailing-edge thickness), L.E. radius 0.687 % c
    "65-010": ((0.0, 0.772, 0.932, 1.169, 1.574, 2.177, 2.647, 3.040, 3.666, 4.143, 4.503, 4.760, 4.924, 4.996,
                4.963, 4.812, 4.530, 4.146, 3.682, 3.156, 2.584, 1.987, 1.385, 0.810, 0.306, 0.0), 0.687),
    # RM L51G31 Table I first column (sections of the cascade tests; 0.150 % c at the trailing edge), L.E. radius
    # 0.666 % c
    "65(216)-010+0.0015x": ((0.0, 0.752, 0.890, 1.124, 1.571, 2.222, 2.709, 3.111, 3.746, 4.218, 4.570, 4.824,
                             4.982, 5.057, 5.029, 4.870, 4.570, 4.151, 3.627, 3.038, 2.451, 1.847, 1.251, 0.749,
                             0.354, 0.150), 0.666),
}
# Mean line a = 1.0, c_li = 1 ([1] p. 97): x [% c], y_c [% c], dy_c/dx (used by the tests)
MEAN_LINE_A1_TABLE = (
    (0.0, 0.0, None), (0.5, 0.250, 0.42120), (0.75, 0.350, 0.38875), (1.25, 0.535, 0.34770),
    (2.5, 0.930, 0.29155), (5.0, 1.580, 0.23430), (7.5, 2.120, 0.19995), (10.0, 2.585, 0.17485),
    (15.0, 3.365, 0.13805), (20.0, 3.980, 0.11030), (25.0, 4.475, 0.08745), (30.0, 4.860, 0.06745),
    (35.0, 5.150, 0.04925), (40.0, 5.355, 0.03225), (45.0, 5.475, 0.01595), (50.0, 5.515, 0.0),
    (55.0, 5.475, -0.01595), (60.0, 5.355, -0.03225), (65.0, 5.150, -0.04925), (70.0, 4.860, -0.06745),
    (75.0, 4.475, -0.08745), (80.0, 3.980, -0.11030), (85.0, 3.365, -0.13805), (90.0, 2.585, -0.17485),
    (95.0, 1.580, -0.23430), (100.0, 0.0, None))
# Slope taken at the leading and trailing edges ([1] p. 5: slope of the mean line at x/c = 0.005)
X_EDGE_SLOPE = 0.005
T_C_TABLE = 0.10   # thickness ratio of the tabulated forms


def mean_line_a1(x, Cl0):
    """Ordinate y_c/c and slope dy_c/dx of the a = 1.0 mean line ([1] eq. 6 with a = 1), x = x/c in [0, 1].
    The slope is taken at x/c = 0.005 (resp. 0.995) closer to the edges ([1] p. 5)."""
    x = np.asarray(x, dtype=float)
    xc = np.clip(x, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(xc > 0, xc*np.log(np.where(xc > 0, xc, 1.0)), 0.0) \
            + np.where(xc < 1, (1 - xc)*np.log(np.where(xc < 1, 1 - xc, 1.0)), 0.0)
    y_c = -Cl0/(4*np.pi)*term
    xs = np.clip(xc, X_EDGE_SLOPE, 1 - X_EDGE_SLOPE)
    slope = Cl0/(4*np.pi)*np.log((1 - xs)/xs)
    return y_c, slope


def thickness(x, t_c=T_C_TABLE, form="65-010"):
    """Half thickness y_t/c of the 65-010 form scaled to t_c (ordinates times t_c / 0.10, scaling of [2] p. 7),
    x = x/c in [0, 1]. Interpolation: monotone cubic (PCHIP) in sqrt(x/c), which keeps the round nose
    (y_t ~ sqrt(x) near the leading edge)."""
    y_tab, _ = THICKNESS_FORMS[form]
    s = np.sqrt(np.array(X_THICKNESS)/100.0)
    f = PchipInterpolator(s, np.array(y_tab)/100.0)
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    return f(np.sqrt(x))*t_c/T_C_TABLE


def naca65_section(Cl0, t_c=T_C_TABLE, chord=1.0, n=81, form="65-010"):
    """
    NACA 65-(Cl0)(t_c) section in chord coordinates ([1] eq. 1-4): leading edge at (0, 0), trailing edge at
    (chord, 0), camber towards +y for Cl0 > 0. Stations with cosine spacing (n points per surface).
    Returns a dict: x_u, y_u (upper = suction surface), x_l, y_l (lower = pressure surface), x_c, y_c (mean
    line), all [same unit as chord], LE to TE; le_radius (tabulated L.E. radius scaled by chord, for t_c = 0.10
    only, else None).
    """
    x = 0.5*(1 - np.cos(np.linspace(0.0, np.pi, n)))
    y_c, slope = mean_line_a1(x, Cl0)
    y_t = thickness(x, t_c, form)
    th = np.arctan(slope)
    out = dict(x_u=(x - y_t*np.sin(th))*chord, y_u=(y_c + y_t*np.cos(th))*chord,
               x_l=(x + y_t*np.sin(th))*chord, y_l=(y_c - y_t*np.cos(th))*chord,
               x_c=x*chord, y_c=y_c*chord)
    out["le_radius"] = THICKNESS_FORMS[form][1]/100.0*chord if abs(t_c - T_C_TABLE) < 1e-12 else None
    return out


def _check_sigma(sigma):
    s = _data.SIGMAS
    if not (s[0] - 1e-9 <= sigma <= s[-1] + 1e-9):
        raise ValueError(f"NACA 65 cascade data (RM L51G31): solidity {sigma:.3f} outside [{s[0]}, {s[-1]}]")


def _bracket(values, v):
    i = int(np.searchsorted(values, v))
    if i < len(values) and abs(values[i] - v) < 1e-12:   # on a tabulated value: that curve only
        return i, i, 0.0
    if i == 0:
        return 0, 0, 0.0
    if i >= len(values):
        return len(values) - 1, len(values) - 1, 0.0
    w = (v - values[i - 1])/(values[i] - values[i - 1])
    return i - 1, i, w


def _curve(points, Cl0, what):
    c = np.array(points)
    if Cl0 < -1e-9 or Cl0 > c[-1, 0] + 1e-9:
        raise ValueError(f"NACA 65 cascade data (RM L51G31): C_l0 = {Cl0:.3f} outside the {what} curve "
                         f"[0, {c[-1, 0]:.1f}]")
    return float(np.interp(Cl0, c[:, 0], c[:, 1]))


def design_angle_of_attack(Cl0, sigma):
    """Design angle of attack alpha_d [deg] (RM L51G31 Fig. 111, same for all inlet angles), linear in sigma."""
    _check_sigma(sigma)
    i, j, w = _bracket(_data.SIGMAS, sigma)
    a_i = _curve(_data.ALPHA_D[_data.SIGMAS[i]], Cl0, f"alpha_d (sigma {_data.SIGMAS[i]})")
    if w == 0.0:
        return a_i
    a_j = _curve(_data.ALPHA_D[_data.SIGMAS[j]], Cl0, f"alpha_d (sigma {_data.SIGMAS[j]})")
    return (1 - w)*a_i + w*a_j


def design_turning(Cl0, beta1, sigma):
    """Design turning theta_d [deg] (RM L51G31 Fig. 111), bilinear in inlet angle beta1 [deg] and solidity."""
    _check_sigma(sigma)
    b = _data.BETA1S
    if not (b[0] - 1e-9 <= beta1 <= b[-1] + 1e-9):
        raise ValueError(f"NACA 65 cascade data (RM L51G31): inlet angle {beta1:.2f} deg outside [{b[0]}, {b[-1]}]")
    i, j, w = _bracket(_data.SIGMAS, sigma)
    k, l, v = _bracket(b, beta1)
    val = 0.0
    for si, ws in ((i, 1 - w), (j, w)):
        for bk, wb in ((k, 1 - v), (l, v)):
            if ws*wb == 0.0:
                continue
            S, B = _data.SIGMAS[si], b[bk]
            val += ws*wb*_curve(_data.THETA_D[S][B], Cl0, f"theta_d (sigma {S}, beta1 {B})")
    return val


def _max_Cl0(beta1, sigma):
    i, j, w = _bracket(_data.SIGMAS, sigma)
    k, l, v = _bracket(_data.BETA1S, beta1)
    m = np.inf
    for si, ws in ((i, 1 - w), (j, w)):
        for bk, wb in ((k, 1 - v), (l, v)):
            if ws*wb > 0.0:
                m = min(m, _data.THETA_D[_data.SIGMAS[si]][_data.BETA1S[bk]][-1][0])
        if ws > 0.0:
            m = min(m, _data.ALPHA_D[_data.SIGMAS[si]][-1][0])
    return m


def naca65_design(beta1, beta2, sigma):
    """
    Camber and setting of a NACA 65-(C_l0)10 cascade at the RM L51G31 design point for the flow angles beta1 ->
    beta2 [deg, from axial] at solidity sigma: C_l0 such that theta_d(C_l0, beta1, sigma) = beta1 - beta2, then
    alpha_d(C_l0, sigma) and the stagger gamma = beta1 - alpha_d. Negative angles (other tangential sense) are
    handled by symmetry. Raises ValueError outside the data (|beta1| in [30, 70] deg, sigma in [0.5, 1.5],
    turning between the C_l0 = 0 value and the end of the curves; no extrapolation).
    Returns dict(Cl0, alpha_d, theta_d, stagger, beta1, beta2, sigma) [deg].
    """
    sgn = 1.0 if beta1 >= 0 else -1.0
    b1, b2 = sgn*beta1, sgn*beta2
    theta = b1 - b2
    design_turning(0.0, b1, sigma)   # range checks of beta1 and sigma
    c_max = _max_Cl0(b1, sigma)
    f = lambda c: design_turning(c, b1, sigma) - theta
    f0, f1 = f(0.0), f(c_max)
    if f0 > 0 or f1 < 0:
        raise ValueError(f"NACA 65 cascade data (RM L51G31): turning {theta:.2f} deg outside "
                         f"[{f0 + theta:.2f}, {f1 + theta:.2f}] deg for beta1 = {b1:.1f} deg, sigma = {sigma:.3f}")
    Cl0 = brentq(f, 0.0, c_max, xtol=1e-10) if f0 < 0 else 0.0
    alpha = design_angle_of_attack(Cl0, sigma)
    return dict(Cl0=Cl0, alpha_d=sgn*alpha, theta_d=sgn*theta, stagger=sgn*(b1 - alpha), beta1=beta1, beta2=beta2,
                sigma=sigma)


def naca65_cascade_section(Cl0, stagger, chord, t_c=T_C_TABLE, n=81, form="65-010"):
    """
    NACA 65 section set in the cascade: chord at the stagger angle [deg] from the axial direction, leading edge
    at (0, 0). Positive stagger: the camber (Cl0 > 0) turns the flow from a positive inlet angle towards the
    axis; negative stagger: mirror image (y -> -y). Returns dict(ss=(x, y), ps=(x, y), camber_line=(x, y)) with x
    axial and y tangential, LE to TE (ss: suction = upper surface of the section).
    """
    sec = naca65_section(Cl0, t_c, chord, n, form)
    sgn = 1.0 if stagger >= 0 else -1.0
    g = np.radians(abs(stagger))
    rot = lambda xx, yy: (xx*np.cos(g) - yy*np.sin(g), sgn*(xx*np.sin(g) + yy*np.cos(g)))
    return dict(ss=rot(sec["x_u"], sec["y_u"]), ps=rot(sec["x_l"], sec["y_l"]),
                camber_line=rot(sec["x_c"], sec["y_c"]), le_radius=sec["le_radius"])
