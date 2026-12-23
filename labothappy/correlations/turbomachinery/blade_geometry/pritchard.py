"""
Eleven-parameter axial turbine airfoil of Pritchard, L. J., "An eleven parameter axial turbine airfoil geometry
model", ASME 85-GT-219 (1985) (copy and page images: Claude Logs/tmp/blade_geometry_sources_2026-12-17).

The section is defined on the cylinder of radius R ("R-theta-Z plane"): x axial from the leading edge, y = R*theta
tangential. Eleven parameters (Fig. 1, Table I): R, number of blades N_B, axial chord c_x, tangential chord c_t,
throat o, unguided turning zeta, inlet blade angle beta_in, inlet half-wedge angle eps_in, leading-edge radius R_LE,
exit blade angle beta_out, trailing-edge radius R_TE. Angles in degrees, from the axial direction, "if the slope is
positive (or negative) then so is the angle" (Fig. 18); the paper's airfoils turn from beta_in > 0 to beta_out < 0
(rotor-like; mirror the section, y -> -y, for the other sense).

Construction (all from the paper):
- five key points, eq. 2-16 (p. 4): 1 suction-surface TE tangency, 2 suction-surface throat point, 3 suction-
  surface LE tangency, 4 pressure-surface LE tangency, 5 pressure-surface TE tangency; LE circle centre
  (R_LE, c_t), TE circle centre (c_x - R_TE, 0) (FORTRAN listing, Appendix F);
- five curves (p. 4, Fig. 5): LE circle, cubic 3 -> 2 (suction surface), circular arc 2 -> 1 (uncovered suction
  surface), TE circle, cubic 4 -> 5 (pressure surface); cubic through two points and two slopes: Appendix C
  (Fig. 16); arc 2 -> 1 through the normals of points 1 and 2 (listing);
- exit half-wedge eps_out: dependent, iterated (listing: eps_out <- eps_out (y_2 / yy_2)^4, first guess zeta / 2,
  eq. 29) until point 2 lies on the arc (|y_2 - yy_2| < tolerance); fails when eps_out <= 0.001 deg (listing
  message: "reduce the exit blade angle or decrease the throat");
- defaults (p. 4, listing, Fig. 18): c_x from the incompressible Zweifel coefficient psi_z = 0.8 (eq. 21, zero
  incidence and deviation); c_t from d(beta)/dx constant between points 2 and 3 (Appendix A, Fig. 14; computed
  once with the first guess of eps_out, as in the listing); throat o = s cos(beta_out) - 2 R_TE; zeta <= 0 ->
  0.0001 deg; R_LE, R_TE from percent blockages (eq. 25-26); c_t from the stagger (c_t = c_x tan(stagger)) or
  iterated on t_max/c (listing: |t_max/c - target| < 1e-4; here solved with brentq);
- dependent parameters, Appendix E eq. 17-29; area and centroid by triangles (Appendix D; here the shoelace
  formula of the closed polygon, the same for a closed contour); maximum thickness as in the listing (largest of
  the smallest suction-to-pressure surface distances); pressure-surface inflection check of the listing
  (x = -c / (3 d) between points 4 and 5).
Test case: Fig. 19 (Appendix G).
"""

import math
import numpy as np
from scipy.optimize import brentq

DEG = np.pi/180.0


# 2026-12-22: math for scalars (~50 M calls for the ISRE sections; np.sin on a float ~20x slower)
def _sin(a): return math.sin(a*DEG) if isinstance(a, (float, int)) else np.sin(a*DEG)
def _cos(a): return math.cos(a*DEG) if isinstance(a, (float, int)) else np.cos(a*DEG)
def _tan(a): return math.tan(a*DEG) if isinstance(a, (float, int)) else np.tan(a*DEG)


def blade_pitch(R, N_B):
    """Pitch s = 2 pi R / N_B (eq. 1, 17)."""
    return 2*np.pi*R/N_B


def default_axial_chord(R, N_B, beta_in, beta_out, psi_z=0.8):
    """Axial chord from the incompressible Zweifel coefficient (eq. 21 solved for c_x; default psi_z 0.8, p. 4)."""
    return 4*np.pi*R/(N_B*psi_z)*_sin(beta_in - beta_out)*_cos(beta_out)/_cos(beta_in)


def default_throat(R, N_B, beta_out, R_TE):
    """Default throat o = s cos(beta_out) - 2 R_TE (blocked throat-to-pitch rule, Fig. 18 and listing)."""
    return blade_pitch(R, N_B)*_cos(beta_out) - 2*R_TE


def edge_radius_from_blockage(blockage_pct, R, N_B, beta):
    """LE (TE) radius from the inlet (exit) percent blockage, eq. 25 (26) solved: R = B/100 s cos(beta) / 2."""
    return blockage_pct/100.0*blade_pitch(R, N_B)*_cos(beta)/2.0


def cubic_two_points_two_slopes(x1, y1, b1, x2, y2, b2):
    """y = a + b x + c x^2 + d x^3 through (x1, y1) and (x2, y2) with slopes tan(b1), tan(b2) (Appendix C)."""
    d = (_tan(b1) + _tan(b2))/(x1 - x2)**2 - 2*(y1 - y2)/(x1 - x2)**3
    c = (y1 - y2)/(x1 - x2)**2 - _tan(b2)/(x1 - x2) - d*(x1 + 2*x2)
    b = _tan(b2) - 2*c*x2 - 3*d*x2**2
    a = y2 - b*x2 - c*x2**2 - d*x2**3
    return a, b, c, d


def _arc(xc, yc, r, phi0, phi1, n):
    phi = np.linspace(phi0, phi1, n)*DEG
    return xc + r*np.cos(phi), yc + r*np.sin(phi)


def _key_points(R, N_B, c_x, c_t, o, zeta, beta_in, eps_in, R_LE, beta_out, R_TE, eps_out):
    s = blade_pitch(R, N_B)
    p = {}
    p["b1"] = beta_out - eps_out                                          # eq. 2-4
    p["x1"] = c_x - R_TE*(1 + _sin(p["b1"]))
    p["y1"] = R_TE*_cos(p["b1"])
    p["b2"] = beta_out - eps_out + zeta                                   # eq. 5-7
    p["x2"] = c_x - R_TE + (o + R_TE)*_sin(p["b2"])
    p["y2"] = s - (o + R_TE)*_cos(p["b2"])
    p["b3"] = beta_in + eps_in                                            # eq. 8-9
    p["x3"] = R_LE*(1 - _sin(p["b3"]))
    if c_t is None:   # Appendix A: d(beta)/dx constant from point 2 to point 3
        c_t = (p["y2"] + (p["x2"] - p["x3"])/(p["b2"] - p["b3"])/DEG*np.log(_cos(p["b2"])/_cos(p["b3"]))
               - R_LE*_cos(p["b3"]))
    p["y3"] = c_t + R_LE*_cos(p["b3"])                                    # eq. 10
    p["b4"] = beta_in - eps_in                                            # eq. 11-13
    p["x4"] = R_LE*(1 + _sin(p["b4"]))
    p["y4"] = c_t - R_LE*_cos(p["b4"])
    p["b5"] = beta_out + eps_out                                          # eq. 14-16
    p["x5"] = c_x - R_TE*(1 - _sin(p["b5"]))
    p["y5"] = -R_TE*_cos(p["b5"])
    # uncovered-turn circle: centre at the intersection of the normals at points 1 and 2 (listing)
    t1, t2 = _tan(p["b1"]), _tan(p["b2"])
    x0 = ((p["y1"] - p["y2"])*t1*t2 + p["x1"]*t2 - p["x2"]*t1)/(t2 - t1)
    y0 = -(x0 - p["x1"])/t1 + p["y1"]
    r0 = np.hypot(p["x1"] - x0, p["y1"] - y0)
    p.update(x0=x0, y0=y0, r0=r0, c_t=c_t, s=s)
    disc = r0**2 - (p["x2"] - x0)**2
    p["yy2"] = y0 + np.sqrt(disc) if disc >= 0 else np.nan
    return p


def pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=None, c_t=None, throat=None, zeta=0.0,
                      stagger=None, n_points=40, tol=None, max_iter=200):
    """
    Airfoil of the eleven-parameter model (see module docstring). Lengths in any consistent unit, angles [deg].
    c_x None -> Zweifel 0.8 default; c_t None -> d(beta)/dx constant (or c_x tan(stagger) if stagger is given);
    throat None -> s cos(beta_out) - 2 R_TE; zeta <= 0 -> 0.0001 deg (listing; with eps_out = zeta / 2 below the
    0.001 deg failure limit of the listing this default only works if the first update raises eps_out enough, so
    give zeta in practice: Pritchard's sample uses 6.5 deg). tol: convergence of point 2 on the arc
    (default 1e-7 s). n_points: points per curve (5 curves per surface side).
    Returns a dict with ss=(x, y) and ps=(x, y) (suction and pressure surfaces, LE to TE), the key points, eps_out,
    the cubic coefficients, the dependent parameters of Appendix E (pitch, stagger, chord, zweifel, solidity,
    blockage_in, blockage_out [%], camber, C_L), area, x_cg, y_cg, t_max, ps_inflection (bool) and the inputs.
    Raises ValueError when the exit half-wedge iteration fails (as the listing).
    """
    if c_x is None or c_x <= 0:
        c_x = default_axial_chord(R, N_B, beta_in, beta_out)
    if stagger is not None:
        c_t = c_x*_tan(stagger)
    if throat is None or throat <= 0:
        throat = default_throat(R, N_B, beta_out, R_TE)
    if zeta is None or zeta <= 0:
        zeta = 0.0001
    s = blade_pitch(R, N_B)
    if tol is None:
        tol = 1e-7*s

    eps_out = zeta/2.0                                # first guess (p. 4 note, eq. 29)
    ct_fixed = c_t
    if ct_fixed is None:                              # default c_t computed once, with the first guess (listing)
        ct_fixed = _key_points(R, N_B, c_x, None, throat, zeta, beta_in, eps_in, R_LE, beta_out, R_TE,
                               eps_out)["c_t"]
    p = None
    prev = None          # (eps_out, g, listing step) of the last valid iterate
    for _ in range(max_iter):
        p = _key_points(R, N_B, c_x, ct_fixed, throat, zeta, beta_in, eps_in, R_LE, beta_out, R_TE, eps_out)
        if not np.isfinite(p["yy2"]) or p["yy2"] <= 0:
            if prev is not None and prev[2] is not None:   # 2026-12-22: bad secant step -> listing
                eps_out, prev = prev[2], None
                continue
            raise ValueError("Pritchard: throat point outside the uncovered-turn circle")
        g = p["y2"] - p["yy2"]
        if abs(g) < tol:
            break
        eps_list = eps_out*(p["y2"]/p["yy2"])**4      # listing update
        # 2026-12-22: secant on g(eps_out) = y2 - yy2 (same root, same test |g| < tol). The listing
        # update converges linearly: ~96 iterations per section, max_iter hit on thin ISRE sections
        # (12557 failures on the TCO2 thin point). Listing step if the secant leaves (0.001, 5 eps).
        eps_new = eps_list
        if prev is not None and g != prev[1]:
            eps_sec = eps_out - g*(eps_out - prev[0])/(g - prev[1])
            if np.isfinite(eps_sec) and 0.001 < eps_sec < 5*eps_out:
                eps_new = eps_sec
        prev = (eps_out, g, eps_list if eps_new != eps_list else None)
        eps_out = eps_new
        if eps_out <= 0.001:
            raise ValueError("Pritchard: the exit wedge angle wants to go negative; reduce the exit blade angle "
                             "or decrease the throat")
    else:
        raise ValueError("Pritchard: exit half-wedge iteration not converged")

    a_s = cubic_two_points_two_slopes(p["x2"], p["y2"], p["b2"], p["x3"], p["y3"], p["b3"])
    a_p = cubic_two_points_two_slopes(p["x4"], p["y4"], p["b4"], p["x5"], p["y5"], p["b5"])
    n = n_points
    cub = lambda co, x: co[0] + x*(co[1] + x*(co[2] + x*co[3]))
    # suction surface: LE circle (from the LE point, angle 180 deg) -> 3, cubic 3 -> 2, arc 2 -> 1, TE circle 1 -> TE
    le_x, le_y = _arc(R_LE, p["c_t"], R_LE, 180.0, 90.0 + p["b3"], n)
    xs3 = np.linspace(p["x3"], p["x2"], n)
    phi2 = np.degrees(np.arctan2(p["y2"] - p["y0"], p["x2"] - p["x0"]))
    phi1 = np.degrees(np.arctan2(p["y1"] - p["y0"], p["x1"] - p["x0"]))
    ar_x, ar_y = _arc(p["x0"], p["y0"], p["r0"], phi2, phi1, n)
    te_x, te_y = _arc(c_x - R_TE, 0.0, R_TE, 90.0 + p["b1"], 0.0, n)
    ss = (np.concatenate([le_x, xs3[1:], ar_x[1:], te_x[1:]]),
          np.concatenate([le_y, cub(a_s, xs3[1:]), ar_y[1:], te_y[1:]]))
    # pressure surface: LE circle (angle -180 deg) -> 4, cubic 4 -> 5, TE circle 5 -> TE
    le_x, le_y = _arc(R_LE, p["c_t"], R_LE, -180.0, -90.0 + p["b4"], n)
    xp = np.linspace(p["x4"], p["x5"], 2*n)
    te_x, te_y = _arc(c_x - R_TE, 0.0, R_TE, -90.0 + p["b5"], 0.0, n)
    ps = (np.concatenate([le_x, xp[1:], te_x[1:]]), np.concatenate([le_y, cub(a_p, xp[1:]), te_y[1:]]))

    # area and centroid of the closed contour (suction LE -> TE, pressure TE -> LE)
    X = np.concatenate([ss[0], ps[0][::-1][1:-1]])
    Y = np.concatenate([ss[1], ps[1][::-1][1:-1]])
    cr = X*np.roll(Y, -1) - np.roll(X, -1)*Y
    A = cr.sum()/2
    x_cg = ((X + np.roll(X, -1))*cr).sum()/(6*A)
    y_cg = ((Y + np.roll(Y, -1))*cr).sum()/(6*A)
    # maximum thickness (listing): max over suction points of the min distance to the pressure points
    t_max = np.max(np.min(np.hypot(ss[0][:, None] - ps[0][None, :], ss[1][:, None] - ps[1][None, :]), axis=1))

    ct = p["c_t"]
    chord = np.hypot(c_x, ct)                                             # eq. 20
    x_infl = -a_p[2]/(3*a_p[3]) if a_p[3] != 0 else np.inf
    out = dict(
        ss=ss, ps=ps, points=p, eps_out=eps_out, cubic_ss=a_s, cubic_ps=a_p,
        pitch=s,                                                          # eq. 17
        stagger=np.degrees(np.arctan2(ct, c_x)),                          # eq. 18
        chord=chord,
        zweifel=4*np.pi*R/(c_x*N_B)*_sin(beta_in - beta_out)*_cos(beta_out)/_cos(beta_in),   # eq. 21
        solidity=chord/s,                                                 # eq. 22
        blockage_in=2*R_LE/(s*_cos(beta_in))*100,                         # eq. 25
        blockage_out=2*R_TE/(s*_cos(beta_out))*100,                       # eq. 26
        camber=beta_in - beta_out,                                        # eq. 27
        C_L=2*s/chord*0.5*(_cos(beta_in) + _cos(beta_out))*(_tan(beta_in) - _tan(beta_out)),  # eq. 28
        area=abs(A), x_cg=x_cg, y_cg=y_cg, t_max=t_max,
        ps_inflection=bool(p["x4"] < x_infl < p["x5"]),
        inputs=dict(R=R, N_B=N_B, c_x=c_x, c_t=ct, throat=throat, zeta=zeta, beta_in=beta_in, eps_in=eps_in,
                    R_LE=R_LE, beta_out=beta_out, R_TE=R_TE))
    return out


def pritchard_section_tmax(t_max_c, R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=None, ct_bounds=None,
                           **kw):
    """Section with c_t solved so that t_max / chord = t_max_c (listing option 4 <= CT < 20; here brentq on c_t
    in ct_bounds, default (0.05, 2) c_x)."""
    if c_x is None or c_x <= 0:
        c_x = default_axial_chord(R, N_B, beta_in, beta_out)
    lo, hi = ct_bounds if ct_bounds is not None else (0.05*c_x, 2.0*c_x)

    def f(ct):
        sec = pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=c_x, c_t=ct, **kw)
        return sec["t_max"]/sec["chord"] - t_max_c
    ct = brentq(f, lo, hi, xtol=1e-10*c_x)
    return pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=c_x, c_t=ct, **kw)


def pritchard_section_chord(chord, R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, **kw):
    """Section with the default c_t (d(beta)/dx constant) and c_x solved so that the chord sqrt(c_x^2 + c_t^2)
    equals the given chord (e.g. the chord of a mean-line loss model)."""
    def f(cx):
        return pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=cx, **kw)["chord"] - chord
    cx = brentq(f, 0.2*chord, 0.999*chord, xtol=1e-10*chord)
    return pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=cx, **kw)


def pritchard_section_chord_tmax(chord, t_max_c, R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE,
                                 stagger_range=(5.0, 75.0), stagger_step=2.5, **kw):
    """Section with a given chord AND maximum thickness ratio t_max / chord: c_x = chord cos(xi), c_t = chord sin(xi),
    stagger xi solved (brentq) at the first sign change of t_max / chord - t_max_c found on a scan of stagger_range
    with stagger_step [deg] (t_max / chord decreases with the stagger at fixed chord; sections that fail to build are
    skipped by the scan). Raises ValueError when no stagger of the range gives t_max_c."""
    def f(xi):
        sec = pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=chord*_cos(xi),
                                c_t=chord*_sin(xi), **kw)
        return sec["t_max"]/chord - t_max_c
    xs = np.arange(stagger_range[0], stagger_range[1] + 1e-9, stagger_step)
    prev = None
    for xi in xs:
        try:
            v = f(xi)
        except ValueError:
            prev = None
            continue
        if prev is not None and prev[1]*v <= 0:
            xi_sol = brentq(f, prev[0], xi, xtol=1e-9)
            return pritchard_section(R, N_B, beta_in, eps_in, beta_out, R_LE, R_TE, c_x=chord*_cos(xi_sol),
                                     c_t=chord*_sin(xi_sol), **kw)
        prev = (xi, v)
    raise ValueError(f"Pritchard: no stagger in {stagger_range} deg gives t_max/c = {t_max_c:.3f}")


def mirror(section):
    """Mirror image y -> -y of a section dict (other tangential sense: beta_in < beta_out)."""
    out = dict(section)
    for k in ("ss", "ps", "camber_line"):
        if k in out:
            out[k] = (out[k][0], -np.asarray(out[k][1]))
    if "y_cg" in out:
        out["y_cg"] = -out["y_cg"]
    if "stagger" in out:
        out["stagger"] = -out["stagger"]
    out["mirrored"] = True
    return out
