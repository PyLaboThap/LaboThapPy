"""
Axial turbine blade sections made of Bezier curves (2026-12-23, Basile: "des courbes de bezier plutot
que Pritchard pour relaxer la construction").

Reference: R. Agromayor, N. Anand, J.-D. Mueller, M. Pini, L. O. Nord, "A Unified Geometry
Parametrization Method for Turbomachinery Blades", Computer-Aided Design 133 (2021) 102987, eq. 8-15:
- camber line: cubic with 4 control points (eq. 8-11): the tangents at the ends are the metal angles,
  d_in and d_out are the lengths of the end arms divided by the chord;
- suction and pressure sides: control points on the normals of the camber line, at a distance equal to
  the half thickness (eq. 12-14); the second and second-to-last points impose the radii of curvature
  of the leading edge (LE) and trailing edge (TE), the same on both sides: the curvature is continuous
  around the LE and the TE by construction.
Simplification made here: no interior knot in the B-splines, so that each side is ONE Bezier curve
(degree 7: LE, LE radius point, 4 thickness points, TE radius point, TE).

What is solved here (own choices, not in the paper):
- bezier_section_throat_tmax: stagger and thickness scale, so that the smallest passage width is the
  throat and the maximum thickness is the given one. The unguided turning zeta is a RESULT;
- bezier_row: the shape (6 numbers, constant along the span) that gives the smoothest curvature. Same
  thickness law on both sides in this fit: with two independent laws camber and thickness compensate
  each other and neighbouring rows got different shapes (tested 2026-12-23 on 28 rows).
These are geometric criteria only: no loss or pressure distribution is computed.

Frame (as pritchard.py): x axial, y tangential, beta_in > beta_out, suction side on top, TE at y = 0;
use mirror() for the other tangential sense. SI units, angles in deg from the axial direction.
"""

from functools import lru_cache
from math import comb

import numpy as np
from scipy.optimize import least_squares

DEGREE = 7   # degree of the two sides

# Shape = d_in, d_out, 4 half-thickness values (control points at 20, 40, 60, 80 % of the camber line,
# relative: they are multiplied by the solved scale) for both sides; 10 numbers: 4 values of the suction
# side, then 4 of the pressure side.
# Starting point and bounds of the fit of bezier_row: own choices, no source value.
SHAPE_START = (0.35, 0.35, 0.9, 1.3, 0.8, 0.3)
# Fixed shape (option 'fixed' of bezier_row: no fit, much faster): rounded mean of the shapes fitted on the
# 28 rows of three 100 MW sCO2 designs, R_LE = 0.4 t_max; also checked on two TCO2 designs (2026-12-23).
SHAPE_FIXED = (0.67, 0.1, 1.38, 0.56, 1.02, 0.05)
SHAPE_MIN = (0.1, 0.1, 0.3, 0.5, 0.2, 0.05)
SHAPE_MAX = (0.8, 0.8, 2.5, 2.5, 2.0, 1.0)


SHAPE_FIRST = SHAPE_FIXED   # start of the fit when no neighbouring row is given
EDGE_MIN = 0.03   # smallest distance / chord of the third control points to the edge tangents (own choice)


@lru_cache(maxsize=8)
def _basis(n_points):
    """Parameter u (points refined at both ends) and Bernstein polynomials of degree 7, 6 and 5."""
    u = 0.5*(1 - np.cos(np.pi*np.linspace(0, 1, n_points)))
    polynomials = []
    for n in (DEGREE, DEGREE - 1, DEGREE - 2):
        polynomials.append(np.array([comb(n, k)*u**k*(1 - u)**(n - k) for k in range(n + 1)]).T)
    return u, polynomials


def _unit(angle):
    """Unit vector at an angle [deg] from the axial direction."""
    return np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle))])


def _camber(P, u):
    """Points, unit tangents and unit normals (towards the suction side) of the cubic camber line."""
    u = np.asarray(u, dtype=float)[:, None]
    points = (1 - u)**3*P[0] + 3*u*(1 - u)**2*P[1] + 3*u**2*(1 - u)*P[2] + u**3*P[3]
    d = (1 - u)**2*(P[1] - P[0]) + 2*u*(1 - u)*(P[2] - P[1]) + u**2*(P[3] - P[2])
    t = d/np.linalg.norm(d, axis=1)[:, None]
    normal = np.column_stack([-t[:, 1], t[:, 0]])
    return points, t, normal


def _side(P, n_points):
    """Points, slope [deg], curvature [1/m] and arc length [m] of the Bezier curve of control points P."""
    _, (B0, B1, B2) = _basis(n_points)
    xy = B0 @ P
    v = B1 @ (DEGREE*np.diff(P, axis=0))
    a = B2 @ (DEGREE*(DEGREE - 1)*np.diff(P, 2, axis=0))
    curvature = (v[:, 0]*a[:, 1] - v[:, 1]*a[:, 0])/np.hypot(v[:, 0], v[:, 1])**3
    slope = np.degrees(np.unwrap(np.arctan2(v[:, 1], v[:, 0])))
    step = np.hypot(np.diff(xy[:, 0]), np.diff(xy[:, 1]))
    return dict(xy=xy, slope=slope, curvature=curvature, s=np.concatenate([[0.0], np.cumsum(step)]),
                control_points=P)


def _distances(A, B):
    """Distances of the points A to each segment of the polyline B, array (len(A), len(B) - 1)."""
    start = B[:-1]
    d = np.diff(B, axis=0)
    w = A[:, None] - start[None]
    t = np.clip((w*d[None]).sum(axis=2)/(d*d).sum(axis=1)[None], 0, 1)
    return np.hypot(w[..., 0] - t*d[None, :, 0], w[..., 1] - t*d[None, :, 1])


def _max_thickness(ss, ps):
    """Largest distance of a suction-side point to the pressure side (definition of pritchard.py) [m]."""
    return _distances(ss["xy"][::3], ps["xy"][::2]).min(axis=1).max()


def _passage(ss, ps, pitch):
    """Smallest distance between the suction side and the pressure side of the next blade [m], index of
    this throat on the suction side, and smallest distance at the TE of the next blade (last 5 % of
    its pressure side, in parameter u) [m]: equal when the throat is at the TE."""
    D = _distances(ps["xy"][::2] + [0.0, pitch], ss["xy"][::2])
    i_ps, i_ss = np.unravel_index(D.argmin(), D.shape)
    u = _basis(len(ps["xy"]))[0][::2]
    return D[i_ps, i_ss], 2*i_ss, D[u > 0.95].min()


def _edge_distances(ss, ps, beta_in, beta_out):
    """Distances [m] of the third control points to the tangents at the LE and TE (both sides): the edge
    is a regular rounded edge only if they are positive (else the side folds back at the edge)."""
    out = []
    for side in (ss, ps):
        Q = side["control_points"]
        out.append((Q[2] - Q[0]) @ _unit(beta_in))
        out.append((Q[-1] - Q[-3]) @ _unit(beta_out))
    return np.array(out)


def _sides(stagger, thickness, chord, beta_in, beta_out, R_LE, R_TE, shape, n_points):
    """The two sides for a stagger [deg] and a thickness scale [m] (LE at x = 0, y = 0)."""
    d_in, d_out = shape[0], shape[1]
    P = np.zeros((4, 2))
    P[3] = chord*_unit(-stagger)                                          # eq. 11
    P[1] = d_in*chord*_unit(beta_in)                                      # eq. 9
    P[2] = P[3] - d_out*chord*_unit(beta_out)                             # eq. 10
    u_hat = np.arange(1, DEGREE - 2)/(DEGREE - 2)                         # eq. 14, interior points
    centre, _, normal = _camber(P, u_hat)
    ends, t_ends, n_ends = _camber(P, [0.0, 1.0])
    sides = []
    for sign, values in ((1, shape[2:6]), (-1, shape[-4:])):
        half = thickness*np.asarray(values, dtype=float)
        Q = np.zeros((DEGREE + 1, 2))
        Q[0], Q[-1] = ends
        Q[2:-2] = centre + sign*normal*half[:, None]                      # eq. 12-13
        # end curvature of a Bezier curve: 1 / R = (n - 1) / n * h / arm^2, with h the distance of
        # the third control point to the end tangent
        h_in = max((Q[2] - ends[0]) @ t_ends[0], 1e-6*chord)
        h_out = max((ends[1] - Q[-3]) @ t_ends[1], 1e-6*chord)
        Q[1] = ends[0] + sign*n_ends[0]*np.sqrt((DEGREE - 1)/DEGREE*h_in*R_LE)
        Q[-2] = ends[1] + sign*n_ends[1]*np.sqrt((DEGREE - 1)/DEGREE*h_out*R_TE)
        sides.append(_side(Q, n_points))
    return sides


def _solve_two(residual, x, jacobian=None):
    """
    Two equations, two unknowns: Broyden quasi-Newton (rank-one update of the Jacobian), finite-difference
    Jacobian at the start (unless one is given, e.g. from the next radius) and whenever the residual does
    not decrease enough. Returns (x, residual, jacobian).
    """
    step = 1e-4

    def finite_differences(x, r):
        columns = [(np.array(residual(x + d)) - r)/step for d in step*np.eye(2)]
        return np.array(columns).T

    x = np.array(x, dtype=float)
    r = np.array(residual(x))
    fresh = jacobian is None
    J = finite_differences(x, r) if fresh else np.array(jacobian)
    for _ in range(25):
        if np.abs(r).max() < 1e-7:
            break
        try:
            dx = np.clip(-np.linalg.solve(J, r), -0.5, 0.5)
        except np.linalg.LinAlgError:
            if fresh:
                break
            J, fresh = finite_differences(x, r), True
            continue
        r_new = np.array(residual(x + dx))
        if np.abs(r_new).max() > 0.7*np.abs(r).max() and not fresh:
            J, fresh = finite_differences(x, r), True   # poor step: new Jacobian at the same point
            continue
        J = J + np.outer(r_new - r - J @ dx, dx)/(dx @ dx)
        x, r, fresh = x + dx, r_new, False
    return x, r, J


def _sign_changes(values):
    return int(np.sum(np.diff(np.sign(values)) != 0))


def bezier_section_throat_tmax(chord, t_max_c, pitch, throat, beta_in, beta_out, R_LE, R_TE,
                               shape=SHAPE_START, guess=None, n_points=161, check_edges=True):
    """
    Section with given chord, maximum thickness and throat; stagger and thickness scale solved.

    chord [m]          : distance LE - TE
    t_max_c [-]        : maximum thickness / chord
    pitch [m]          : blade spacing on the cylinder of the section
    throat [m]         : smallest width of the blade passage
    beta_in, beta_out  : inlet and outlet metal angles [deg], beta_in > beta_out
    R_LE, R_TE [m]     : radii of curvature at the leading and trailing edges
    shape [-]          : 6 or 10 numbers, see SHAPE_START
    guess              : 'guess' of a similar section (e.g. the next radius) to start from: stagger [deg],
                         thickness scale [-], Jacobian of the solver
    n_points [-]       : points of each side
    check_edges        : False only inside the fit of bezier_row (folded edges are penalised there)

    Returns a section dict with the keys of pritchard_section used by the sizing codes (ss, ps, chord,
    stagger, pitch, solidity, t_max, area, x_cg, y_cg, ps_inflection) and:
    throat, zeta [deg] (result: slope of the suction side at the throat minus the outlet metal angle; the
    turning of Pritchard also contains the TE half wedge), throat_TE [m] (passage width at the TE of the
    next blade, >= throat), edge_distances [m] (see _edge_distances), ss_inflection (bool), curvature_ss / curvature_ps [1/m], s_ss / s_ps
    [m], shape, guess (solution, to start the next section), control_points (camber frame).
    Raises ValueError if no section has this throat and this thickness, or if the side folds back at
    the LE or TE for this shape.
    """
    args = (chord, beta_in, beta_out, R_LE, R_TE, shape, n_points)
    size = t_max_c*chord/2

    def residual(z):
        ss, ps = _sides(10*z[0], z[1]*size, *args)
        return [_passage(ss, ps, pitch)[0]/throat - 1, _max_thickness(ss, ps)/(t_max_c*chord) - 1]

    mean = -0.45*(beta_in + beta_out) + 12   # first guess of the stagger [deg]
    starts = [(mean, 1.0, None), (mean + 10, 1.0, None), (mean - 10, 1.0, None), (mean + 20, 1.0, None)]
    if guess is not None:
        starts.insert(0, guess)
    for stagger, scale, jacobian in starts:
        z, r, jacobian = _solve_two(residual, (stagger/10, scale), jacobian)
        error = np.abs(r).max()
        if error < 1e-4 and z[1] > 0 and abs(z[0]) < 9:
            break
    else:
        raise ValueError(f"Bezier: no section with throat / pitch = {throat/pitch:.3f} and t_max / chord = "
                         f"{t_max_c:.3f} (last residual {error:.1e})")

    stagger, scale = 10*z[0], z[1]
    ss, ps = _sides(stagger, scale*size, *args)
    width, i_ss, width_TE = _passage(ss, ps, pitch)
    edges = _edge_distances(ss, ps, beta_in, beta_out)
    if check_edges and edges.min() < EDGE_MIN*chord/10:
        raise ValueError("Bezier: the side folds back at the LE or TE with this shape "
                         f"(third control point at {edges.min()/chord:.4f} chord of the edge tangent)")
    y_TE = ss["xy"][-1, 1]
    x_ss, y_ss = ss["xy"][:, 0], ss["xy"][:, 1] - y_TE
    x_ps, y_ps = ps["xy"][:, 0], ps["xy"][:, 1] - y_TE
    X = np.concatenate([x_ss, x_ps[::-1][1:-1]])
    Y = np.concatenate([y_ss, y_ps[::-1][1:-1]])
    cross = X*np.roll(Y, -1) - np.roll(X, -1)*Y
    area = cross.sum()/2
    return dict(
        ss=(x_ss, y_ss), ps=(x_ps, y_ps), chord=chord, stagger=stagger, pitch=pitch,
        solidity=chord/pitch, t_max=_max_thickness(ss, ps), throat=width,
        zeta=ss["slope"][i_ss] - beta_out, throat_TE=width_TE, edge_distances=edges,
        area=abs(area), x_cg=((X + np.roll(X, -1))*cross).sum()/(6*area),
        y_cg=((Y + np.roll(Y, -1))*cross).sum()/(6*area),
        # suction side: convex everywhere; pressure side: convex LE, concave, convex TE = 2 changes
        ss_inflection=_sign_changes(ss["curvature"]) > 0,
        ps_inflection=_sign_changes(ps["curvature"]) > 2,
        curvature_ss=ss["curvature"], curvature_ps=ps["curvature"], s_ss=ss["s"], s_ps=ps["s"],
        shape=tuple(shape), guess=(stagger, scale, jacobian),
        control_points=dict(ss=ss["control_points"], ps=ps["control_points"]))


def _roughness(section):
    """
    Residuals minimised by bezier_row (own criterion, weights included), 163 values:
    - variation of asinh(curvature x chord) along both sides, LE included, up to 6 % of the chord before the
      TE; asinh gives a comparable weight to the LE (curvature x chord ~ 10) and to the flat rear part;
    - throat upstream of the TE of the next blade (converging passage wanted);
    - edges close to folding back (distances below EDGE_MIN x chord).
    """
    c = section["chord"]
    values = []
    for side in ("ss", "ps"):
        s = section["s_" + side]/c
        grid = np.linspace(0, s[-1] - 0.06, 80)
        k = np.interp(grid, s, np.arcsinh(section["curvature_" + side]*c))
        values.append(np.diff(k)/(grid[1] - grid[0])/np.sqrt(80)/20)
    values.append([5*(1 - section["throat"]/section["throat_TE"])])
    values.append(20*np.maximum(0, EDGE_MIN - section["edge_distances"]/c))
    return np.concatenate(values)


def bezier_row(sections, shape=None, n_points=161, start=None):
    """
    Sections of a blade row, hub to tip, with the same shape on every radius.

    sections : list of dicts of the arguments of bezier_section_throat_tmax (chord, t_max_c, pitch, throat,
               beta_in, beta_out, R_LE, R_TE), one per radius
    shape    : 6 or 10 numbers (see SHAPE_START); 'fixed': SHAPE_FIXED (no fit); None: fitted on the hub, mean and tip sections to minimise
               _roughness (least squares, with a weak pull towards SHAPE_START)
    start    : shape to start the fit from, e.g. the shape of the same row of the previous stage (much
               faster); None: SHAPE_FIRST

    Returns (list of section dicts, ValueError in place of a section that cannot be built; shape).
    """
    if isinstance(shape, str):
        if shape != "fixed":
            raise ValueError(f"Bezier: shape = {shape!r}: 'fixed', 6 or 10 numbers, or None (fit)")
        shape = SHAPE_FIXED
    if shape is None:
        reference = np.array(SHAPE_START)
        # start strictly inside the bounds (required by least_squares)
        first = np.clip(SHAPE_FIRST if start is None else start, np.array(SHAPE_MIN) + 1e-3,
                        np.array(SHAPE_MAX) - 1e-3)
        fitted = sorted({0, len(sections)//2, len(sections) - 1})
        guesses = {}

        def residual(x):
            parts = [0.2*(x - reference)]
            for i in fitted:
                try:
                    sec = bezier_section_throat_tmax(**sections[i], shape=x, guess=guesses.get(i),
                                                       n_points=101, check_edges=False)   # faster
                    guesses[i] = sec["guess"]
                    parts.append(_roughness(sec))
                except ValueError:
                    parts.append(np.full(163, 1.0))   # not buildable: large residual
            return np.concatenate(parts)

        shape = least_squares(residual, first, bounds=(SHAPE_MIN, SHAPE_MAX), diff_step=1e-3,
                              max_nfev=25, x_scale=0.3, ftol=1e-3, xtol=1e-3).x
    shape = tuple(float(v) for v in shape)
    if len(shape) not in (6, 10):
        raise ValueError(f"Bezier: shape must have 6 or 10 values, {len(shape)} given")
    out, guess = [], None
    for args in sections:
        try:
            sec = bezier_section_throat_tmax(**args, shape=shape, guess=guess, n_points=n_points)
            guess = sec["guess"]
        except ValueError as error:
            sec = error
        out.append(sec)
    return out, shape
