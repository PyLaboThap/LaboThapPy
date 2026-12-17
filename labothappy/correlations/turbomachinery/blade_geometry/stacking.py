"""
Stacking of blade sections defined on cylinders (x axial, y = r theta tangential) into 3D coordinates.
Sections are shifted so that their centroid (default; Pritchard 85-GT-219 Table II lists stacking on the
centre of gravity, the leading edge or the trailing edge) lies on the radial stacking line x = 0, theta = 0, then
wrapped on their cylinder: X = x, Y = r sin(y / r), Z = r cos(y / r) (Z radial at theta = 0).
"""

import numpy as np


def _centroid(x, y):
    cr = x*np.roll(y, -1) - np.roll(x, -1)*y
    A = cr.sum()/2
    return ((x + np.roll(x, -1))*cr).sum()/(6*A), ((y + np.roll(y, -1))*cr).sum()/(6*A)


def section_reference_point(section, stack="centroid"):
    """(x, y) of the stacking point of a section dict with ss=(x, y), ps=(x, y) (LE to TE):
    'centroid' (closed contour), 'le' (first point) or 'te' (last point)."""
    xs, ys = map(np.asarray, section["ss"])
    xp, yp = map(np.asarray, section["ps"])
    if stack == "le":
        return float(xs[0]), float(ys[0])
    if stack == "te":
        return float(xs[-1]), float(ys[-1])
    X = np.concatenate([xs, xp[::-1][1:-1]])
    Y = np.concatenate([ys, yp[::-1][1:-1]])
    return _centroid(X, Y)


def stack_sections(sections, radii, stack="centroid"):
    """3D coordinates of the sections (list of section dicts) at the radii [same unit as the sections].
    Returns a list of dict(r, ss=(X, Y, Z), ps=(X, Y, Z), shift=(dx, dy))."""
    out = []
    for sec, r in zip(sections, radii):
        x0, y0 = section_reference_point(sec, stack)
        res = dict(r=r, shift=(x0, y0))
        for side in ("ss", "ps"):
            x = np.asarray(sec[side][0]) - x0
            th = (np.asarray(sec[side][1]) - y0)/r
            res[side] = (x, r*np.sin(th), r*np.cos(th))
        out.append(res)
    return out


def write_sections_xyz(path, stacked, unit_scale=1.0):
    """Plain-text export: one block per section ('# section k r = ...'), suction surface LE -> TE then pressure
    surface TE -> LE (closed contour without repeating the edge points), columns X Y Z times unit_scale."""
    with open(path, "w") as f:
        for k, st in enumerate(stacked):
            f.write(f"# section {k} r = {st['r']*unit_scale:.9g}\n")
            Xs, Ys, Zs = st["ss"]
            Xp, Yp, Zp = st["ps"]
            X = np.concatenate([Xs, Xp[::-1][1:-1]])
            Y = np.concatenate([Ys, Yp[::-1][1:-1]])
            Z = np.concatenate([Zs, Zp[::-1][1:-1]])
            for a, b, c in zip(X, Y, Z):
                f.write(f"{a*unit_scale:.9g} {b*unit_scale:.9g} {c*unit_scale:.9g}\n")
