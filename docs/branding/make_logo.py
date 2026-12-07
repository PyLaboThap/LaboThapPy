"""Build the LaboThApPy logo files from the petal geometry and the wordmark font.

Writes into docs/source/_static/logo/:
  labothappy-mark.svg             the symbol in its gradient
  labothappy-mark-ink.svg         the symbol in one dark colour (print, stamps)
  labothappy-mark-white.svg       the symbol in white, for a coloured or dark ground
  labothappy-horizontal.svg       symbol + wordmark side by side, for a light ground
  labothappy-horizontal-dark.svg  the same, for a dark ground
  labothappy-stacked.svg          symbol above the wordmark, for a light ground
  labothappy-stacked-dark.svg     the same, for a dark ground
  labothappy-wordmark.svg         the wordmark alone
  labothappy-horizontal.png       1200 px wide, for the README on PyPI, which does not
                                  display SVG files served from GitHub
  labothappy-horizontal-dark.png  the same, for a dark ground
  favicon.svg, favicon.ico        browser-tab icon (the .ico holds 16, 32 and 48 px)
  labothappy-social.png           1280 x 640 social preview (GitHub repository settings)

The symbol is the first LaboThApPy logo redrawn (2026-12): each petal of the traced
original rebuilt from three or four anchors fitted to the trace, the left and right
petals mirrored about one axis, the top and bottom petals made symmetric. Only the
left half is stored below; the right half is its mirror image.

The wordmark is Plus Jakarta Sans Bold and the tagline Inter, both under the SIL Open
Font License. They are set with HarfBuzz, so kerning is applied as a browser would,
and converted to outlines: the files look the same whether the fonts are installed
or not. The fonts are downloaded once into docs/branding/fonts/ (ignored by git), from a
pinned commit of the Google Fonts repository.

Needs fonttools, uharfbuzz and Pillow, and Inkscape for the PNG exports. Edit the
RUN CONFIGURATION block and run the file.
"""
import re
import subprocess
import urllib.request
from pathlib import Path

import uharfbuzz as hb
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from PIL import Image

# --------------------------------------------------------------------------- #
# RUN CONFIGURATION
# --------------------------------------------------------------------------- #
INKSCAPE = r"C:\Program Files\Inkscape\bin\inkscape.exe"
NAME = "LaboThApPy"
# The project's subtitle, one tuple entry per line of the social preview.
TAGLINE = ("An open-source tool for advanced thermodynamic cycle simulation,",
           "designed for researchers and engineers.")

# Colours. The gradient runs from the top of the symbol to its bottom.
GRADIENT = [(0.0, "#F7A21B"), (0.5, "#EA5A0C"), (1.0, "#C2311B")]
INK = "#16181D"           # wordmark on a light ground, one-colour symbol
PAPER = "#F3F4F6"         # wordmark on a dark ground
GREY = "#5B616E"          # tagline

# Wordmark weight, and proportions of the lockups in units of the font size S.
WORD_WEIGHT = 700         # Plus Jakarta Sans Bold
TRACKING = -0.01          # letter spacing, in em
H_MARK_HORIZONTAL = 1.45  # symbol height beside the wordmark
GAP_HORIZONTAL = 0.42     # space between symbol and wordmark
H_MARK_STACKED = 3.9      # symbol height above the wordmark
GAP_STACKED = 0.5

FONT_COMMIT = {"plusjakartasans": "8b11abe44fd77de37dc0b451d782c2b21335d684",
               "inter": "dbfdcd6cf817c18d0ea706577a40d9c490f2d821"}
FONT_FILE = {"plusjakartasans": "PlusJakartaSans[wght].ttf",
             "inter": "Inter[opsz,wght].ttf"}
# --------------------------------------------------------------------------- #

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "source" / "_static" / "logo"
FONTS = HERE / "fonts"

# Left half of the symbol, 1000 units high, y pointing down. T and B are the top and
# bottom petals (already symmetric about AXIS); UL, SL and LL the upper, side and
# lower petals on the left, mirrored to give UR, SR and LR.
AXIS = 499.04
HALF = {
    "T": "M 499.1 0.0 C 540.2 82.1 604.3 166.8 601.3 222.3 C 596.5 310.3 528.8 452.3 499.1 517.0 "
         "C 469.3 452.3 401.5 310.3 396.7 222.3 C 393.8 166.8 457.9 82.1 499.1 0.0Z",
    "UL": "M 127.7 199.9 C 188.9 221.7 305.0 244.6 309.0 265.0 C 316.5 302.7 349.8 450.7 396.1 538.4 "
          "C 313.3 516.0 244.6 500.6 202.4 443.6 C 158.6 384.3 149.3 271.2 127.7 199.9Z",
    "SL": "M 0.0 518.2 C -0.9 520.0 91.0 477.1 99.2 480.8 C 113.2 487.1 142.9 539.2 170.0 582.0 "
          "C 100.1 592.2 110.5 602.4 0.0 518.2Z",
    "LL": "M 431.6 609.7 C 377.4 614.0 280.9 578.0 226.4 606.7 C 164.0 639.4 163.4 754.0 128.4 825.7 "
          "C 195.8 812.8 282.9 816.9 318.2 788.9 C 351.9 762.1 388.9 670.9 431.6 609.7Z",
    "B": "M 499.1 613.0 C 524.7 676.1 585.6 774.8 589.2 823.9 C 591.0 848.9 533.1 939.7 499.1 1000.0 "
         "C 465.1 939.7 407.0 848.9 408.9 823.9 C 412.6 774.8 473.4 676.1 499.1 613.0Z",
}


def mirror(d):
    """Mirror a path of absolute M/C/Z commands about x = AXIS."""
    out, is_x = [], True
    for tok in re.findall(r"[MCZ]|-?\d+\.?\d*", d):
        if tok in "MCZ":
            out.append(tok)
            continue
        v = float(tok)
        out.append(f"{2 * AXIS - v:.1f}" if is_x else tok)
        is_x = not is_x
    return " ".join(out).replace(" Z", "Z")


PETALS = dict(HALF)
PETALS.update({"UR": mirror(HALF["UL"]), "SR": mirror(HALF["SL"]), "LR": mirror(HALF["LL"])})


def mark_box():
    """Bounding box (x0, y0, x1, y1) of the symbol, from points sampled on its curves."""
    xs, ys = [], []
    for d in PETALS.values():
        v = [float(t) for t in re.findall(r"-?\d+\.?\d*", d)]
        pts = list(zip(v[0::2], v[1::2]))
        for i in range(0, len(pts) - 1, 3):
            p0, p1, p2, p3 = pts[i:i + 4]
            for k in range(41):
                t = k / 40
                a, b, c, e = (1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t ** 2, t ** 3
                xs.append(a * p0[0] + b * p1[0] + c * p2[0] + e * p3[0])
                ys.append(a * p0[1] + b * p1[1] + c * p2[1] + e * p3[1])
    return min(xs), min(ys), max(xs), max(ys)


MX0, MY0, MX1, MY1 = mark_box()
MARK_W, MARK_H = MX1 - MX0, MY1 - MY0


def mark(x, y, height, colour=None, gid="g"):
    """The symbol scaled to `height`, top-left corner at (x, y); gradient unless `colour`."""
    s = height / MARK_H
    if colour is None:
        stops = "".join(f'<stop offset="{o}" stop-color="{c}"/>' for o, c in GRADIENT)
        defs = (f'<defs><linearGradient id="{gid}" gradientUnits="userSpaceOnUse" '
                f'x1="0" y1="{MY0:.1f}" x2="0" y2="{MY1:.1f}">{stops}</linearGradient></defs>')
        fill = f"url(#{gid})"
    else:
        defs, fill = "", colour
    paths = "".join(f'<path d="{d}"/>' for d in PETALS.values())
    return (f'{defs}<g transform="translate({x - MX0 * s:.2f} {y - MY0 * s:.2f}) scale({s:.5f})" '
            f'fill="{fill}">{paths}</g>')


def font_path(family):
    """Local copy of a Google Fonts file, downloaded once from a pinned commit."""
    path = FONTS / FONT_FILE[family]
    if not path.exists():
        FONTS.mkdir(exist_ok=True)
        name = FONT_FILE[family].replace("[", "%5B").replace("]", "%5D")
        url = (f"https://raw.githubusercontent.com/google/fonts/{FONT_COMMIT[family]}"
               f"/ofl/{family}/{name}")
        urllib.request.urlretrieve(url, path)
    return path


def text(string, family, size, variations, tracking=0.0):
    """Shape `string` with HarfBuzz and return its outline and ink box.

    The baseline is at y = 0 and the pen starts at x = 0. Returns the SVG path data and
    the ink box (left, top, right, bottom) in the same units, y pointing down.
    """
    face = hb.Face(hb.Blob.from_file_path(str(font_path(family))))
    font = hb.Font(face)
    font.set_variations(variations)
    buf = hb.Buffer()
    buf.add_str(string)
    buf.guess_segment_properties()
    hb.shape(font, buf, {"kern": True, "liga": True})
    scale = size / face.upem
    parts, x = [], 0
    left = top = float("inf")
    right = bottom = float("-inf")
    for info, pos in zip(buf.glyph_infos, buf.glyph_positions):
        pen = SVGPathPen(None)
        ox, oy = x + pos.x_offset, pos.y_offset
        font.draw_glyph_with_pen(info.codepoint, TransformPen(pen, (scale, 0, 0, -scale, ox * scale, -oy * scale)))
        parts.append(pen.getCommands())
        ext = font.get_glyph_extents(info.codepoint)
        if ext is not None and ext.width:
            left = min(left, (ox + ext.x_bearing) * scale)
            right = max(right, (ox + ext.x_bearing + ext.width) * scale)
            top = min(top, -(oy + ext.y_bearing) * scale)
            bottom = max(bottom, -(oy + ext.y_bearing + ext.height) * scale)
        x += pos.x_advance + tracking * face.upem
    return " ".join(p for p in parts if p), (left, top, right, bottom)


def cap_height(family, variations):
    """Height of the capital H above the baseline, in em."""
    face = hb.Face(hb.Blob.from_file_path(str(font_path(family))))
    font = hb.Font(face)
    font.set_variations(variations)
    ext = font.get_glyph_extents(font.get_nominal_glyph(ord("H")))
    return ext.y_bearing / face.upem


def svg(width, height, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" '
            f'viewBox="0 0 {width:.2f} {height:.2f}" role="img" aria-label="{title}">'
            f"<title>{title}</title>{body}</svg>\n")


WORD_VAR = {"wght": WORD_WEIGHT}


def horizontal(size, word_colour, gid):
    """Symbol beside the wordmark; the cap height is centred on the symbol."""
    word, (l, t, r, b) = text(NAME, "plusjakartasans", size, WORD_VAR, TRACKING)
    h = H_MARK_HORIZONTAL * size
    w_mark = MARK_W * h / MARK_H
    baseline = h / 2 + cap_height("plusjakartasans", WORD_VAR) * size / 2
    x_word = w_mark + GAP_HORIZONTAL * size - l
    y_min, y_max = min(0.0, baseline + t), max(h, baseline + b)
    body = (f'<g transform="translate(0 {-y_min:.2f})">{mark(0, 0, h, gid=gid)}'
            f'<path d="{word}" fill="{word_colour}" transform="translate({x_word:.2f} {baseline:.2f})"/></g>')
    return x_word + r, y_max - y_min, body


def stacked(size, word_colour, gid):
    """Symbol centred above the wordmark."""
    word, (l, t, r, b) = text(NAME, "plusjakartasans", size, WORD_VAR, TRACKING)
    h = H_MARK_STACKED * size
    w_mark, w_word = MARK_W * h / MARK_H, r - l
    width = max(w_mark, w_word)
    baseline = h + GAP_STACKED * size - t
    body = (mark((width - w_mark) / 2, 0, h, gid=gid) +
            f'<path d="{word}" fill="{word_colour}" '
            f'transform="translate({(width - w_word) / 2 - l:.2f} {baseline:.2f})"/>')
    return width, baseline + b, body


def export_png(source, target, width, height=None):
    args = [INKSCAPE, str(source), "--export-type=png", f"--export-filename={target}",
            f"--export-width={width}"]
    if height:
        args.append(f"--export-height={height}")
    subprocess.run(args, check=True, capture_output=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    write = lambda name, content: (OUT / name).write_text(content, encoding="utf-8")

    # The symbol alone, in its three colourings.
    for suffix, colour in (("", None), ("-ink", INK), ("-white", "#FFFFFF")):
        write(f"labothappy-mark{suffix}.svg",
              svg(MARK_W, MARK_H, mark(0, 0, MARK_H, colour=colour), f"{NAME} symbol"))

    # Lockups, drawn at a 100-unit font size.
    for kind, build in (("horizontal", horizontal), ("stacked", stacked)):
        for suffix, colour in (("", INK), ("-dark", PAPER)):
            w, h, body = build(100, colour, "g")
            write(f"labothappy-{kind}{suffix}.svg", svg(w, h, body, NAME))
    word, (l, t, r, b) = text(NAME, "plusjakartasans", 100, WORD_VAR, TRACKING)
    write("labothappy-wordmark.svg",
          svg(r - l, b - t, f'<path d="{word}" fill="{INK}" transform="translate({-l:.2f} {-t:.2f})"/>', NAME))
    for suffix in ("", "-dark"):
        export_png(OUT / f"labothappy-horizontal{suffix}.svg", OUT / f"labothappy-horizontal{suffix}.png", 1200)

    # Browser-tab icon: the symbol on a transparent square with a little air around it.
    pad = 0.04 * MARK_H
    side = max(MARK_W, MARK_H) + 2 * pad
    write("favicon.svg", svg(side, side, mark((side - MARK_W) / 2, (side - MARK_H) / 2, MARK_H), NAME))
    big = OUT / "favicon-256.png"
    export_png(OUT / "favicon.svg", big, 256, 256)
    Image.open(big).save(OUT / "favicon.ico", sizes=[(16, 16), (32, 32), (48, 48)])
    big.unlink()

    # Social preview: the horizontal lockup with the tagline under the wordmark, both
    # ranged left on the wordmark's first letter; the whole block centred on 1280 x 640.
    w, h, body = horizontal(100, INK, "s")
    k = 660 / w
    indent = (MARK_W * H_MARK_HORIZONTAL * 100 / MARK_H + GAP_HORIZONTAL * 100) * k
    size, leading, gap = 30, 44, 40      # tagline size, line spacing, space below the lockup
    lines = [text(line, "inter", size, {"wght": 400, "opsz": 28}) for line in TAGLINE]
    cap = cap_height("inter", {"wght": 400, "opsz": 28}) * size
    width = max(w * k, indent + max(tr - tl for _, (tl, _t, tr, _b) in lines))
    block = h * k + gap + cap + leading * (len(lines) - 1)
    x0, y0 = (1280 - width) / 2, (640 - block) / 2
    social = (f'<rect width="1280" height="640" fill="#FFFFFF"/>'
              f'<g transform="translate({x0:.2f} {y0:.2f}) scale({k:.5f})">{body}</g>')
    for i, (tag, (tl, tt, tr, tb)) in enumerate(lines):
        baseline = y0 + h * k + gap + cap + leading * i
        social += (f'<path d="{tag}" fill="{GREY}" '
                   f'transform="translate({x0 + indent - tl:.2f} {baseline:.2f})"/>')
    social_svg = OUT / "labothappy-social.svg"
    social_svg.write_text(svg(1280, 640, social, f"{NAME} social preview"), encoding="utf-8")
    export_png(social_svg, OUT / "labothappy-social.png", 1280, 640)
    social_svg.unlink()

    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
