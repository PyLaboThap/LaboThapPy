"""Download the documentation's web fonts so that the docs serve them themselves.

Writes into docs/source/_static/fonts/:
  *.woff2          one variable-weight file per font, style and character subset
  fonts.css        the @font-face rules, loaded by conf.py (html_css_files)
  LICENSE-*.txt    the SIL Open Font License of each font

Serving the fonts from the docs, rather than from Google Fonts, keeps readers'
browsers from contacting a third party. The files come from Fontsource, which
repackages the Google Fonts releases, at the pinned versions below. Only the
subsets the docs need are kept (Latin, extended Latin, and Greek for symbols).

Needs nothing beyond the standard library. Edit the RUN CONFIGURATION block and run
the file; run it again only to change a version or a subset.
"""
import re
import urllib.request
from pathlib import Path

# --------------------------------------------------------------------------- #
# RUN CONFIGURATION
# --------------------------------------------------------------------------- #
# Fontsource package -> CSS family name, version, styles and character subsets.
FONTS = {
    "inter": ("Inter", "5.3.0", ("normal", "italic"), ("latin", "latin-ext", "greek")),
    "sora": ("Sora", "5.3.0", ("normal",), ("latin", "latin-ext")),
    "jetbrains-mono": ("JetBrains Mono", "5.3.0", ("normal",), ("latin", "latin-ext", "greek")),
}
# --------------------------------------------------------------------------- #

OUT = Path(__file__).resolve().parent.parent / "source" / "_static" / "fonts"
CDN = "https://cdn.jsdelivr.net/npm/@fontsource-variable/{pkg}@{version}/{path}"


def fetch(url):
    with urllib.request.urlopen(url) as response:
        return response.read()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rules = ["/* Built by docs/branding/fetch_fonts.py from Fontsource; do not edit. */"]
    for pkg, (family, version, styles, subsets) in FONTS.items():
        for style in styles:
            sheet = "index.css" if style == "normal" else "wght-italic.css"
            css = fetch(CDN.format(pkg=pkg, version=version, path=sheet)).decode()
            for subset in subsets:
                name = f"{pkg}-{subset}-wght-{style}"
                block = re.search(r"/\* " + re.escape(name) + r" \*/\s*@font-face\s*\{([^}]*)\}", css)
                if block is None:
                    print(f"  {name}: not in Fontsource's stylesheet, skipped")
                    continue
                body = block.group(1)
                weight = re.search(r"font-weight:\s*([^;]+);", body).group(1)
                urange = re.search(r"unicode-range:\s*([^;]+);", body).group(1)
                file = f"{name}.woff2"
                (OUT / file).write_bytes(fetch(CDN.format(pkg=pkg, version=version, path=f"files/{file}")))
                rules.append(
                    f"@font-face {{\n  font-family: '{family}';\n  font-style: {style};\n"
                    f"  font-display: swap;\n  font-weight: {weight};\n"
                    f"  src: url(./{file}) format('woff2');\n  unicode-range: {urange};\n}}")
        (OUT / f"LICENSE-{pkg}.txt").write_bytes(fetch(CDN.format(pkg=pkg, version=version, path="LICENSE")))
    (OUT / "fonts.css").write_text("\n\n".join(rules) + "\n", encoding="utf-8")
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
