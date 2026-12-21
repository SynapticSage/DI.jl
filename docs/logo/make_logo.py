"""Draw the DI.jl logo: three tidy tables in Julia's three-dot colours,
joined by key links, beside a "DI.jl" wordmark.

Run:  python3 docs/logo/make_logo.py
Writes logo-light.svg, logo-dark.svg (wordmark, for the README header) and
mark.svg (square icon). Needs inkscape on PATH to turn text into outlines, so
the files render the same without the fonts; rsvg-convert for the PNGs.
"""
import os
import shutil
import subprocess
import sys

OUT = os.path.dirname(os.path.abspath(__file__))
FONT = "'Helvetica Neue', Helvetica, Arial, sans-serif"
# Julia's three dots: red, green, purple.
JULIA = ["#CB3C33", "#389826", "#9558B2"]
THEMES = {
    "light": dict(ink="#1d1d1f", ink2="#55555f", body="#ffffff", rows="#d9d9df", link="#8a8a96"),
    "dark": dict(ink="#f2f2f5", ink2="#a8a8b3", body="#1b1b20", rows="#3a3a44", link="#8a8a96"),
}


def table(cx, cy, color, t, w=78, h=62):
    """One tidy table: a coloured header, a key dot and two rows."""
    x, y = cx - w / 2, cy - h / 2
    return (
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{t["body"]}" '
        f'stroke="{color}" stroke-width="4"/>'
        f'<path d="M{x},{y + 10} a10,10 0 0 1 10,-10 h{w - 20} a10,10 0 0 1 10,10 v8 h-{w} z" '
        f'fill="{color}"/>'
        f'<circle cx="{x + 15}" cy="{y + 32}" r="6" fill="{color}"/>'
        f'<rect x="{x + 28}" y="{y + 29}" width="{w - 40}" height="6" rx="3" fill="{t["rows"]}"/>'
        f'<rect x="{x + 12}" y="{y + 45}" width="{w - 24}" height="6" rx="3" fill="{t["rows"]}"/>'
    )


def mark(t, ox=0, oy=0):
    """The icon in a 200x200 box: three tables at the corners of a triangle, linked."""
    pts = [(100, 46), (40, 150), (160, 150)]
    pts = [(x + ox, y + oy) for x, y in pts]
    links = "".join(
        f'<line x1="{a[0]}" y1="{a[1]}" x2="{b[0]}" y2="{b[1]}" stroke="{t["link"]}" '
        f'stroke-width="4" stroke-dasharray="7 7" stroke-linecap="round"/>'
        for a, b in [(pts[0], pts[1]), (pts[0], pts[2]), (pts[1], pts[2])])
    return links + "".join(table(x, y, c, t) for (x, y), c in zip(pts, JULIA))


def svg(w, h, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
            f'viewBox="0 0 {w} {h}">{body}</svg>\n')


def wordmark(t):
    body = mark(t, ox=10, oy=10)
    body += (f'<text x="250" y="138" font-family="{FONT}" font-size="112" font-weight="800" '
             f'fill="{t["ink"]}" letter-spacing="-2">DI<tspan fill="{JULIA[2]}" '
             f'font-weight="300">.jl</tspan></text>'
             f'<text x="254" y="184" font-family="{FONT}" font-size="22" fill="{t["ink2"]}">'
             f'tidy tables for neural and behavior data</text>')
    return svg(720, 220, body)


def main():
    files = {
        "logo-light": wordmark(THEMES["light"]),
        "logo-dark": wordmark(THEMES["dark"]),
        "mark": svg(220, 220, mark(THEMES["light"], ox=10, oy=10)),
    }
    for name, text in files.items():
        with open(os.path.join(OUT, name + ".svg"), "w") as f:
            f.write(text)
    if not shutil.which("inkscape") or not shutil.which("rsvg-convert"):
        sys.exit("inkscape and rsvg-convert are needed for outlines and PNGs; SVGs written with live text")
    for name in files:
        p = os.path.join(OUT, name + ".svg")
        subprocess.run(["inkscape", p, "--export-text-to-path", "--export-plain-svg",
                        "--export-filename", p], check=True, capture_output=True)
        subprocess.run(["rsvg-convert", "-z", "2", "-o", p[:-4] + ".png", p], check=True)
        print("wrote", name + ".svg + png")


if __name__ == "__main__":
    main()
