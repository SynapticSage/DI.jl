"""Draw the README figures for DI.jl as SVG, then render PNGs beside them.

Run:  python3 docs/figures/make_figures.py
Needs rsvg-convert on PATH for the PNGs (brew install librsvg).

Every figure is a schematic: column names, function names and file names come
from src/ (and DIutils.filtreg); the times, spike positions and counts drawn
are illustrative, not recorded data.
"""
import os
import shutil
import subprocess
import sys
from xml.sax.saxutils import escape

OUT = os.path.dirname(os.path.abspath(__file__))

FONT = "'Helvetica Neue', Helvetica, Arial, sans-serif"
MONO = "Menlo, Consolas, 'DejaVu Sans Mono', monospace"
INK, INK2, MUTED = "#1d1d1f", "#55555f", "#8a8a96"
LINE, PANEL = "#d9d9df", "#f5f5f7"
# One hue per table kind (validated as a categorical set; every use is also labelled).
C = dict(behavior="#00a888", spikes="#425BB5", cells="#6a4ce2",
         lfp="#d28e05", events="#ec4647", task="#008a17")


def tint(hex_color, a):
    """Mix a hex colour with white; a=1 is the colour, a=0 is white."""
    r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
    mix = lambda c: round(255 - (255 - c) * a)
    return "#%02x%02x%02x" % (mix(r), mix(g), mix(b))


class SVG:
    def __init__(self, w, h):
        self.w, self.h, self.parts = w, h, []

    def add(self, s):
        self.parts.append(s)

    def rect(self, x, y, w, h, fill="none", stroke="none", rx=0, sw=1, extra=""):
        self.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" '
                 f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def text(self, x, y, s, size=14.0, weight=400, fill=INK, anchor="start",
             family=FONT, style="normal"):
        self.add(f'<text x="{x}" y="{y}" font-family="{family}" font-size="{size}" '
                 f'font-weight="{weight}" font-style="{style}" fill="{fill}" '
                 f'text-anchor="{anchor}" xml:space="preserve">{escape(s)}</text>')

    def mono(self, x, y, s, size=13.0, **kw):
        self.text(x, y, s, size=size, family=MONO, **kw)

    def line(self, x1, y1, x2, y2, stroke=MUTED, sw=1.5, dash=None, marker=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        m = f' marker-end="url(#{marker})"' if marker else ""
        self.add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" '
                 f'stroke-width="{sw}" stroke-linecap="round"{d}{m}/>')

    def path(self, d, stroke=MUTED, sw=1.5, fill="none", dash=None, marker=None):
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        m = f' marker-end="url(#{marker})"' if marker else ""
        self.add(f'<path d="{d}" stroke="{stroke}" stroke-width="{sw}" fill="{fill}" '
                 f'stroke-linecap="round" stroke-linejoin="round"{ds}{m}/>')

    def circle(self, cx, cy, r, fill, stroke="none", sw=1):
        self.add(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{fill}" stroke="{stroke}" '
                 f'stroke-width="{sw}"/>')

    def title(self, title, subtitle):
        self.text(40, 48, title, size=24, weight=700)
        self.text(40, 76, subtitle, size=15, fill=INK2)

    def save(self, name):
        markers = "".join(
            f'<marker id="arrow-{k}" viewBox="0 0 10 10" refX="9" refY="5" '
            f'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M0,0 L10,5 L0,10 z" fill="{v}"/></marker>'
            for k, v in dict(muted=MUTED, ink=INK2, **C).items())
        svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" '
               f'height="{self.h}" viewBox="0 0 {self.w} {self.h}">'
               f'<defs>{markers}</defs>'
               f'<rect width="{self.w}" height="{self.h}" fill="#ffffff"/>'
               + "\n".join(self.parts) + "</svg>\n")
        path = os.path.join(OUT, name + ".svg")
        with open(path, "w") as f:
            f.write(svg)
        return path


def card(s, x, y, w, name, grain, cols, color, fmt, keys=(), row_h=22):
    """A table drawn as a card. Returns (height, {column: row centre y})."""
    head = 54
    h = head + 10 + row_h * len(cols) + 6
    s.rect(x, y, w, h, fill="#ffffff", stroke=LINE, rx=10)
    s.add(f'<path d="M{x},{y + 10} a10,10 0 0 1 10,-10 h{w - 20} a10,10 0 0 1 10,10 '
          f'v{head - 10} h-{w} z" fill="{tint(color, 0.13)}"/>')
    s.rect(x, y + 12, 5, head - 24, fill=color, rx=2)
    s.text(x + 16, y + 25, name, size=17, weight=700)
    s.text(x + 16, y + 44, grain, size=12.5, fill=INK2)
    bw = 8 * len(fmt) + 14
    s.rect(x + w - bw - 10, y + 12, bw, 20, fill="#ffffff", stroke=tint(color, 0.6), rx=10)
    s.mono(x + w - bw / 2 - 10, y + 26, fmt, size=11, fill=INK2, anchor="middle")
    ys = {}
    for i, col in enumerate(cols):
        cy = y + head + 10 + row_h * i + row_h / 2
        ys[col] = cy
        if col in keys:
            s.circle(x + 20, cy, 4, color)
            s.mono(x + 32, cy + 4.5, col, weight=700)
        elif col.startswith("+"):
            s.text(x + 32, cy + 4.5, col[1:].strip(), size=12.5, fill=INK2, style="italic")
        else:
            s.mono(x + 32, cy + 4.5, col, fill=INK)
    return h, ys


def chip(s, x, y, label, color, w=None, size=13):
    w = w or 8.2 * len(label) + 22
    s.rect(x, y, w, 26, fill=tint(color, 0.14), stroke=tint(color, 0.7), rx=13)
    s.mono(x + w / 2, y + 17.5, label, size=size, anchor="middle")
    return w


def code_block(s, x, y, w, lines, size=13.0, lh=20):
    h = 22 + lh * len(lines)
    s.rect(x, y, w, h, fill=PANEL, stroke=LINE, rx=8)
    for i, ln in enumerate(lines):
        fill = MUTED if ln.lstrip().startswith("#") else INK
        s.mono(x + 16, y + 26 + lh * i, ln, size=size, fill=fill)
    return h


# --------------------------------------------------------------------------
# 1. Data model: one tidy table per source, joined by shared keys
# --------------------------------------------------------------------------
def fig_data_model():
    s = SVG(1200, 800)
    s.title("DI.jl data model: one tidy table per data source",
            "Each row is one observation and each column one property. "
            "Tables share key columns, so any table can borrow columns from another.")
    top = 130
    A = [  # time-indexed tables
        (40, 270, "behavior", "one row = one camera frame", "behavior",
         ["time", "epoch", "x, y", "velVec  (complex)", "speed", "traj, block",
          "correct, cuemem", "startWell, stopWell", "+ added on load: homewell,",
          "+ hatraj, ha, poke, moving,", "+ immobility"], "arrow"),
        (340, 240, "spikes", "one row = one spike", "spikes",
         ["time", "unit", "area", "epoch", "areaunit",
          "+ any behavior column,", "+ via register()"], "arrow"),
        (610, 250, "lfp", "one row = one sample, one tetrode", "lfp",
         ["time", "tetrode", "broadraw", "+ other NetCDF variables", "+ one file per tetrode"], "nc"),
        (890, 270, "ripples · cycles", "one row = one event", "events",
         ["time", "start, stop", "+ event properties", "+ cycles: one file per tetrode"],
         "arrow"),
    ]
    keys = {"time", "unit", "tetrode", "epoch", "start, stop"}
    heights, rows = {}, {}
    for x, w, name, grain, kind, cols, fmt in A:
        h, ys = card(s, x, top, w, name, grain, cols, C[kind], fmt, keys)
        heights[name], rows[name] = (x, w, h), ys

    # shared clock: a rail through the 'time' rows of the time-indexed tables
    ty = rows["behavior"]["time"]
    for (x1, w1, _), (x2, _, _) in zip(list(heights.values())[:-1], list(heights.values())[1:]):
        s.line(x1 + w1, ty, x2, ty, stroke=INK2, sw=2.5)
    s.text(600, top - 14, "shared clock: every time column is centred on the first behavior frame",
           size=13, fill=INK2, anchor="middle", style="italic")

    btop = top + max(h for _, _, h in heights.values()) + 80
    B = [
        (40, 270, "task", "maze geometry, per epoch", "task", ["epoch", "x, y  (px → cm)"], "arrow"),
        (340, 240, "cells", "one row = one sorted unit", "cells",
         ["unit", "tetrode", "area", "meanrate, numspikes", "celltype  (:pyr | :int)",
          "+ tagged tables join on unit"], "arrow"),
        (610, 250, "tetrode", "one row = one tetrode", "cells",
         ["tetrode", "area", "n_cells, numspikes", "+ summarised from cells"], "derived"),
    ]
    for x, w, name, grain, kind, cols, fmt in B:
        h, ys = card(s, x, btop, w, name, grain, cols, C[kind], fmt, keys)
        heights[name], rows[name] = (x, w, h), ys

    def vlink(a, label, color):
        xa, wa, ha = heights[a]
        x = xa + wa / 2
        y1, y2 = top + ha + 6, btop - 6
        s.line(x, y1, x, y2, stroke=color, sw=2, dash="5 5")
        s.rect(x - 4.2 * len(label) - 10, (y1 + y2) / 2 - 12, 8.4 * len(label) + 20, 24,
               fill="#ffffff", stroke=color, rx=12)
        s.mono(x, (y1 + y2) / 2 + 4.5, label, size=12.5, anchor="middle", weight=700)

    vlink("behavior", "epoch", C["task"])
    vlink("spikes", "unit", C["spikes"])
    vlink("lfp", "tetrode", C["lfp"])
    # cells.tetrode -> tetrode.tetrode
    cy, ty2 = rows["cells"]["tetrode"], rows["tetrode"]["tetrode"]
    s.path(f"M{340 + 240},{cy} H595 V{ty2} H610", stroke=C["cells"], sw=2, dash="5 5")

    # legend box on the right of row B
    lx, ly = 890, btop
    s.rect(lx, ly, 270, 168, fill=PANEL, stroke=LINE, rx=10)
    s.text(lx + 16, ly + 28, "How to read this", size=14, weight=700)
    s.circle(lx + 22, ly + 52, 4, INK2)
    s.mono(lx + 34, ly + 56.5, "key", size=13, weight=700)
    s.text(lx + 72, ly + 56, "column shared between tables", size=12.5, fill=INK2)
    s.line(lx + 16, ly + 78, lx + 56, ly + 78, stroke=INK2, sw=2, dash="5 5")
    s.text(lx + 66, ly + 82, "join on that key", size=12.5, fill=INK2)
    s.line(lx + 16, ly + 104, lx + 56, ly + 104, stroke=INK2, sw=2.5)
    s.text(lx + 66, ly + 108, "align on time (nearest sample)", size=12.5, fill=INK2)
    s.text(lx + 16, ly + 134, "italic = derived or optional", size=12.5, fill=INK2, style="italic")
    s.text(lx + 16, ly + 154, "badge = file format on disk", size=12.5, fill=INK2)

    fy = s.h - 34
    s.text(40, fy, "On disk:", size=13, weight=700, fill=INK2)
    s.mono(110, fy, "datadir(\"exp_raw\", \"visualize_raw_neural\", \"{animal}_{day}_{kind}[_tag].{arrow|csv|nc}\")",
           size=12.5, fill=INK2)
    return s.save("01-data-model")


# --------------------------------------------------------------------------
# 2. One call loads many sources through name-keyed registries
# --------------------------------------------------------------------------
def fig_load():
    s = SVG(1200, 690)
    s.title("DI.load: ask for sources by name, get aligned tables back",
            "Three dictionaries keyed by the same names map each source to its path, "
            "loader and saver. A new data type is one entry in each.")
    code_block(s, 40, 104, 1120, [
        'spikes, beh, ripples, cells = DI.load("RY16", 36;',
        '    data_source = ["spikes", "behavior", "ripples", "cells"])',
    ], size=14, lh=22)

    srcs = [("spikes", "spikes", "spikespath", "load_spikes", "RY16_36_labeled_spiking.arrow"),
            ("behavior", "behavior", "behaviorpath", "load_behavior", "RY16_36_beh.arrow"),
            ("ripples", "events", "ripplespath", "load_ripples", "RY16_36_ripple.arrow"),
            ("cells", "cells", "cellpath", "load_cells", "RY16_36_cell.arrow")]
    cols = [(40, "1  name"), (210, "2  path_functions[name]"), (420, "3  load_functions[name]"),
            (620, "4  file read")]
    hy = 210
    for x, lab in cols:
        s.text(x, hy, lab, size=13, weight=700, fill=INK2)
    for i, (name, kind, pf, lf, fn) in enumerate(srcs):
        y = hy + 22 + i * 46
        w = chip(s, 40, y, name, C[kind], w=130)
        s.line(40 + w + 6, y + 13, 204, y + 13, marker="arrow-muted")
        s.mono(212, y + 18, pf, size=13)
        s.line(340, y + 13, 414, y + 13, marker="arrow-muted")
        s.mono(422, y + 18, lf, size=13)
        s.line(546, y + 13, 614, y + 13, marker="arrow-muted")
        s.mono(622, y + 18, fn, size=12.5, fill=INK2)

    # 5: clock alignment, before and after on one time axis
    x0, y0 = 40, 420
    s.text(x0, y0, "5  align clocks", size=13, weight=700, fill=INK2)
    s.text(x0, y0 + 22, "behavior loads first and its first timestamp t₀ becomes 0. The other "
           "sources load in parallel (Threads.@threads), and every column", size=13, fill=INK2)
    s.text(x0, y0 + 40, "named in time_vars[name] (time, start, stop) has t₀ subtracted, "
           "so all returned tables share one clock.", size=13, fill=INK2)
    bars = [("behavior", "behavior", 0.00, 0.46), ("spikes", "spikes", 0.01, 0.44),
            ("ripples", "events", 0.04, 0.43)]
    ax0, ax1 = 150, 1160
    span = ax1 - ax0
    X = lambda t: ax0 + t * span
    t0 = 0.52                      # where the recording sits on the acquisition clock
    for blk, (label, off) in enumerate([("as recorded", t0), ("as returned", 0.0)]):
        by = y0 + 66 + blk * 92
        s.text(x0, by + 12, label, size=12.5, weight=700, fill=INK2)
        for j, (nm, kind, a, b) in enumerate(bars):
            yy = by + 20 + j * 18
            s.text(x0 + 10, yy + 11, nm, size=11.5, fill=INK2)
            s.rect(X(a + off), yy + 1, X(b + off) - X(a + off), 12, fill=C[kind], rx=4)
    axy = y0 + 66 + 2 * 92 - 6
    s.line(ax0, axy, ax1, axy, stroke=LINE, sw=1.5)
    for t, lab in [(0.0, "0"), (t0, "t₀")]:
        s.line(X(t), y0 + 70, X(t), axy + 4, stroke=INK2, sw=1.2, dash="3 3")
        s.text(X(t), axy + 20, lab, size=12.5, fill=INK2, anchor="middle")
    s.path(f"M{X(t0) - 8},{y0 + 110} C{X(t0) - 120},{y0 + 110} {X(0.3)},{y0 + 160} {X(0.24)},{y0 + 166}",
           stroke=INK2, sw=1.6, marker="arrow-ink")
    s.text(X(0.40), y0 + 104, "− t₀", size=13, weight=700, fill=INK2)
    s.text(ax1, axy + 20, "time", size=12, fill=MUTED, anchor="end")

    # right column: what the registries buy you
    rx, ry = 920, 210
    s.rect(rx, ry - 22, 240, 196, fill=PANEL, stroke=LINE, rx=10)
    s.text(rx + 16, ry + 4, "Same names, three dicts", size=14, weight=700)
    for j, ln in enumerate(["load_functions", "save_functions", "path_functions"]):
        s.mono(rx + 16, ry + 30 + j * 22, ln, size=13)
    s.text(rx + 16, ry + 112, "time_vars, also keyed by name,", size=12.5, fill=INK2)
    s.text(rx + 16, ry + 130, "lists the columns to shift.", size=12.5, fill=INK2)
    s.text(rx + 16, ry + 160, "tables_to_type() converts CSV → Arrow", size=12, fill=INK2)
    return s.save("02-load")


# --------------------------------------------------------------------------
# 3. register: move columns between tables by nearest time
# --------------------------------------------------------------------------
def fig_register():
    s = SVG(1200, 640)
    s.title("register: borrow columns across tables by nearest time",
            "Spikes arrive at irregular times; behavior is sampled once per camera frame. "
            "register copies the nearest frame's columns onto each spike.")
    x0, x1 = 130, 1160
    fps_n = 31
    dx = (x1 - x0) / (fps_n - 1)
    gap = set(range(19, 23))          # dropped frames
    frames = [i for i in range(fps_n) if i not in gap]
    by = 150
    s.text(40, by + 5, "behavior", size=14, weight=700)
    s.text(40, by + 23, "frames", size=12, fill=INK2)
    # trajectory band under the frames
    split = 11
    s.rect(x0 - 8, by + 18, split * dx, 16, fill=tint(C["behavior"], 0.18), rx=4)
    s.rect(x0 - 8 + split * dx + 2, by + 18, (fps_n - 1 - split) * dx + 14, 16,
           fill=tint(C["behavior"], 0.36), rx=4)
    s.text(x0, by + 30.5, "traj 3", size=11.5, fill=INK)
    s.text(x0 + split * dx + 10, by + 30.5, "traj 4", size=11.5, fill=INK)
    for i in frames:
        s.circle(x0 + i * dx, by, 5, C["behavior"])
    gx = x0 + (min(gap) - 0.5) * dx
    s.text(gx + 2 * dx, by - 14, "dropped frames: a spike here gets missing", size=11.5,
           fill=C["events"], anchor="middle")
    s.rect(gx, by - 8, len(gap) * dx, 16, fill="none", stroke=MUTED, rx=4, extra='stroke-dasharray="3 3"')

    units = [(7, [0.6, 4.3, 9.8, 15.2, 25.6]), (12, [2.2, 7.4, 12.9, 20.6, 28.1]),
             (31, [5.6, 11.3, 17.4, 23.4, 26.7])]
    uy0 = by + 90
    s.text(40, uy0 - 26, "spikes", size=14, weight=700)
    for k, (u, ts) in enumerate(units):
        y = uy0 + k * 34
        s.mono(40, y + 5, f"unit {u}", size=12.5, fill=INK2)
        s.line(x0 - 10, y, x1 + 4, y, stroke=PANEL, sw=8)
        for t in ts:
            sx = x0 + t * dx
            nearest = min(frames, key=lambda f: abs(f - t))
            miss = abs(nearest - t) > 1.2   # outside tolerance (schematic)
            fx = x0 + nearest * dx
            if miss:
                s.line(sx, y - 9, sx, by + 40, stroke=C["events"], sw=1.5, dash="2 3")
            else:
                s.path(f"M{sx},{y - 9} L{fx},{by + 40}", stroke=tint(C["behavior"], 0.75), sw=1.3)
            s.line(sx, y - 9, sx, y + 9, stroke=C["spikes"], sw=3)

    # axis
    ay = uy0 + 3 * 34
    s.line(x0, ay, x1, ay, stroke=LINE)
    for i in range(0, fps_n, 5):
        s.line(x0 + i * dx, ay, x0 + i * dx, ay + 5, stroke=LINE)
        s.text(x0 + i * dx, ay + 20, f"{i / 30:.2f}", size=11.5, fill=MUTED, anchor="middle")
    s.text(x1, ay + 38, "time (s); frames every 1/30 s", size=11.5, fill=MUTED, anchor="end")

    # resulting table
    ty = ay + 70
    s.text(40, ty, "spikes after register", size=14, weight=700)
    hdr = [("time", C["spikes"]), ("unit", C["spikes"]), ("x", C["behavior"]),
           ("speed", C["behavior"]), ("traj", C["behavior"])]
    cx = [40, 140, 220, 300, 390]
    rows = [(4.3, 7), (7.4, 12), (12.9, 12), (20.6, 12), (23.4, 31)]
    rh = 24
    s.rect(32, ty + 12, 440, rh * (len(rows) + 1) + 8, fill="#ffffff", stroke=LINE, rx=8)
    s.rect(212, ty + 14, 258, rh * (len(rows) + 1) + 4, fill=tint(C["behavior"], 0.1), rx=6)
    for (h, _), x in zip(hdr, cx):
        s.mono(x, ty + 32, h, size=12.5, weight=700, fill=INK)
    for j, (t, u) in enumerate(rows):
        y = ty + 32 + rh * (j + 1)
        nearest = min(frames, key=lambda f: abs(f - t))
        miss = abs(nearest - t) > 1.2
        s.mono(40, y, f"{t / 30:.3f}", size=12.5)
        s.mono(140, y, str(u), size=12.5)
        if miss:
            for x in cx[2:]:
                s.mono(x, y, "missing", size=12.5, fill=C["events"])
        else:
            s.mono(220, y, f"{40 + nearest * 1.7:.1f}", size=12.5)
            s.mono(300, y, f"{18 + (nearest % 7) * 1.3:.1f}", size=12.5)
            s.mono(390, y, "3" if nearest < split else "4", size=12.5)
    s.text(40, ty + rh * (len(rows) + 1) + 46, "Values are illustrative.", size=12, fill=MUTED,
           style="italic")

    code_block(s, 520, ty + 12, 640, [
        "_, spikes = DIutils.filtreg.register(beh, spikes;",
        '    on       = "time",',
        '    transfer = ["x", "speed", "traj"],',
        "    match    = :nearest,  # or :next, :prev",
        "    tolerance = 0.9999,   # farther than this → missing",
        ")",
        "",
        "# intervals onto samples: registerEventsToContinuous",
        "# marks every sample inside [start, stop) of an event",
    ], size=12.5, lh=19)
    return s.save("03-register")


# --------------------------------------------------------------------------
# 4. Filters compose into a lattice of named conditions
# --------------------------------------------------------------------------
def fig_filters():
    conditions = ["all", "task", "nontask", "correct", "error", "cue", "memory",
                  "cue_correct", "cue_error", "mem_correct", "mem_error",
                  "firsthalf", "lasthalf", "evens", "odds", "home", "arena"]
    places = ["", "home_", "arena_"]
    redundant = {"home_home", "home_arena", "arena_home", "arena_arena"}
    n = sum(1 for c in conditions for p in places if p + c not in redundant) + 1  # + :none

    s = SVG(1200, 860)
    s.title(f"Filt.get_filters(): {n} named conditions from a few small parts",
            "A filter is an OrderedDict of column => predicate. get_filters() merges a base "
            "filter with each task condition, then with each place.")
    # parts
    parts = [
        ("base, applied to every filter", [
            ('"velVec" => |v| > 2', "speed_lib: moving, liberal threshold"),
            ("[:time, :unit] => per unit", "spikecount: unit fired more than 50 spikes"),
        ]),
        ("task condition", [
            ('"correct" => ==(1) | ==(0)', "correct | error"),
            ('"cuemem"  => ==(0) | ==(1)', "cue | memory"),
            ('"time"    => row order', "firsthalf | lasthalf | evens | odds"),
        ]),
        ("place", [
            ('"ha" => ==(\'H\') | ==(\'A\')', "home | arena"),
        ]),
    ]
    y = 112
    for head, items in parts:
        s.text(40, y + 4, head, size=13, weight=700, fill=INK2)
        y += 14
        for code, desc in items:
            s.rect(40, y, 430, 44, fill="#ffffff", stroke=LINE, rx=8)
            s.mono(54, y + 19, code, size=12.5)
            s.text(54, y + 36, desc, size=12, fill=INK2)
            y += 50
        y += 18

    s.text(40, y + 4, "group-level filters", size=13, weight=700, fill=INK2)
    s.text(40, y + 24, "spikecount and trajectory diversity are judged per unit,", size=12.5,
           fill=INK2)
    s.text(40, y + 42, "then mapped back to rows; precache() stores the verdict", size=12.5,
           fill=INK2)
    s.text(40, y + 60, "as a column so it is computed once.", size=12.5, fill=INK2)

    # lattice
    gx, gy = 510, 112
    cw, rh = 186, 30
    s.text(gx, gy + 4, "condition", size=13, weight=700, fill=INK2)
    for j, p in enumerate(places):
        s.text(gx + 120 + j * cw + cw / 2, gy + 4, "anywhere" if not p else p + "…",
               size=13, weight=700, fill=INK2, anchor="middle")
    for i, c in enumerate(conditions):
        y = gy + 16 + i * rh
        s.mono(gx, y + 19, c, size=12.5, fill=INK2)
        for j, p in enumerate(places):
            key = p + c
            x = gx + 120 + j * cw
            if key in redundant:
                s.rect(x + 4, y + 3, cw - 8, rh - 6, fill="none", stroke=LINE, rx=6,
                       extra='stroke-dasharray="3 3"')
                continue
            fill = tint(C["spikes"], 0.10 if j == 0 else 0.18 if j == 1 else 0.28)
            if c in ("home", "arena"):
                fill = tint(C["task"], 0.16)
            s.rect(x + 4, y + 3, cw - 8, rh - 6, fill=fill, rx=6)
            s.mono(x + 14, y + 19.5, ":" + key, size=12)
    ly = gy + 16 + len(conditions) * rh + 22
    s.text(gx, ly, "+ :none (no filtering).  Dashed cells (home_home, …) are dropped as redundant.",
           size=12.5, fill=INK2)
    code_block(s, gx, ly + 16, 650, [
        "F = DI.Filt.get_filters()",
        "beh, spikes = DIutils.filtreg.filterAndRegister(beh, spikes;",
        "    filters = F[:arena_mem_correct],",
        "    filter_skipmissingcols = true)",
        "# columns the filter needs (velVec, correct, cuemem, ha)",
        "# are registered from behavior onto spikes first",
    ], size=12.5, lh=19)
    s.text(gx, ly + 186, "Filt.get_comparisons() pairs them for contrasts: cue vs memory, "
           "error vs correct, home vs arena, …", size=12.5, fill=INK2)
    return s.save("04-filters")


# --------------------------------------------------------------------------
# 5. Superanimal: many sessions, one table set
# --------------------------------------------------------------------------
def fig_superanimal():
    s = SVG(1200, 580)
    s.title("Superanimal: stack sessions into one dataset",
            "Sessions from several animals become one table set, so an analysis written "
            "for one session runs on all of them.")
    sess = [("RY16", 36, C["spikes"], 330), ("RY22", 21, C["cells"], 280)]
    # before: each session on its own clock
    s.text(40, 128, "before: one table set per animal and day", size=14, weight=700)
    for k, (a, d, col, w) in enumerate(sess):
        y = 150 + k * 64
        s.mono(40, y + 18, f"{a}, day {d}", size=12.5, fill=INK2)
        s.rect(160, y + 4, w, 20, fill=col, rx=5)
        s.text(160, y + 44, f"own clock \u00b7 units 1\u2026N{k + 1}", size=12, fill=INK2)
    s.line(540, 196, 600, 196, stroke=INK2, sw=2, marker="arrow-ink")
    # after: one clock, sessions back to back
    bx0, k = 630, 0.8
    s.text(bx0, 128, 'after: DI.load("super_clean", 0)', size=14, weight=700)
    w1, w2 = sess[0][3] * k, sess[1][3] * k
    s.rect(bx0, 154, w1, 20, fill=sess[0][2], rx=5)
    s.rect(bx0 + w1 + 4, 154, w2, 20, fill=sess[1][2], rx=5)
    s.mono(bx0 + 4, 192, "RY16", size=12, fill=INK2)
    s.mono(bx0 + w1 + 8, 192, "RY22", size=12, fill=INK2)
    s.text(bx0, 222, "times staggered: RY22 starts where RY16 ends", size=12.5, fill=INK2)
    s.text(bx0, 241, "units renumbered: RY22 units become N1+1 \u2026 N1+N2", size=12.5, fill=INK2)

    # resulting cells table
    ty = 282
    s.text(bx0, ty, "cells (super_clean, 0)", size=14, weight=700)
    hdr = ["animal", "day", "unit", "old_unit"]
    cx = [bx0 + 14, bx0 + 120, bx0 + 190, bx0 + 290]
    rows = [("RY16", "36", "1", "1"), ("RY16", "36", "N1", "N1"),
            ("RY22", "21", "N1+1", "1"), ("RY22", "21", "N1+N2", "N2")]
    s.rect(bx0, ty + 12, 400, 24 * 5 + 8, fill="#ffffff", stroke=LINE, rx=8)
    for h, x in zip(hdr, cx):
        s.mono(x, ty + 32, h, size=12.5, weight=700)
    for j, r in enumerate(rows):
        y = ty + 56 + 24 * j
        s.rect(bx0 + 3, y - 16, 5, 20, fill=sess[0 if j < 2 else 1][2], rx=2)
        for v, x in zip(r, cx):
            s.mono(x, y, v, size=12.5)
    s.text(bx0, ty + 166, "spikes, behavior and ripples get the same time shift;",
           size=12.5, fill=INK2)
    s.text(bx0, ty + 185, "every table keeps animal and day columns.", size=12.5, fill=INK2)

    code_block(s, 40, 282, 540, [
        "# 1. append every source of each session",
        'DI.make_superanimal(("RY16", 36), ("RY22", 21))',
        "",
        "# 2. stagger times and unit ids, save as super_clean",
        "DI.superanimal_clean_times_and_neurons(0)",
        "",
        "# 3. load like any single session",
        'spikes, beh = DI.load("super_clean", 0;',
        '    data_source = ["spikes", "behavior"])',
    ], size=12.5, lh=19)
    s.text(40, 530, "LFP stays per animal, too large to stack in RAM: get_0time_pre_superanimal() "
           "gives each animal's offset to line it up.", size=12.5, fill=INK2)
    return s.save("05-superanimal")


def main():
    paths = [fig_data_model(), fig_load(), fig_register(), fig_filters(), fig_superanimal()]
    if shutil.which("rsvg-convert") is None:
        sys.exit("rsvg-convert not found: SVGs written, PNGs not rendered")
    for p in paths:
        subprocess.run(["rsvg-convert", "-z", "2", "-o", p[:-4] + ".png", p], check=True)
        print("wrote", os.path.relpath(p, OUT), "+ png")


if __name__ == "__main__":
    main()
