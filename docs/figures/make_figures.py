"""Rebuild every README figure from the crate's own output.

    python3 docs/figures/make_figures.py

Runs `cargo run --release --example simulations -- json` (about a second)
and draws the SVGs next to this file. Standard library only; svgkit.py is the
drawing helper.
"""

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from svgkit import AXIS, GRID, INK, INK2, SERIES, Svg  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
out = subprocess.run(
    ["cargo", "run", "--quiet", "--release", "--example", "simulations", "--", "json"],
    cwd=ROOT, check=True, capture_output=True, text=True).stdout
D = json.loads(out)
BLUE, ORANGE, AQUA = SERIES[0], SERIES[1], SERIES[2]
LT = D["ln_threshold"]
BASIC_P = [0.42, 0.001, 0.87, 0.0002, 0.003, 0.71, 0.008, 0.55, 0.0009, 0.31]


def save(svg, name):
    svg.save(os.path.join(HERE, name))
    print("wrote", name)


# --------------------------------------------- 1. the algorithm on a stream
B = D["basic"]
s = Svg(780, 470, "SeqE-Guard on a stream of ten p-values",
        "Top: the log e-value of each hypothesis (Kappa(0.5) calibrator), orange if it joins the "
        "query set S (p <= 0.01), blue if not. Bottom: the log product over A and U that the "
        "algorithm compares with ln 20 after each step; each crossing certifies one more true "
        "discovery and spends the largest active e-value. The bound ends at 3 of 5.")
s.text(24, 28, "SeqE-Guard, step by step: ten p-values, query the ones with p ≤ 0.01 (α = 0.05)", size=14, weight=600)
s.text(24, 47, "Each crossing of ln(1/α) certifies one more true discovery in S, then the largest e-value in S is spent.",
       size=12, fill=INK2)
x0, x1 = 90, 640
step = (x1 - x0) / 10


def xc(i):
    return x0 + step * (i + 0.5)


# top panel: ln E bars
ty0, ty1 = 76, 210
mt = s.frame(x0, ty0, x1, ty1, (0, 10), (-1, 4), [], [-1, 0, 1, 2, 3, 4], ylabel="ln E",
             yfmt=lambda v: f"{v:g}")
_, zy = mt(0, 0)
s.line(x0, zy, x1, zy, stroke=AXIS)
for i, (le, inc, prod, d) in enumerate(B):
    _, yv = mt(0, le)
    col = ORANGE if inc else BLUE
    top, h = (yv, zy - yv) if le >= 0 else (zy, yv - zy)
    s.rect(xc(i) - 14, top, 28, max(h, 1), fill=col, rx=3)
    s.text(xc(i), ty1 + 16, f"p={BASIC_P[i]:g}", size=10, fill=INK2, anchor="middle", mono=True)
s.rect(x1 + 14, ty0 + 6, 14, 10, fill=ORANGE, rx=2)
s.text(x1 + 34, ty0 + 15, "joins S (queried)", size=11, fill=INK)
s.rect(x1 + 14, ty0 + 26, 14, 10, fill=BLUE, rx=2)
s.text(x1 + 34, ty0 + 35, "not queried, E < 1:", size=11, fill=INK)
s.text(x1 + 34, ty0 + 49, "joins U, drags", size=11, fill=INK2)
s.text(x1 + 34, ty0 + 63, "the product down", size=11, fill=INK2)

# bottom panel: pre-spend log product and the threshold
by0, by1 = 250, 400
mb = s.frame(x0, by0, x1, by1, (0, 10), (-1, 6), [], [0, 2, 4, 6], ylabel="ln Π over A and U",
             yfmt=lambda v: f"{v:g}")
_, ly = mb(0, LT)
s.line(x0, ly, x1, ly, stroke=INK2, dash="5 4", sw=1.5)
s.text(x1 + 14, ly + 4, "ln(1/α) = ln 20", size=11, fill=INK)
prev = None
for i, (le, inc, prod, d) in enumerate(B):
    px, py = mb(i + 0.5, prod)
    if prev:
        s.line(prev[0], prev[1], px, py, stroke=GRID, sw=2)
    hit = inc and prod >= LT
    s.circle(px, py, r=6 if hit else 4.5, fill=ORANGE if inc else BLUE)
    if hit:
        s.text(px, py - 12, "+1", size=12, fill=INK, anchor="middle", weight=600)
    prev = (px, py)
for i, (le, inc, prod, d) in enumerate(B):
    s.text(xc(i), by1 + 20, f"d={d}", size=12, fill=INK, anchor="middle", mono=True)
    s.text(xc(i), by1 + 36, f"t={i + 1}", size=10, fill=INK2, anchor="middle")
s.text(x1 + 14, by1 + 24, "true-discovery", size=11, fill=INK2)
s.text(x1 + 14, by1 + 38, "lower bound", size=11, fill=INK2)
s.text(24, 460, "Values are after each step's entry, before any spend. Final: |S| = 5, d = 3, so FDP(S) ≤ 0.4 with 95% confidence.",
       size=11, fill=INK2)
save(s, "stream.svg")

# --------------------------------------------- 2. weak signals (Example 2)
P, Bd = D["weak_product"], D["weak_bound"]
n = len(P)
first = next(i for i, b in enumerate(Bd) if b > 0)
s = Svg(780, 470, "Paper Example 2: many weak signals",
        "300 e-values of 0.9 outside S drag the log product down to -31.6; 700 e-values of 1.1 in S "
        "climb back; from the 364th on, every new 1.1 certifies one more true discovery, ending at 337.")
s.text(24, 28, "Many weak signals add up: 300 × E = 0.9 (not queried), then 700 × E = 1.1 (queried)", size=14, weight=600)
s.text(24, 47, "No single E = 1.1 is evidence (1/α = 20); their product is. α = 0.05.", size=12, fill=INK2)
x0, x1 = 80, 640
mt = s.frame(x0, 72, x1, 250, (0, n), (-35, 10), [], [-30, -20, -10, 0, 10], ylabel="ln Π over A and U",
             yfmt=lambda v: f"{v:g}")
_, ly = mt(0, LT)
s.line(x0, ly, x1, ly, stroke=INK2, dash="5 4", sw=1.5)
s.text(x1 + 10, ly + 4, "ln 20 = 3.0", size=11, fill=INK)
s.poly([mt(i + 1, v) for i, v in enumerate(P)], stroke=BLUE, sw=2)
ax, ay = mt(300, P[299])
s.circle(ax, ay, r=4.5, fill=BLUE)
s.text(ax + 10, ay + 4, f"after 300 × 0.9: {P[299]:.1f}", size=11, fill=INK)
fx, fy = mt(first + 1, P[first])
s.circle(fx, fy, r=4.5, fill=ORANGE)
s.text(fx - 8, fy - 12, f"step {first + 1}: first crossing", size=11, fill=INK, anchor="end")
mb = s.frame(x0, 290, x1, 400, (0, n), (0, 350), [0, 200, 300, 400, 600, 800, 1000], [0, 100, 200, 300],
             xlabel="hypotheses observed", ylabel="bound d")
s.poly([mb(i + 1, b) for i, b in enumerate(Bd)], stroke=ORANGE, sw=2)
ex, ey = mb(n, Bd[-1])
s.circle(ex, ey, r=4.5, fill=ORANGE)
s.text(ex + 10, ey + 4, f"d = {Bd[-1]} of 700", size=12, fill=INK)
s.text(24, 456, f"The 300 small e-values outside S must be paid back: {first + 1 - 300} of the 1.1s go to that, and each later 1.1 adds one: 700 − {first - 300} = {Bd[-1]}.",
       size=11, fill=INK2)
save(s, "weak.svg")

# --------------------------------------------- 3. power against Holm
rows = D["power"]
labels = {(0.3, 4): "π₁ = 0.3, p = U⁴", (0.1, 4): "π₁ = 0.1, p = U⁴",
          (0.3, 2): "π₁ = 0.3, p = U² (very weak)", (0.05, 8): "π₁ = 0.05, p = U⁸ (sparse, strong)"}
s = Svg(780, 490, "How many true discoveries each method certifies",
        "Mean over 2,000 runs of 500 hypotheses, four designs: true discoveries in S, SeqE-Guard's "
        "lower bound d, and the Holm and Bonferroni rejection counts.")
s.text(24, 28, "Certified true discoveries, mean of 2,000 runs of 500 hypotheses (α = 0.05, Kappa(0.8))", size=14, weight=600)
s.text(24, 47, "SeqE-Guard certifies how many in S; Holm and Bonferroni certify which ones (individual rejections).",
       size=12, fill=INK2)
x0, x1 = 250, 700
gy = 76
series = [("true discoveries in S", 3, "#d5d9de"), ("SeqE-Guard d", 4, BLUE), ("Holm", 6, ORANGE),
          ("Bonferroni", 5, AQUA)]
m = s.frame(x0, gy, x1, 400, (0, 120), (0, 1), [0, 20, 40, 60, 80, 100, 120], [], xlabel="count (mean)")
for gi, r in enumerate(rows):
    top = gy + 8 + gi * 80
    s.text(x0 - 12, top + 34, labels[(r[0], r[1])], size=12, fill=INK, anchor="end")
    for k, (name, idx, col) in enumerate(series):
        y = top + k * 16
        w = m(r[idx], 0)[0] - x0
        s.rect(x0, y, max(w, 2), 12, fill=col, rx=3)
        s.text(x0 + w + 6, y + 10, f"{r[idx]:.1f}", size=10, fill=INK2)
lx = 40
for k, (name, idx, col) in enumerate(series):
    s.rect(lx, 456, 14, 10, fill=col, rx=2)
    s.text(lx + 20, 465, name, size=11, fill=INK)
    lx += 170
save(s, "power.svg")
