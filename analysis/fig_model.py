"""Figure 1 (model structure schematic) for the revised Paper 3 manuscript.

Draws the corrected model's per-person health states and daily transitions.
Usage: python3 analysis/fig_model.py [output.png]   (default: analysis/output/figures/fig_model.png)
Requires matplotlib.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# Output file, from the command line or the default; drawing settings (font, 400 dpi, tight crop).
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "output" / "figures" / "fig_model.png"
out.parent.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                     "savefig.dpi": 400, "savefig.bbox": "tight", "mathtext.fontset": "dejavusans"})
# Colors: INK for states and natural-history arrows, GREY for state names, ISO (blue) for isolation.
INK, GREY, ISO = "#191919", "#666666", "#0f4a96"
# The six health states: symbol -> name ("I" is the symptomatic state).
names = {"S": "Susceptible", "E": "Exposed", "P": "Presymptomatic", "I": "Symptomatic",
         "A": "Asymptomatic", "R": "Recovered"}

# A 7.1 x 3.5 inch canvas (full page width); drawing coordinates run -0.3 to 11.45 across and 0 to 5.5 up.
fig, ax = plt.subplots(figsize=(7.1, 3.5))
fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
ax.set_xlim(-0.3, 11.45); ax.set_ylim(0, 5.5); ax.axis("off")

# box width: widest state name at 9 pt, in data units, plus padding
r = fig.canvas.get_renderer(); inv = ax.transData.inverted()
def wdata(s, fs):
    # Width of text s at font size fs, in drawing coordinates (draw it, measure it, remove it).
    t = ax.text(0, 0, s, fontsize=fs); bb = t.get_window_extent(r); t.remove()
    return inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]
W = max(wdata(n, 9) for n in names.values()) + 0.22
# h: half the box width; H: box height; yt: height of the top row of boxes.
# X, Y: centre of each state's box. The isolated band is the rectangle (ix0, iy0)-(ix1, iy1).
h, H, yt = W / 2, 0.8, 4.2
X = {"S": 0.85, "E": 3.25, "P": 5.8, "I": 8.2, "A": 6.95, "R": 10.35}
Y = {"S": yt, "E": yt, "P": yt, "I": yt, "A": 2.75, "R": 3.2}
ix0, ix1, iy0, iy1 = 1.2, 10.85, 0.25, 1.35

def box(x, y, sym, name):
    # A rounded box centred at (x, y) with the state's symbol above its name.
    ax.add_patch(FancyBboxPatch((x - W/2, y - H/2), W, H, boxstyle="round,pad=0.02,rounding_size=0.12",
                                fc="white", ec=INK, lw=1.0))
    ax.text(x, y + 0.2, sym, ha="center", va="center", fontsize=11, color=INK)
    ax.text(x, y - 0.17, name, ha="center", va="center", fontsize=9, color=GREY)

def arrow(p, q, label=None, lx=0.0, ly=0.0, ha="center", color=INK, fs=10):
    # An arrow from point p to point q, with an optional label at its midpoint shifted by (lx, ly).
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=11, lw=1.0, color=color, shrinkA=0, shrinkB=0))
    if label:
        ax.text((p[0] + q[0]) / 2 + lx, (p[1] + q[1]) / 2 + ly, label, ha=ha, va="center", fontsize=fs, color=color)

# The six state boxes, then the natural-history arrows (black), each labeled with its daily
# probability as in the Figure 1 legend: infection (lambda, equation 1), progression from exposed
# (epsilon, split by p_A), symptom onset (delta), and recovery (gamma, gamma_A).
for k in X:
    box(X[k], Y[k], f"${k}$", names[k])
arrow((X["S"] + h, yt), (X["E"] - h, yt), r"$\lambda$", ly=0.2)
arrow((X["E"] + h, yt), (X["P"] - h, yt), r"$\varepsilon(1-p_{\mathrm{A}})$", ly=0.64)
arrow((X["P"] + h, yt), (X["I"] - h, yt), r"$\delta$", ly=0.2)
arrow((X["E"] + 0.35, yt - H/2), (X["A"] - h, Y["A"]), r"$\varepsilon\,p_{\mathrm{A}}$", lx=-0.45, ly=-0.15, ha="right")
arrow((X["I"] + h, yt - 0.1), (X["R"] - h, Y["R"] + 0.2), r"$\gamma$", lx=0.15, ly=0.15)
arrow((X["A"] + h, Y["A"]), (X["R"] - h, Y["R"] - 0.15), r"$\gamma_{\mathrm{A}}$", ly=0.22)
# The isolated band (blue): isolated copies of the states, with the same transitions.
ax.add_patch(FancyBboxPatch((ix0, iy0), ix1 - ix0, iy1 - iy0, boxstyle="round,pad=0.02,rounding_size=0.15",
                            fc="#e8f1fc", ec=ISO, lw=1.4))
cx = (ix0 + 9.6) / 2
ax.text(cx, iy1 - 0.3, r"Isolated: $E^{\mathrm{iso}}$, $P^{\mathrm{iso}}$, $I^{\mathrm{iso}}$, $A^{\mathrm{iso}}$",
        ha="center", va="center", fontsize=11, color=ISO)
ax.text(cx, iy0 + 0.3, r"same transitions as above; transmit at $\iota$ = 0.2 of normal",
        ha="center", va="center", fontsize=10, color=ISO)
# Isolation arrows (blue): by a positive test from each infected state, or self-isolation from the
# symptomatic state; and recovery from isolation.
arrow((X["E"], yt - H/2), (X["E"], iy1), "test", lx=-0.08, ha="right", color=ISO)
arrow((X["P"], yt - H/2), (X["P"], iy1), "test", lx=-0.08, ha="right", color=ISO)
arrow((X["A"], Y["A"] - H/2), (X["A"], iy1), "test", lx=0.08, ha="left", color=ISO)
arrow((X["I"], yt - H/2), (X["I"], iy1), "test or\nself-isolation", lx=0.1, ly=-0.55, ha="left", color=ISO)
arrow((X["R"], iy1), (X["R"], Y["R"] - H/2), r"$\gamma$, $\gamma_{\mathrm{A}}$", lx=0.1, ly=-0.05, ha="left", color=ISO)
ax.text(-0.15, 5.25, "Not isolated", ha="left", va="center", fontsize=11, color=INK)

fig.savefig(out)
print("wrote", out)
