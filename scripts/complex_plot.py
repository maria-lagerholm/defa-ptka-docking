"""Draw what happened to the docked interfaces during 100 ns.

Three rows, one measurement each, every run on every row. A run keeps the
colour of its complex, so the three runs of one complex are one colour. The
parent run is a solid line, replicate 2 dashed and replicate 3 dotted.

  numcont.xvg       atom pairs of the two chains within 0.4 nm
  mindist_AB.xvg    the shortest distance between the two chains, in nm
  defa_on_ptka.xvg  the RMSD of the DefA alpha carbons after fitting on PtkA

The faint line is every frame, the solid line a running mean over 1 ns.

Use: python3 complex_plot.py OUT.png FOLDER [FOLDER ...]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLOURS = {"cplx_haddock": "#1f4e79", "cplx_boltz": "#2e7d32", "cplx_af3": "#7b1fa2"}
STYLES = {"": "solid", "_r2": "dashed", "_r3": "dotted"}
TOUCHING = 0.4


def colour_of(name):
    for key in COLOURS:
        if name.startswith(key):
            return COLOURS[key]
    return "#444444"


def style_of(name):
    for key in STYLES:
        if key and name.endswith(key):
            return STYLES[key]
    return "solid"


def read(path):
    times = []
    values = []
    for line in open(path):
        if line.startswith(("#", "@")):
            continue
        parts = line.split()
        if len(parts) >= 2:
            times.append(float(parts[0]))
            values.append(float(parts[1]))
    return times, values


out = sys.argv[1]
folders = sys.argv[2:]

rows = [
    ["numcont.xvg", "atom pairs within 0.4 nm"],
    ["mindist_AB.xvg", "shortest distance, nm"],
    ["defa_on_ptka.xvg", "DefA moved on PtkA, nm"],
]

def smooth(values, width):
    out = []
    total = 0.0
    for i in range(len(values)):
        total += values[i]
        if i >= width:
            total -= values[i - width]
        out.append(total / min(i + 1, width))
    return out


figure, axes = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
for row in range(3):
    axis = axes[row]
    for i in range(len(folders)):
        name = os.path.basename(folders[i])
        colour = colour_of(name)
        times, values = read(os.path.join(folders[i], rows[row][0]))
        axis.plot(times, values, color=colour, linewidth=0.5, alpha=0.15)
        axis.plot(times, smooth(values, 100), color=colour, linewidth=1.4,
                  linestyle=style_of(name), label=name)
    axis.set_ylabel(rows[row][1])
    axis.grid(True, linewidth=0.3, alpha=0.5)
    if rows[row][0] == "mindist_AB.xvg":
        axis.axhline(TOUCHING, color="#555555", linewidth=0.8, linestyle="--")
        axis.text(0.5, TOUCHING, " touching below this line", color="#555555",
                  fontsize=8, va="bottom")

axes[0].legend(frameon=False, fontsize=9)
axes[2].set_xlabel("time, ns")
figure.tight_layout()
figure.savefig(out, dpi=150)
print("wrote " + out)
