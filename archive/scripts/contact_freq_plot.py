"""Draw how often each PtkA residue touches DefA in each simulation.

The bars are the frequencies written by `contact_freq.py`. The grey columns
mark the activator site, the 40 PtkA residues of
`structures/ptka/ptka_sites.txt`. A run keeps the colour of its complex.

Use: python3 contact_freq_plot.py OUT.png PDB FOLDER [FOLDER ...]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from contact_freq import read_residues, read_frequency, read_site

ACTIVATOR_SITE = read_site("ACTIVATOR_SITE")
COLOURS = {"cplx_haddock": "#1f4e79", "cplx_boltz": "#2e7d32", "cplx_af3": "#7b1fa2"}
LAST_RESIDUE = 232


def colour_of(name):
    for key in COLOURS:
        if name.startswith(key):
            return COLOURS[key]
    return "#444444"


def main():
    out = sys.argv[1]
    pdb = sys.argv[2]
    folders = sys.argv[3:]

    residue_of, name_of = read_residues(pdb)

    figure, panels = plt.subplots(len(folders), 1, figsize=(11, 2.2 * len(folders)),
                                  sharex=True)
    for i in range(len(folders)):
        folder = folders[i]
        frequency, frames = read_frequency(folder + "/contact_atoms.dat", residue_of)
        panel = panels[i]
        for number in ACTIVATOR_SITE:
            panel.axvspan(number - 0.5, number + 0.5, color="#d9d9d9", linewidth=0)
        numbers = sorted(frequency)
        values = []
        for number in numbers:
            values.append(frequency[number])
        panel.bar(numbers, values, width=0.9,
                  color=colour_of(os.path.basename(folder)), linewidth=0)
        panel.set_ylim(0, 1)
        panel.set_xlim(0, LAST_RESIDUE + 1)
        panel.set_ylabel("share of frames")
        panel.set_title(os.path.basename(folder), loc="left", fontsize=10)
        for side in panel.spines:
            panel.spines[side].set_linewidth(0.8)

    panels[-1].set_xlabel("PtkA residue")
    figure.tight_layout()
    figure.savefig(out, dpi=150)
    print("wrote %s" % out)


main()
