"""Measure whether a stretch of PtkA is a pocket or a flat strip.

Three numbers are reported for a set of PtkA residues.

  exposed  the solvent accessible surface area of the residue in PtkA alone,
           in A^2, by the rolling ball of Shrake and Rupley (1973),
           doi 10.1021/ja00790a017, with a probe of 1.4 A
  buried   how much of that area DefA covers in the complex, in A^2
  dip      how far the surface wraps round the residue, from 0 to 1. A grid
           of 1.0 A is marked for every point an atom of PtkA reaches,
           counting its radius plus the probe. DefA is left out, so the
           number describes the shape of the kinase surface itself. The dip is the share of grid
           points within 8 A of the residue that are marked. A residue on a
           flat surface reads about 0.5 because half of its surroundings is
           protein, one in a pocket reads above 0.5, and one on a knob below
           it. This is the burial index of Connolly (1986),
           doi 10.1016/0263-7855(86)80086-8, measured on a grid.

The same three numbers are printed for the named surfaces of
`structures/ptka/ptka_sites.txt` and for every exposed PtkA residue, so the
stretch can be read against the rest of the protein.

Use: python3 patch_pocket.py COMPLEX.pdb FIRST LAST
     COMPLEX.pdb holds PtkA as chain A and DefA as chain B.
"""
import os
import sys

import numpy
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree

PROBE = 1.4
SPACING = 1.0
MARGIN = 6.0
EXPOSED = 5.0
LOOK = 8.0
SITES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "..", "structures", "ptka", "ptka_sites.txt")
RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20}


def read_site(name):
    out = []
    for line in open(SITES_FILE):
        if line.startswith(name):
            for text in line.split()[1:]:
                out.append(int(text))
    return out


def read_model(path):
    return PDBParser(QUIET=True).get_structure("x", path)[0]


def area_by_residue(path, chains):
    model = read_model(path)
    for chain in list(model):
        if chain.get_id() not in chains:
            model.detach_child(chain.get_id())
    ShrakeRupley(probe_radius=PROBE).compute(model, level="R")
    out = {}
    for residue in model["A"]:
        out[residue.get_id()[1]] = residue.sasa
    return out


def dip_by_residue(path):
    model = read_model(path)
    for chain in list(model):
        if chain.get_id() != "A":
            model.detach_child(chain.get_id())
    places = []
    radii = []
    for atom in model.get_atoms():
        places.append(atom.get_coord())
        radii.append(RADIUS.get(atom.element, 1.70))
    places = numpy.array(places)

    low = places.min(axis=0) - MARGIN
    high = places.max(axis=0) + MARGIN
    axes = []
    for i in range(3):
        axes.append(numpy.arange(low[i], high[i], SPACING))
    grid = numpy.stack(numpy.meshgrid(*axes, indexing="ij"), axis=-1)
    flat = grid.reshape(-1, 3)

    tree = cKDTree(flat)
    blocked = numpy.zeros(len(flat), dtype=bool)
    for i in range(len(places)):
        hit = tree.query_ball_point(places[i], radii[i] + PROBE)
        blocked[hit] = True

    out = {}
    for residue in model["A"]:
        middle = numpy.zeros(3)
        for atom in residue:
            middle = middle + atom.get_coord()
        middle = middle / len(residue)
        near = tree.query_ball_point(middle, LOOK)
        out[residue.get_id()[1]] = blocked[near].mean()
    return out


def line(name, numbers, alone, complexed, dip):
    exposed = 0.0
    buried = 0.0
    total = 0.0
    counted = 0
    for number in numbers:
        if number not in alone:
            continue
        exposed = exposed + alone[number]
        buried = buried + max(0.0, alone[number] - complexed[number])
        if alone[number] >= EXPOSED:
            total = total + dip[number]
            counted = counted + 1
    if counted == 0:
        counted = 1
    print("%-20s %4d %9.0f %9.0f %8.2f" % (
        name, len(numbers), exposed, buried, total / counted))


path = sys.argv[1]
first = int(sys.argv[2])
last = int(sys.argv[3])

alone = area_by_residue(path, ["A"])
complexed = area_by_residue(path, ["A", "B"])
dip = dip_by_residue(path)

patch = list(range(first, last + 1))
surface = []
for number in alone:
    if alone[number] >= EXPOSED:
        surface.append(number)

print("%-20s %4s %9s %9s %8s" % ("set", "res", "exposed", "buried", "dip"))
print("%-20s %4s %9s %9s %8s" % ("", "", "A^2", "A^2", ""))
line("patch %d to %d" % (first, last), patch, alone, complexed, dip)
line("ATP pocket", read_site("ATP_POCKET"), alone, complexed, dip)
line("substrate site", read_site("SUBSTRATE_SITE"), alone, complexed, dip)
line("activator site", read_site("ACTIVATOR_SITE"), alone, complexed, dip)
line("every exposed", surface, alone, complexed, dip)

print()
print("%-8s %9s %9s %8s" % ("residue", "exposed", "buried", "dip"))
for number in patch:
    if number in alone:
        print("%-8d %9.0f %9.0f %8.2f" % (
            number, alone[number],
            max(0.0, alone[number] - complexed[number]), dip[number]))

print()
print("which residues of a named surface DefA covers")
for name in ["ATP_POCKET", "SUBSTRATE_SITE", "ACTIVATOR_SITE"]:
    covered = []
    for number in read_site(name):
        if number in alone and alone[number] - complexed[number] > 1.0:
            covered.append("%d" % number)
    if len(covered) == 0:
        covered.append("none")
    print("%-16s %s" % (name, " ".join(covered)))
