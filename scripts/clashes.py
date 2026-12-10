"""Count heavy atoms of the two chains that lie too close to each other.

Two heavy atoms that do not share a bond keep about 3 A between them. A pair
below 2 A is an overlap, and a model that holds one is not a physical
structure. Such a pair also adds to the contact count of Step 12, so the
contacts of a model with overlaps read higher than they should.

Chain A is PtkA and chain B is DefA. Hydrogens are ignored, since some
methods write them and others do not.

Use: python3 clashes.py FOLDER [FOLDER ...]
"""
import glob
import math
import os
import sys

LIMIT = 2.0


def heavy_atoms(path):
    chain_a = []
    chain_b = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        if name.startswith("H") or line[76:78].strip() == "H":
            continue
        atom = (line[17:20].strip(), line[22:26].strip(), name,
                float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if line[21] == "A":
            chain_a.append(atom)
        if line[21] == "B":
            chain_b.append(atom)
    return chain_a, chain_b


def distance(one, two):
    dx = one[3] - two[3]
    dy = one[4] - two[4]
    dz = one[5] - two[5]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def label(atom):
    return atom[0] + atom[1] + " " + atom[2]


for folder in sys.argv[1:]:
    paths = sorted(glob.glob(folder + "/*.pdb"))
    if not paths:
        raise RuntimeError("no model files in " + folder)
    with_overlap = 0
    for path in paths:
        chain_a, chain_b = heavy_atoms(path)
        closest = 99.0
        pair = None
        count = 0
        for one in chain_a:
            for two in chain_b:
                gap = distance(one, two)
                if gap < LIMIT:
                    count = count + 1
                if gap < closest:
                    closest = gap
                    pair = (one, two)
        if count:
            with_overlap = with_overlap + 1
        print("%-26s pairs below %.1f A %3d   closest %.2f A   %s to %s" % (
            os.path.basename(path), LIMIT, count, closest,
            label(pair[0]), label(pair[1])))
    print("%s: %d of %d models hold a pair below %.1f A" % (
        os.path.basename(folder), with_overlap, len(paths), LIMIT))
    print("")
