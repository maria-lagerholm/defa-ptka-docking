"""Check the three oxygens of the oxidised Cys90 of DefA and their geometry.

Cysteine sulfonic acid holds OD1, OD2 and OD3 on its sulfur. It is named OCS
in the files that come from a coordinate file, and OC3 in the files that come
from the corrected Boltz-2 input of Step 9.2b. A model that carries either
name with fewer oxygens is not the chemistry that was asked for.

The atoms must also sit where a sulfonate sits. The reference is the residue
as it came from the simulation, whose force field is CHARMM36m with CGenFF,
and the HDOCK models carry that geometry unchanged. The script prints the
range of the three S to O bonds and of the three O to S to O angles for every
model, so a model with the right atoms in the wrong places is not read as
correct.

DefA is chain B, so only residue 90 of chain B is read.

Use: python3 check_ocs.py FOLDER [FOLDER ...]
"""
import glob
import itertools
import math
import os
import sys

WANTED = ["SG", "OD1", "OD2", "OD3"]
OXYGENS = ["OD1", "OD2", "OD3"]


def residue_90(path):
    name = "none"
    atoms = {}
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != "B" or int(line[22:26]) != 90:
            continue
        name = line[17:20].strip()
        atoms[line[12:16].strip()] = (float(line[30:38]),
                                      float(line[38:46]),
                                      float(line[46:54]))
    return name, atoms


def angle(middle, one, two):
    first = [one[i] - middle[i] for i in range(3)]
    second = [two[i] - middle[i] for i in range(3)]
    dot = sum(first[i] * second[i] for i in range(3))
    size = math.dist((0, 0, 0), first) * math.dist((0, 0, 0), second)
    return math.degrees(math.acos(max(-1.0, min(1.0, dot / size))))


def geometry(atoms):
    bonds = []
    angles = []
    for name in OXYGENS:
        if name in atoms and "SG" in atoms:
            bonds.append(math.dist(atoms["SG"], atoms[name]))
    for one, two in itertools.combinations(OXYGENS, 2):
        if one in atoms and two in atoms and "SG" in atoms:
            angles.append(angle(atoms["SG"], atoms[one], atoms[two]))
    if not bonds or not angles:
        return ""
    return "S-O %.2f to %.2f A, O-S-O %3.0f to %3.0f deg" % (
        min(bonds), max(bonds), min(angles), max(angles))


bad = 0
for folder in sys.argv[1:]:
    paths = sorted(glob.glob(folder + "/*.pdb"))
    if not paths:
        raise RuntimeError("no model files in " + folder)
    for path in paths:
        name, atoms = residue_90(path)
        missing = []
        for atom in WANTED:
            if atom not in atoms:
                missing.append(atom)
        if name not in ("OCS", "OC3"):
            state = "not oxidised"
        elif missing:
            state = "INCOMPLETE, missing " + ",".join(missing)
            bad = bad + 1
        else:
            state = "complete sulfonate"
        print("%-44s %-4s %-28s %s" % (os.path.basename(path), name, state,
                                       geometry(atoms)))

if bad:
    print("")
    print(bad, "models carry an oxidised name without all three oxygens")
