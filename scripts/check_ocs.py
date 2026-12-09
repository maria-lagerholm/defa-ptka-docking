"""Check that an oxidised Cys90 of DefA really carries three oxygens.

Cysteine sulfonic acid, residue OCS, holds OD1, OD2 and OD3 on its sulfur.
A model named OCS that holds fewer is not the chemistry that was asked for.
DefA is chain B, so only residue 90 of chain B is read.

Use: python3 check_ocs.py FOLDER [FOLDER ...]
"""
import glob
import os
import sys

WANTED = ["SG", "OD1", "OD2", "OD3"]


def residue_90(path):
    name = "none"
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != "B" or int(line[22:26]) != 90:
            continue
        name = line[17:20].strip()
        atoms.append(line[12:16].strip())
    return name, atoms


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
        if name != "OCS":
            state = "not oxidised"
        elif missing:
            state = "INCOMPLETE, missing " + ",".join(missing)
            bad = bad + 1
        else:
            state = "complete sulfonate"
        print("%-44s %-4s %s" % (os.path.basename(path), name, state))

if bad:
    print("")
    print(bad, "models carry the name OCS without all three oxygens")
