"""How close residue 90 of DefA comes to PtkA in the models of the ocs90 shape.

DefA is chain B and PtkA is chain A. The script reads every model of a folder,
takes the heavy atoms of residue 90 of chain B, and reports the shortest
distance to any heavy atom of chain A, over all models of the folder, and how
many models bring residue 90 within CUT of PtkA.

The cut is 4.0 A, the same contact rule as contacts.py.

Use: python3 res90_distance.py FOLDER [FOLDER ...]
"""
import glob
import math
import os
import sys

CUT = 4.0


def read(name):
    chain_a = []
    res90 = []
    for line in open(name):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        point = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if line[21] == "A":
            chain_a.append(point)
        if line[21] == "B" and int(line[22:26]) == 90:
            res90.append(point)
    return chain_a, res90


def closest(name):
    chain_a, res90 = read(name)
    if not chain_a or not res90:
        return None
    best = 1e9
    for a in res90:
        for b in chain_a:
            d = math.dist(a, b)
            if d < best:
                best = d
    return best


def main():
    total = 0
    touching = 0
    for folder in sys.argv[1:]:
        names = sorted(glob.glob(os.path.join(folder, "*.pdb")))
        best = 1e9
        near = 0
        used = 0
        for name in names:
            d = closest(name)
            if d is None:
                continue
            used = used + 1
            if d < best:
                best = d
            if d <= CUT:
                near = near + 1
        if used == 0:
            print("%-28s no model with both chains" % os.path.basename(folder))
            continue
        total = total + used
        touching = touching + near
        print("%-28s %d models  closest %.1f A  within %.1f A %d of %d"
              % (os.path.basename(folder), used, best, CUT, near, used))
    print("all folders: residue 90 touches PtkA in %d of %d models, and in none in %d"
          % (touching, total, total - touching))


if __name__ == "__main__":
    main()
