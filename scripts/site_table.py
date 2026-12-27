"""Rank docked models and say where each one sits on PtkA.

Use: python3 site_table.py "RUN_DIR_OR_GLOB" [...]

A HADDOCK run directory is given as the directory, and its cluster
representatives are ranked by HADDOCK score. A glob of model files is ranked
in the order given, which for a web server is the server's own ranking.
Contacts with residues listed as DISORDERED are excluded throughout.
"""
import glob
import os
import sys

from contacts import read, contacts, ATP_POCKET, ACTIVATOR_OBSERVED
from contacts import DISORDERED

CLAIM = {95, 150, 152}
TAIL = set(range(156, 161))


def score(path):
    for line in open(path):
        if line.startswith("REMARK HADDOCK score:"):
            return float(line.split(":")[1])
    return 0.0


def row(path):
    pairs = contacts(read(path), "B", "A")
    kinase = {p[2] for p in pairs} - DISORDERED
    partner = {p[0] for p in pairs}
    return (score(path), os.path.basename(path).replace(".pdb", ""),
            len(kinase), len(kinase & ATP_POCKET),
            len(kinase & ACTIVATOR_OBSERVED),
            len(partner & CLAIM), len(partner & TAIL))


def main(targets):
    print("set model score ptka atp activator shi_patch defa_tail")
    for target in targets:
        if os.path.isdir(target):
            paths = sorted(glob.glob(
                os.path.join(target, "cluster_*_model_1.pdb")))
            rank = True
        else:
            paths = sorted(glob.glob(target))
            rank = False
        rows = [row(p) for p in paths]
        if rank:
            rows.sort()
        label = os.path.basename(os.path.dirname(
            os.path.abspath(paths[0]))) if paths else target
        for r in rows:
            print(label, "%s %8.2f %4d %4d %4d %4d %4d"
                  % ((r[1], r[0]) + r[2:]))


if __name__ == "__main__":
    main(sys.argv[1:])
