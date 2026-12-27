"""Rank the clusters of a HADDOCK run and say where each one sits.

Use: python3 site_table.py RUN_DIR [RUN_DIR ...]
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
    return (score(path), os.path.basename(path).split("_model")[0],
            len(kinase), len(kinase & ATP_POCKET),
            len(kinase & ACTIVATOR_OBSERVED),
            len(partner & CLAIM), len(partner & TAIL))


def main(runs):
    print("run cluster score ptka atp activator shi_patch defa_tail")
    for run in runs:
        rows = [row(p) for p in
                sorted(glob.glob(os.path.join(run, "cluster_*_model_1.pdb")))]
        rows.sort()
        for r in rows:
            print(os.path.basename(run),
                  "%s %8.2f %4d %4d %4d %4d %4d"
                  % ((r[1], r[0]) + r[2:]))


if __name__ == "__main__":
    main(sys.argv[1:])
