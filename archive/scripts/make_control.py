"""Build the two positive controls for the scoring script.

The reference placements in structures/ptka/reference hold one chain each and no
PtkA: the tyrosine tail of the neighbouring subunit is chain E, the activator
domain is chain T. The scoring script reads PtkA as chain A and its partner as
chain B, so each placement is joined to the PtkA receptor and relabelled B.

The answers are known. The tail must score as the substrate site, the activator
domain as the activator site.

Use: python3 make_control.py [OUT_FOLDER]
"""
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PTKA = os.path.join(REPO, "structures", "ptka", "ptka_AF_chainA.pdb")
REFERENCE = os.path.join(REPO, "structures", "ptka", "reference")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "controls")

PLACEMENTS = [["neighbour_tail_in_ptka_frame.pdb", "substrate_control.pdb"],
              ["tkma_site_mimic_in_ptka_frame.pdb", "activator_control.pdb"]]


def lines_of(path, chain):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            out.append(line[:21] + chain + line[22:])
    return out


os.makedirs(OUT, exist_ok=True)
for source, target in PLACEMENTS:
    body = lines_of(PTKA, "A") + ["TER\n"] + lines_of(os.path.join(REFERENCE, source), "B")
    body.append("TER\nEND\n")
    path = os.path.join(OUT, target)
    open(path, "w").writelines(body)
    print("%-28s %5d atoms" % (target, len(body) - 3))
