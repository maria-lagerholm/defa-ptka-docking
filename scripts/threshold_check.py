"""Test the quarter rule of contacts.py against footprint size and against chance.

Run from the repository root after the models have been scored:

    python3 scripts/threshold_check.py

It prints how large a docking footprint is, how large the named sites are on the
surface of PtkA, which thresholds a footprint can reach at all, and how often a
patch placed at random would pass each threshold.
"""
import glob
import os
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

HERE = os.path.dirname(os.path.abspath(__file__))
PTKA = os.path.join(HERE, "..", "structures", "ptka", "ptka_AF_chainA.pdb")
MIN_SASA = 10.0

ATP_POCKET = {10, 11, 14, 52, 55, 56, 57, 58, 59, 60, 61, 83, 88, 161, 215, 216}
SUBSTRATE_SITE = {54, 55, 59, 83, 85, 86, 163, 164, 166, 167, 194}
ACTIVATOR_SITE = {1, 2, 3, 4, 5, 16, 25, 28, 29, 31, 32, 35, 36, 61, 62, 182, 185,
                  187, 188, 189, 190, 191, 192, 195, 196, 199, 209, 210, 211, 212,
                  213, 214, 215, 216, 217, 219, 220, 221, 224, 225}
SITES = {"ATP pocket": ATP_POCKET,
         "substrate site": SUBSTRATE_SITE,
         "activator site": ACTIVATOR_SITE}
STEPS = [0.25, 0.33, 0.50]


def surface_residues():
    model = PDBParser(QUIET=True).get_structure("ptka", PTKA)[0]
    ShrakeRupley().compute(model, level="R")
    numbers = []
    centres = []
    for residue in model["A"]:
        if residue.sasa >= MIN_SASA and "CA" in residue:
            numbers.append(residue.id[1])
            centres.append(residue["CA"].coord)
    return np.array(numbers), np.array(centres)


def footprints():
    out = []
    files = glob.glob(os.path.join(HERE, "..", "results", "*", "contacts.txt"))
    files = files + glob.glob(os.path.join(HERE, "..", "results", "boltz", "*", "contacts.txt"))
    for name in files:
        for line in open(name):
            if line.strip().startswith("PtkA interface:"):
                out.append({int(x) for x in line.split(":")[1].strip().split(",")})
    return out


def best_share(patch):
    best = 0.0
    for site in SITES.values():
        share = len(patch & site) / len(patch)
        if share > best:
            best = share
    return best


def random_patches(numbers, centres, size):
    out = []
    for i in range(len(numbers)):
        order = np.argsort(np.linalg.norm(centres - centres[i], axis=1))
        out.append(set(numbers[order[:size]].tolist()))
    return out


def main():
    numbers, centres = surface_residues()
    on_surface = set(numbers.tolist())
    found = footprints()
    sizes = sorted(len(f) for f in found)
    middle = sizes[len(sizes) // 2]

    print("models %d" % len(found))
    print("footprint %d to %d PtkA residues, median %d" % (sizes[0], sizes[-1], middle))
    print("PtkA has %d residues on the surface" % len(numbers))

    for name in SITES:
        open_part = SITES[name] & on_surface
        print("%s %d residues, %d on the surface" % (name, len(SITES[name]), len(open_part)))
        for step in STEPS:
            blocked = 0
            for f in found:
                if step * len(f) > len(open_part):
                    blocked = blocked + 1
            print("   share %.2f is out of reach for %d of %d models" % (step, blocked, len(found)))

    model_share = [best_share(f) for f in found]
    chance_share = [best_share(p) for p in random_patches(numbers, centres, middle)]
    print("random patches of %d residues: %d positions" % (middle, len(chance_share)))
    for step in STEPS:
        passed = sum(1 for s in model_share if s >= step)
        by_chance = sum(1 for s in chance_share if s >= step)
        print("share %.2f passed by %d of %d models and by %.0f per cent of random patches"
              % (step, passed, len(found), 100.0 * by_chance / len(chance_share)))


if __name__ == "__main__":
    main()
