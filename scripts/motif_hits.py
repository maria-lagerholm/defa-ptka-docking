import glob
import sys
from contacts import read, contacts

MOTIF = {27, 30, 33}
RING = {22, 27, 28, 30, 31, 33, 34, 35, 38, 53, 54, 55, 72, 73, 83, 85,
        86, 131, 132, 133, 135, 136, 137, 140, 163, 164, 166, 167, 168,
        169, 172, 173, 176, 194, 197, 201, 204, 205, 223, 224, 226, 228,
        229}


def hits(path):
    atoms = read(path)
    touched = set()
    for row in contacts(atoms, "B", "A"):
        touched.add(row[2])
    return touched


def run(label, pattern):
    paths = sorted(glob.glob(pattern))
    motif = 0
    ring = 0
    for path in paths:
        touched = hits(path)
        if touched & MOTIF:
            motif += 1
        if touched & RING:
            ring += 1
    print("%-26s models %2d  motif %2d  ring interface %2d"
          % (label, len(paths), motif, ring))


if __name__ == "__main__":
    for label, pattern in [
        ("HDOCK DefA holo", "results/hdock/holo/model_*.pdb"),
        ("HDOCK DefA nolig", "results/hdock/nolig/model_*.pdb"),
        ("HDOCK DefA old", "results/hdock/old/model_*.pdb"),
        ("HDOCK lysozyme", "results/hdock/lysozyme/model_*.pdb"),
        ("HDOCK E coli deformylase", "results/hdock/ecdef/model_*.pdb"),
        ("HADDOCK blind DefA", "results/haddock/holo/cluster_*_model_1.pdb"),
        ("HADDOCK blind lysozyme", "results/haddock/lyz/cluster_*_model_1.pdb"),
        ("HADDOCK dual DefA", "results/haddock/dual/cluster_*_model_1.pdb"),
        ("HADDOCK cter DefA", "results/haddock/cter/cluster_*_model_1.pdb"),
        ("HADDOCK defa DefA", "results/haddock/defa/cluster_*_model_1.pdb"),
    ]:
        run(label, pattern)
