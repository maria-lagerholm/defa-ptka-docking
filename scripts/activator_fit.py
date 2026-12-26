import sys
import math
import os
import glob

import kabsch
from active_site import read_model

REFERENCE = "structures/ptka/ptka_AF_chainA.pdb"
MIMIC = "structures/ptka/reference/tkma_site_mimic_in_ptka_frame.pdb"
CORE = set(range(6, 216))
NEAR = 4.0


def alpha(atoms, chain):
    return {a["resi"]: a["xyz"] for a in atoms
            if a["chain"] == chain and a["name"] == "CA"}


def align_to_reference(atoms, reference):
    model = alpha(atoms, "A")
    shared = sorted(set(model) & set(reference) & CORE)
    rot, origin, target = kabsch.fit([model[k] for k in shared],
                                     [reference[k] for k in shared])
    spread = kabsch.rmsd([model[k] for k in shared],
                         [reference[k] for k in shared],
                         rot, origin, target)
    return rot, origin, target, spread


def nearest(points, cloud):
    return [min(math.dist(p, q) for q in cloud) for p in points]


def orientation(peptide, mimic, moved):
    first, last = moved[0], moved[-1]
    low, high = mimic[min(mimic)], mimic[max(mimic)]
    same = math.dist(first, low) + math.dist(last, high)
    flip = math.dist(first, high) + math.dist(last, low)
    return "parallel" if same < flip else "antiparallel"


def survey(path, reference, mimic, mimic_ca):
    atoms = read_model(path)
    rot, origin, target, spread = align_to_reference(atoms, reference)
    row = {"model": os.path.basename(path), "core_rmsd": spread}
    peptide = alpha(atoms, "T")
    if peptide:
        order = sorted(peptide)
        moved = [kabsch.place(peptide[k], rot, origin, target)
                 for k in order]
        cloud = [mimic_ca[k] for k in sorted(mimic_ca)]
        far = nearest(moved, cloud)
        row["tkma_median"] = sorted(far)[len(far) // 2]
        row["tkma_centroid"] = math.dist(kabsch.centroid(moved),
                                         kabsch.centroid(cloud))
        row["tkma_sense"] = orientation(peptide, mimic_ca, moved)
    third = [a for a in atoms if a["chain"] == "B"]
    if third:
        moved = [kabsch.place(a["xyz"], rot, origin, target) for a in third]
        cloud = [a["xyz"] for a in mimic]
        far = nearest(moved, cloud)
        row["third_min"] = min(far)
        row["third_near"] = sum(1 for d in far if d < NEAR)
    return row


def main():
    reference = alpha(read_model(REFERENCE), "A")
    mimic = [a for a in read_model(MIMIC) if a["chain"] == "T"]
    mimic_ca = {a["resi"]: a["xyz"] for a in mimic if a["name"] == "CA"}
    keys = ["model", "core_rmsd", "tkma_median", "tkma_centroid",
            "tkma_sense", "third_min", "third_near"]
    print("\t".join(keys))
    paths = []
    for pattern in sys.argv[1:]:
        paths.extend(sorted(glob.glob(pattern)))
    for path in paths:
        row = survey(path, reference, mimic, mimic_ca)
        cells = []
        for key in keys:
            value = row.get(key)
            if value is None:
                cells.append("-")
            elif isinstance(value, float):
                cells.append(f"{value:.2f}")
            else:
                cells.append(str(value))
        print("\t".join(cells))


if __name__ == "__main__":
    main()
