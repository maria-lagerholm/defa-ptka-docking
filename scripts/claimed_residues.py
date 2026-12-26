import sys
import glob
import math

from active_site import read_model

CLAIMED = {"Asn95": [95], "Tyr149": [149], "Tyr150": [150],
           "Glu152": [152], "tail156_160": list(range(156, 161))}
CONTACT = 4.0


def reach(atoms, residues):
    target = [a["xyz"] for a in atoms if a["chain"] == "A"]
    probe = [a["xyz"] for a in atoms
             if a["chain"] == "B" and a["resi"] in residues]
    if not probe or not target:
        return None
    return min(math.dist(p, q) for p in probe for q in target)


def main():
    paths = []
    for pattern in sys.argv[1:]:
        paths.extend(sorted(glob.glob(pattern)))
    rows = []
    for path in paths:
        atoms = read_model(path)
        rows.append({name: reach(atoms, res)
                     for name, res in CLAIMED.items()})
    print(f"models {len(rows)}")
    print("residue\tmin\tmedian\tmax\tin_contact")
    for name in CLAIMED:
        values = sorted(r[name] for r in rows if r[name] is not None)
        if not values:
            continue
        touching = sum(1 for v in values if v <= CONTACT)
        middle = values[len(values) // 2]
        print(f"{name}\t{values[0]:.1f}\t{middle:.1f}\t{values[-1]:.1f}"
              f"\t{touching}/{len(values)}")


if __name__ == "__main__":
    main()
