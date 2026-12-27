import json
import math
import sys
from kabsch import fit, place
from ring_vs_monomer import ca, mapped

CMAP = "structures/ptka/reference/cmap.json"
VED = "structures/ptka/reference/2ved.pdb"
RING = "structures/ptka/reference/2ved_ring.pdb"
CUT = 4.5


def load(path):
    out = []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        out.append((line[21], int(line[22:26]),
                    (float(line[30:38]), float(line[38:46]),
                     float(line[46:54]))))
    return out


def interface():
    pairs = json.load(open(CMAP))
    forward = {}
    for capb, ptka in pairs.items():
        forward[int(capb) + 1000] = ptka
    data = load(RING)
    first = []
    second = []
    for row in data:
        if row[0] == "A" and row[1] > 1000:
            first.append(row)
        if row[0] != "A":
            second.append(row)
    found = set()
    for ra in first:
        for rb in second:
            if math.dist(ra[2], rb[2]) <= CUT:
                found.add(ra[1])
    out = []
    for resi in sorted(found):
        if resi in forward:
            out.append(forward[resi])
    return out


def median(values):
    count = len(values)
    middle = count // 2
    if count % 2:
        return values[middle]
    return (values[middle - 1] + values[middle]) / 2.0


def deviation(other, ring, site):
    shared = sorted(set(ring) & set(other))
    rot, origin, centre = fit([other[k] for k in shared],
                              [ring[k] for k in shared])
    gaps = []
    for k in site:
        if k in ring and k in other:
            gaps.append(math.dist(place(other[k], rot, origin, centre),
                                  ring[k]))
    gaps.sort()
    return len(gaps), median(gaps), gaps[-1]


if __name__ == "__main__":
    ref = sys.argv[1]
    site = interface()
    print("ring interface residues in PtkA numbering", site)
    ring = mapped(VED, "A", CMAP)
    cases = [
        ("ptka_holo receptor", ca("structures/ptka/ptka_holo.pdb", "A", 1)),
        ("3BFV holo monomer", mapped(ref + "/3BFV.pdb", "A", CMAP)),
        ("4JLV holo monomer", mapped(ref + "/4JLV.pdb", "A", CMAP)),
        ("4JMP apo monomer", mapped(ref + "/4JMP.pdb", "A", CMAP)),
    ]
    print("%-20s %4s %7s %7s" % ("versus 2VED ring", "n", "median", "max"))
    for label, other in cases:
        count, mid, top = deviation(other, ring, site)
        print("%-20s %4d %7.2f %7.2f" % (label, count, mid, top))
