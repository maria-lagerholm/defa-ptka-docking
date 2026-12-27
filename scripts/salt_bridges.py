"""Count salt bridges between PtkA and its partner, once per model.

Use: python3 salt_bridges.py CHAIN "MODEL*.pdb" [...]

CHAIN is the partner's chain id. A salt bridge is a carboxylate oxygen
within 4.0 A of a lysine NZ or an arginine NE, NH1 or NH2. Each pair of
residues is counted once per model, however many atom pairs it has.
"""
import glob
import math
import sys

ACID = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
BASE = {"LYS": ("NZ",), "ARG": ("NH1", "NH2", "NE")}
CUT = 4.0


def read(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            out.append((line[21], int(line[22:26]), line[17:20].strip(),
                        line[12:16].strip(),
                        (float(line[30:38]), float(line[38:46]),
                         float(line[46:54]))))
    return out


def charged(atom):
    return (atom[2] in ACID and atom[3] in ACID[atom[2]]) or \
           (atom[2] in BASE and atom[3] in BASE[atom[2]])


def opposite(one, two):
    return (one[2] in ACID) != (two[2] in ACID)


def label(atom):
    return "%s%d" % (atom[2].capitalize(), atom[1])


def main(chain, paths):
    tally = {}
    for path in paths:
        atoms = [a for a in read(path) if charged(a)]
        first = [a for a in atoms if a[0] == "A"]
        second = [a for a in atoms if a[0] == chain]
        found = set()
        for one in first:
            for two in second:
                if opposite(one, two) and \
                        math.dist(one[4], two[4]) <= CUT:
                    found.add((label(one), label(two)))
        for key in found:
            tally[key] = tally.get(key, 0) + 1
    n = len(paths)
    print("models", n)
    for key, count in sorted(tally.items(), key=lambda x: -x[1])[:8]:
        print("   %-8s %-8s in %d of %d" % (key[0], key[1], count, n))


if __name__ == "__main__":
    files = []
    for arg in sys.argv[2:]:
        files.extend(sorted(glob.glob(arg)))
    main(sys.argv[1], files)
