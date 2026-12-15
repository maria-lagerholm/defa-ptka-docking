"""How far each residue of a structure reaches from the centre of the molecule.

HDOCK returns PtkA as residues 1 to 232 although it is given 1 to 237. The
residues it drops are the ones that reach furthest out. The script prints, for
the last residues of a chain, the distance of its outermost atom from the
centre of the kept part, and the largest such distance over the whole chain.

Use: python3 tail_radius.py FILE.pdb CHAIN LAST_KEPT
"""
import sys
import math


def read(name, chain):
    out = {}
    for line in open(name):
        if line.startswith("ATOM") and line[21] == chain:
            point = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            out.setdefault(int(line[22:26]), []).append(point)
    return out


def centre(residues, last):
    points = []
    for number in residues:
        if number <= last:
            points = points + residues[number]
    n = len(points)
    return [sum(p[i] for p in points) / n for i in range(3)]


def main():
    name, chain, last = sys.argv[1], sys.argv[2], int(sys.argv[3])
    residues = read(name, chain)
    mid = centre(residues, last)
    reach = {}
    for number in residues:
        reach[number] = max(math.dist(p, mid) for p in residues[number])
    kept = max(reach[n] for n in reach if n <= last)
    print("%s chain %s, %d residues" % (name, chain, len(residues)))
    print("furthest atom of residues 1 to %d: %.1f A from the centre" % (last, kept))
    for number in sorted(reach):
        if number > last - 5:
            print("  residue %d  %.1f A" % (number, reach[number]))


if __name__ == "__main__":
    main()
