import json
import math
import sys

CMAP = "structures/ptka/reference/cmap.json"
LYS = 59
SER = 60
THR = 61
ASP = 161


def atoms(path, chain):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != chain:
            continue
        out.append((int(line[22:26]), line[12:16].strip(),
                    (float(line[30:38]), float(line[38:46]),
                     float(line[46:54]))))
    return out


def gap(rows, first, names_one, second, names_two):
    best = None
    for resi, name, xyz in rows:
        if resi != first or name not in names_one:
            continue
        for resj, other, xyz2 in rows:
            if resj != second or other not in names_two:
                continue
            d = math.dist(xyz, xyz2)
            if best is None or d < best:
                best = d
    return best


def numbering(native):
    if native:
        return LYS, SER, THR, ASP
    pairs = json.load(open(CMAP))
    back = {}
    for capb, ptka in pairs.items():
        back[ptka] = int(capb) + 1000
    return back[LYS], back[SER], back[THR], back[ASP]


def row(label, path, chain, native):
    rows = atoms(path, chain)
    lys, ser, thr, asp = numbering(native)
    acid = ("OD1", "OD2")
    values = [
        gap(rows, asp, acid, ser, ("OG",)),
        gap(rows, asp, acid, thr, ("OG1",)),
        gap(rows, asp, acid, lys, ("NZ",)),
    ]
    text = []
    for value in values:
        text.append("none" if value is None else "%.2f" % value)
    print("%-20s %8s %8s %8s" % (label, text[0], text[1], text[2]))


if __name__ == "__main__":
    ref = sys.argv[1]
    print("%-20s %8s %8s %8s" % ("structure", "D161-S60", "D161-T61",
                                 "D161-K59"))
    row("ptka_holo receptor", "structures/ptka/ptka_holo.pdb", "A", True)
    row("AlphaFold apo PtkA", "structures/ptka/ptka_AF_chainA.pdb", "A", True)
    row("2VED ring subunit", "structures/ptka/reference/2ved.pdb", "A", False)
    row("3BFV holo monomer", ref + "/3BFV.pdb", "A", False)
    row("4JLV holo monomer", ref + "/4JLV.pdb", "A", False)
    row("4JMP apo monomer", ref + "/4JMP.pdb", "A", False)
