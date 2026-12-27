import sys
from kabsch import fit, rmsd


def ca(path, chain, low):
    out = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        if line[21] != chain:
            continue
        if line[12:16].strip() != "CA":
            continue
        resi = int(line[22:26])
        if resi < low:
            continue
        out[resi] = (float(line[30:38]), float(line[38:46]),
                     float(line[46:54]))
    return out


def compare(label, a, b):
    shared = sorted(set(a) & set(b))
    mobile = [a[k] for k in shared]
    target = [b[k] for k in shared]
    rot, origin, centre = fit(mobile, target)
    print("%-46s %4d %5.2f" % (label, len(shared),
                               rmsd(mobile, target, rot, origin, centre)))


if __name__ == "__main__":
    ref = sys.argv[1]
    ved = "structures/ptka/reference/2ved.pdb"
    ring_a = ca(ved, "A", 1001)
    ring_b = ca(ved, "B", 1001)
    holo = ca(ref + "/3BFV.pdb", "A", 1001)
    holo_b = ca(ref + "/3BFV.pdb", "B", 1001)
    apo = ca(ref + "/4JMP.pdb", "A", 1001)
    holo2 = ca(ref + "/4JLV.pdb", "A", 1001)
    compare("2VED ring subunit vs 3BFV holo monomer", ring_a, holo)
    compare("2VED ring subunit vs 4JMP apo monomer", ring_a, apo)
    compare("2VED ring subunit vs 4JLV holo monomer", ring_a, holo2)
    compare("2VED subunit A vs 2VED subunit B", ring_a, ring_b)
    compare("3BFV chain A vs 3BFV chain B", holo, holo_b)
    compare("3BFV holo vs 4JMP apo", holo, apo)


def mapped(path, chain, cmap):
    import json
    pairs = json.load(open(cmap))
    source = ca(path, chain, 1001)
    out = {}
    for capb, ptka in pairs.items():
        key = int(capb) + 1000
        if key in source:
            out[ptka] = source[key]
    return out
