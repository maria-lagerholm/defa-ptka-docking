"""Report which known surfaces of PtkA a docked model touches.

PtkA is chain A, DefA or a decoy is chain B, ADP and Mg are chain C and D
when a server keeps them in their own chains. Two heavy atoms count as a
contact within 4.0 A. The surfaces are read from ptka_sites.txt, which is the
one place they are defined.

No model is given a site. The script reports what each model touches and
stops there, because a share of an interface says where a model sits, not
that it belongs there. Read ACTIVATOR_OBSERVED rather than ACTIVATOR_SITE,
and discard any contact that falls in DISORDERED.

Use: python3 contacts.py MODEL.pdb [MODEL.pdb ...]
"""
import sys
import os
import json

CUT = 4.0
SITES_FILE = os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "structures", "ptka", "ptka_sites.txt")
CLAIM = {95, 150, 152}
TAIL = set(range(156, 161))


def load_sites(path=SITES_FILE):
    sites = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        sites[parts[0]] = {int(x) for x in parts[1:]}
    return sites


SITES = load_sites()
ATP_POCKET = SITES["ATP_POCKET"]
SUBSTRATE_SITE = SITES["SUBSTRATE_SITE"]
ACTIVATOR_SITE = SITES["ACTIVATOR_SITE"]
ACTIVATOR_OBSERVED = SITES["ACTIVATOR_OBSERVED"]
DISORDERED = SITES["DISORDERED"]
TYR_CLUSTER = SITES["TYR_CLUSTER"]


def read(path):
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        atoms.append((line[21], int(line[22:26]), line[17:20].strip(),
                      float(line[30:38]), float(line[38:46]),
                      float(line[46:54])))
    return atoms


def cell(atom):
    return (int(atom[3] // CUT), int(atom[4] // CUT), int(atom[5] // CUT))


def near(a, b):
    gap = (a[3] - b[3]) ** 2 + (a[4] - b[4]) ** 2 + (a[5] - b[5]) ** 2
    return gap <= CUT * CUT


def contacts(atoms, first, second):
    grid = {}
    for atom in atoms:
        if atom[0] == second:
            grid.setdefault(cell(atom), []).append(atom)
    pairs = set()
    for atom in atoms:
        if atom[0] != first:
            continue
        x, y, z = cell(atom)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for other in grid.get((x + dx, y + dy, z + dz), ()):
                        if near(atom, other):
                            pairs.add((atom[1], atom[2],
                                       other[1], other[2]))
    return pairs


def confidence(path):
    folder, name = os.path.split(path)
    found = os.path.join(folder,
                         "confidence_" + name.replace(".pdb", ".json"))
    if not os.path.exists(found):
        return ""
    data = json.load(open(found))
    text = "ipTM=%.2f pLDDT=%.2f" % (data["iptm"], data["complex_plddt"])
    pair = data.get("pair_chains_iptm", {}).get("0", {}).get("1")
    if pair is not None:
        text += " pair_ipTM=%.2f" % pair
    return text


def show(path):
    atoms = read(path)
    pairs = contacts(atoms, "B", "A")
    partner = {x[0] for x in pairs}
    kinase = {x[2] for x in pairs}
    named = {
        "ATP pocket": sorted(kinase & ATP_POCKET),
        "substrate site": sorted(kinase & SUBSTRATE_SITE),
        "activator observed": sorted(kinase & ACTIVATOR_OBSERVED),
        "Tyr cluster": sorted(kinase & TYR_CLUSTER),
        "disordered": sorted(kinase & DISORDERED),
    }
    counts = ", ".join("%s %d" % (k, len(named[k])) for k in named)
    print("\n== %s  %s" % (path, confidence(path)))
    print("  %d PtkA residues touched, of them %s" % (len(kinase), counts))
    print("  partner interface:", ",".join(str(r) for r in sorted(partner)))
    print("  PtkA interface:", ",".join(str(r) for r in sorted(kinase)))
    for key in named:
        if named[key]:
            print("  %-20s %s"
                  % (key + ":", ",".join(str(r) for r in named[key])))
    reaching = {x[0] for x in pairs if x[2] in ATP_POCKET}
    if reaching & CLAIM:
        print("  a DefA residue named by Shi et al. reaches the pocket")
    if reaching & TAIL:
        print("  the DefA C terminal tail reaches the pocket")
    if any(a[0] == "C" for a in atoms):
        on_kinase = {x[2] for x in contacts(atoms, "C", "A")}
        on_partner = sorted({x[2] for x in contacts(atoms, "C", "B")})
        print("  ADP on PtkA:", sorted(on_kinase & ATP_POCKET),
              "| ADP touches partner:", on_partner or "no")


def main():
    for path in sys.argv[1:]:
        show(path)


if __name__ == "__main__":
    main()
