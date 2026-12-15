"""Score a docked PtkA-DefA model against the three known surfaces of PtkA.

PtkA is chain A, DefA is chain B. A transplanted nucleotide is chain C (ADP)
and chain D (Mg). Two atoms count as a contact when they lie within 4.0 A.

The three surfaces come from ptka/ptka_sites.txt, which was built by
superposing the AlphaFold model of PtkA on the CapB kinase domain of PDB 2VED
(Olivares-Illana et al., PLoS Biol 2008). They are not interchangeable:

  ATP_POCKET      where ADP and Mg sit. The site Shi et al. 2024 propose DefA blocks.
  SUBSTRATE_SITE  where the C-terminal Tyr tail of the NEIGHBOURING PtkA subunit
                  lies in the ring, i.e. the trans-autophosphorylation site.
  ACTIVATOR_SITE  where the TkmA activation domain binds, by homology to CapA1.

A model is given a site only when at least MIN_SHARE of the PtkA residues it
touches lie in that site, and no other named site holds more. A model that
grazes a site with one or two residues is reported as UNASSIGNED, because the
three sites cover 61 of the 237 residues of PtkA and a patch nobody has named
would otherwise be filed under whichever site it happens to touch. Step 12.6 of
the notebook groups the models by patch without using these lists, and Step 12.7
shows why the share is a quarter. threshold_check.py measures it.

Use: python3 contacts.py MODEL.pdb [MODEL.pdb ...]
"""
import sys, os, json

CUT = 4.0
MIN_SHARE = 0.25

ATP_POCKET = {10, 11, 14, 52, 55, 56, 57, 58, 59, 60, 61, 83, 88, 161, 215, 216}
SUBSTRATE_SITE = {54, 55, 59, 83, 85, 86, 163, 164, 166, 167, 194}
ACTIVATOR_SITE = {1, 2, 3, 4, 5, 16, 25, 28, 29, 31, 32, 35, 36, 61, 62, 182, 185,
                  187, 188, 189, 190, 191, 192, 195, 196, 199, 209, 210, 211, 212,
                  213, 214, 215, 216, 217, 219, 220, 221, 224, 225}
TYR_CLUSTER = {225, 227, 228}

PAPER_POCKET = {19, 59, 88, 91, 94}   # as named by Shi et al. 2024
CLAIM = {95, 150, 152}                # DefA residues they mutated
TAIL = set(range(156, 161))           # DefA residues whose removal abolishes inhibition


def read(fn):
    atoms = []
    for l in open(fn):
        if l.startswith(("ATOM", "HETATM")):
            el = l[76:78].strip() or l[12:16].strip()[0]
            if el != "H":
                atoms.append((l[21], int(l[22:26]), l[17:20].strip(),
                              float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return atoms


def contacts(atoms, c1, c2):
    """Every (res1, name1, res2, name2) pair of chain c1 against chain c2 within CUT."""
    grid, pairs = {}, set()
    for a in atoms:
        if a[0] == c2:
            grid.setdefault((int(a[3] // CUT), int(a[4] // CUT), int(a[5] // CUT)), []).append(a)
    for a in atoms:
        if a[0] != c1:
            continue
        g = (int(a[3] // CUT), int(a[4] // CUT), int(a[5] // CUT))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for b in grid.get((g[0] + dx, g[1] + dy, g[2] + dz), ()):
                        if ((a[3] - b[3]) ** 2 + (a[4] - b[4]) ** 2
                                + (a[5] - b[5]) ** 2) <= CUT * CUT:
                            pairs.add((a[1], a[2], b[1], b[2]))
    return pairs


def conf(fn):
    """Boltz-2 writes a confidence_<name>.json beside each model; ClusPro and HDOCK do not."""
    d, b = os.path.split(fn)
    c = os.path.join(d, "confidence_" + b.replace(".pdb", ".json"))
    if not os.path.exists(c):
        return ""
    j = json.load(open(c))
    ab = j.get("pair_chains_iptm", {}).get("0", {}).get("1")
    s = "ipTM=%.2f pLDDT=%.2f" % (j["iptm"], j["complex_plddt"])
    return s + (" PtkA-DefA_ipTM=%.2f" % ab if ab is not None else "")


def fmt(pairs):
    return "; ".join("%s%d-%s%d" % (x[1], x[0], x[3], x[2]) for x in sorted(pairs))


for fn in sys.argv[1:]:
    at = read(fn)
    p = contacts(at, "B", "A")
    defa = {x[0] for x in p}
    ptka = {x[2] for x in p}

    hit = {
        "ATP pocket":     sorted(ptka & ATP_POCKET),
        "substrate site": sorted(ptka & SUBSTRATE_SITE),
        "activator site": sorted(ptka & ACTIVATOR_SITE),
        "Tyr cluster":    sorted(ptka & TYR_CLUSTER),
    }
    # the site named is the surface DefA covers most, and only when that surface holds
    # at least MIN_SHARE of the PtkA residues the model touches; otherwise UNASSIGNED.
    # the Tyr cluster is three residues, too small to be named a site, so it is left
    # out of the choice and reported below as a detail of the model.
    named = ["ATP pocket", "substrate site", "activator site"]
    best = max(named, key=lambda k: len(hit[k]))
    share = len(hit[best]) / len(ptka) if ptka else 0.0
    if share >= MIN_SHARE:
        site = "%s (%d of %d residues)" % (best, len(hit[best]), len(ptka))
    else:
        site = "UNASSIGNED (%d of %d residues in the nearest named site)" % (
            len(hit[best]), len(ptka))
    # a flag is raised only when that DefA residue itself touches a pocket residue;
    # being somewhere in the interface while another residue touches the pocket does not count
    in_pocket = {x[0] for x in p if x[2] in ATP_POCKET}
    if in_pocket & CLAIM:
        site += "  [PAPER-LIKE: a claimed DefA residue reaches the pocket]"
    if in_pocket & TAIL:
        site += "  [TAIL IN POCKET]"

    print("\n== %s  %s  -> %s" % (fn, conf(fn), site))
    print("  DefA interface:", ",".join(map(str, sorted(defa))))
    print("  PtkA interface:", ",".join(map(str, sorted(ptka))))
    for k in ("ATP pocket", "substrate site", "activator site", "Tyr cluster"):
        if hit[k]:
            print("  %-15s %s" % (k + ":", ",".join(map(str, hit[k]))))
    paper = sorted(ptka & PAPER_POCKET)
    if paper:
        print("  %-15s %s   (only 59 and 88 of these line the nucleotide)"
              % ("Shi et al. set:", ",".join(map(str, paper))))
    pocket_pairs = {x for x in p if x[2] in ATP_POCKET}
    if pocket_pairs:
        print("  DefA->ATP pocket pairs:", fmt(pocket_pairs))
    if any(a[0] == "C" for a in at):
        lp, lb = contacts(at, "C", "A"), contacts(at, "C", "B")
        print("  ADP sits on PtkA:", sorted({x[2] for x in lp} & ATP_POCKET),
              "| ADP touches DefA:", sorted({x[2] for x in lb}) or "no")
