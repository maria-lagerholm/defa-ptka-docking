"""Report where the DefA C terminal helix lands on PtkA.

Shi et al. 2024 PNAS 121:e2321890121 found that DefA 59 to 155 binds PtkA
without inhibiting it, and that deleting DefA 156 to 160 abolishes
inhibition. This script asks which PtkA residues DefA 146 to 160 and DefA
156 to 160 touch across the cofolded models, and classifies every contact
by the surfaces listed in ptka_sites.txt.

Use: python3 cterm_contacts.py "MODEL*.pdb"
"""
import sys
import glob

from contacts import read, contacts, DISORDERED, ATP_POCKET
from contacts import ACTIVATOR_OBSERVED

HELIX = set(range(146, 161))
TAIL = set(range(156, 161))


def touched(pairs, source):
    return {p[2] for p in pairs if p[0] in source}


def main(paths):
    tally = {}
    for path in paths:
        pairs = contacts(read(path), "B", "A")
        helix = touched(pairs, HELIX)
        tail = touched(pairs, TAIL)
        order = sorted(helix - DISORDERED)
        print(path.split("/")[-1],
              "helix", len(helix), "ordered", len(order),
              "atp", sorted(set(order) & ATP_POCKET),
              "act", sorted(set(order) & ACTIVATOR_OBSERVED),
              "| tail", sorted(tail))
        for resi in order:
            tally[resi] = tally.get(resi, 0) + 1
    n = len(paths)
    common = sorted(k for k, v in tally.items() if v >= 0.8 * n)
    print("models", n)
    print("helix touches in at least 80 per cent", common)
    print("  of those in the ATP pocket", sorted(set(common) & ATP_POCKET))
    print("  of those in the activator site",
          sorted(set(common) & ACTIVATOR_OBSERVED))


if __name__ == "__main__":
    files = []
    for arg in sys.argv[1:]:
        files.extend(sorted(glob.glob(arg)))
    main(files)
