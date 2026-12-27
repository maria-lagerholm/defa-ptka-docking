"""Report where a peptide chain lands on PtkA across replicate models.

Use: python3 peptide_site.py CHAIN "MODEL*.pdb"

CHAIN is the peptide's chain id, T for the TkmA activator segment and P for
a designed peptide. Contacts with residues listed as DISORDERED are counted
separately and are not evidence, because the predictor does not place them.
"""
import sys
import glob

from contacts import read, contacts, ATP_POCKET, ACTIVATOR_OBSERVED
from contacts import DISORDERED


def main(chain, paths):
    tally = {}
    rows = []
    for path in paths:
        pairs = contacts(read(path), chain, "A")
        kinase = {p[2] for p in pairs}
        order = kinase - DISORDERED
        rows.append((path.split("/")[-1], len(kinase), len(order),
                     len(order & ACTIVATOR_OBSERVED),
                     len(order & ATP_POCKET)))
        for resi in order:
            tally[resi] = tally.get(resi, 0) + 1
    for r in rows:
        print("%-42s ptka %3d ordered %3d activator %3d atp %3d" % r)
    n = len(paths)
    common = sorted(k for k, v in tally.items() if v >= 0.8 * n)
    print("models", n)
    print("ordered contacts in at least 80 per cent", common)
    print("  in the activator site",
          sorted(set(common) & ACTIVATOR_OBSERVED))
    print("  in the ATP pocket", sorted(set(common) & ATP_POCKET))
    print("median ordered contacts",
          sorted(r[2] for r in rows)[len(rows) // 2])


if __name__ == "__main__":
    files = []
    for arg in sys.argv[2:]:
        files.extend(sorted(glob.glob(arg)))
    main(sys.argv[1], files)
