"""Measure how far the C-terminal helix of DefA is from the surfaces that carry inhibition.

Shi et al. 2024, doi 10.1073/pnas.2321890121, place inhibition in DefA 156 to
160 and propose that this helix sits in the ATP binding site of PtkA and
blocks access to the activator TkmA. A complex that is to explain inhibition
must bring the helix to those two surfaces.

For each complex the shortest heavy atom distance is printed from the helix,
and from the whole tail 151 to 160, to the ATP pocket and to the activator
site of `structures/ptka/ptka_sites.txt`. The nearest residue pair is named.

Use: python3 helix_to_sites.py COMPLEX.pdb [COMPLEX.pdb ...]
     COMPLEX.pdb holds PtkA as chain A and DefA as chain B.
"""
import os
import sys

from Bio.PDB import PDBParser

SITES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "..", "structures", "ptka", "ptka_sites.txt")
SEGMENTS = [["helix 156 to 160", 156, 160], ["tail 151 to 160", 151, 160]]


def read_sites():
    sites = {}
    for line in open(SITES_FILE):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        sites[parts[0]] = [int(number) for number in parts[1:]]
    return sites


def heavy_atoms(chain, numbers):
    atoms = []
    for residue in chain:
        if residue.id[1] not in numbers:
            continue
        for atom in residue:
            if atom.element != "H":
                atoms.append([residue.get_resname(), residue.id[1], atom.coord])
    return atoms


def closest(first, second):
    best = None
    for name_a, number_a, coord_a in first:
        for name_b, number_b, coord_b in second:
            gap = float(sum((coord_a - coord_b) ** 2)) ** 0.5
            if best is None or gap < best[0]:
                best = [gap, name_a, number_a, name_b, number_b]
    return best


sites = read_sites()
parser = PDBParser(QUIET=True)

for path in sys.argv[1:]:
    model = parser.get_structure("complex", path)[0]
    print(os.path.basename(path))
    for label, first, last in SEGMENTS:
        numbers = list(range(first, last + 1))
        defa = heavy_atoms(model["B"], numbers)
        for site in ["ATP_POCKET", "ACTIVATOR_SITE"]:
            ptka = heavy_atoms(model["A"], sites[site])
            gap, defa_name, defa_number, ptka_name, ptka_number = closest(defa, ptka)
            print("  %-16s %-15s %6.2f A  %s%d to %s%d" % (
                label, site, gap, defa_name, defa_number, ptka_name, ptka_number))
