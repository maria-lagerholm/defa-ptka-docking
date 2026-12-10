"""Write one docked model as a clean two chain file for a simulation.

Chain A is PtkA and chain B is DefA. Hydrogens are dropped, because GROMACS
builds its own. Residue 90 of DefA goes in as a plain cysteine, so that the
three complexes carry the same chemistry whatever method made them. Anything
that is not one of the two protein chains, such as a nucleotide, is left out.

A last residue for chain A may be given. HDOCK returns PtkA without its last
five residues, 233 to 237, so the three complexes are cut to 232 and hold the
same atoms whatever method made them.

Use: python3 make_md_input.py MODEL.pdb OUT.pdb [LAST RESIDUE OF CHAIN A]
"""
import sys

DROP = ["OD1", "OD2", "OD3"]

source = sys.argv[1]
out = sys.argv[2]
last = int(sys.argv[3]) if len(sys.argv) > 3 else 0

written = open(out, "w")
chain = ""
kept = 0
for line in open(source):
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if line[21] not in ("A", "B"):
        continue
    if last and line[21] == "A" and int(line[22:26]) > last:
        continue
    name = line[12:16].strip()
    residue = line[17:20].strip()
    element = line[76:78].strip()
    if element == "H" or (not element and name.startswith("H")):
        continue
    if residue in ("OCS", "OC3"):
        if name in DROP:
            continue
        line = "ATOM  " + line[6:17] + "CYS" + line[20:]
    if chain and line[21] != chain:
        written.write("TER\n")
    chain = line[21]
    written.write(line)
    kept = kept + 1
written.write("TER\nEND\n")
written.close()
print(out, kept, "atoms")
