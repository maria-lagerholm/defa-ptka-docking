"""Write the models of a docking job as one ensemble file for HADDOCK.

Hydrogens are dropped, because HADDOCK builds its own. Every model becomes one
MODEL block of the output file, so one HADDOCK run refines them all.

Use: python3 make_refine_input.py FOLDER OUT.pdb
"""
import glob
import sys


folder = sys.argv[1]
out = sys.argv[2]

paths = sorted(glob.glob(folder + "/*.pdb"))
if not paths:
    raise RuntimeError("no model files in " + folder)

written = open(out, "w")
number = 0
for path in paths:
    number = number + 1
    written.write("MODEL     %4d\n" % number)
    chain = ""
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if chain and line[21] != chain:
            written.write("TER\n")
        chain = line[21]
        name = line[12:16].strip()
        element = line[76:78].strip()
        if element == "H" or (not element and name.startswith("H")):
            continue
        written.write(line)
    written.write("TER\nENDMDL\n")
written.write("END\n")
written.close()
print(out, number, "models")
