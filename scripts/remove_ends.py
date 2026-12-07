import glob
import os

FIRST = 5
LAST = 150
HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "structures")

SOURCES = [os.path.join(HERE, "af_control", "defa_AF_chainB.pdb")]
SOURCES = SOURCES + sorted(glob.glob(os.path.join(HERE, "*", "*_dock.pdb")))
SOURCES = SOURCES + sorted(glob.glob(os.path.join(HERE, "*", "*_dock_cys90.pdb")))

for source in SOURCES:
    kept = []
    residues = set()
    for line in open(source):
        if line.startswith("ATOM"):
            number = int(line[22:26])
            if number < FIRST or number > LAST:
                continue
            residues.add(number)
        kept.append(line)
    target = source.replace(".pdb", "_noends.pdb")
    open(target, "w").writelines(kept)
    print(os.path.relpath(target, HERE), len(residues), "residues")
