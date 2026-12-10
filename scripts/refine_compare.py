"""Compare the HDOCK models with the same models after refinement.

The refined models come from one HADDOCK run on an ensemble. The ensemble was
written by make_refine_input.py in the order in which the model files sort, so
the first model of the ensemble is `emref_1`, the second `emref_2`, and so on.
The refined files are therefore matched to the input files by that order, not
by name.

For each pair the script gives the number of atom pairs within 4 A before and
after, the share of residue pairs that survive, and the verdict of each file as
contacts.py reads it.

Use: python3 refine_compare.py RAW_FOLDER REFINED_FOLDER
"""
import glob
import math
import re
import subprocess
import sys

TOUCH = 4.0


def read(path):
    chain_a = []
    chain_b = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        atom = (int(line[22:26]), float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if line[21] == "A":
            chain_a.append(atom)
        if line[21] == "B":
            chain_b.append(atom)
    return chain_a, chain_b


def interface(path):
    chain_a, chain_b = read(path)
    pairs = set()
    atoms = 0
    for one in chain_a:
        for two in chain_b:
            if abs(one[1] - two[1]) > TOUCH or abs(one[2] - two[2]) > TOUCH:
                continue
            if math.dist(one[1:], two[1:]) <= TOUCH:
                pairs.add((one[0], two[0]))
                atoms = atoms + 1
    return pairs, atoms


def verdicts(paths):
    result = subprocess.run(["python3", "scripts/contacts.py"] + paths,
                            capture_output=True, text=True)
    found = []
    for line in result.stdout.split("\n"):
        if line.startswith("== "):
            found.append(line.split("->")[1].split("(")[0].strip())
    return found


def number_of(path):
    return int(re.findall(r"(\d+)", path.split("/")[-1])[-1])


raw_paths = sorted(glob.glob(sys.argv[1] + "/*.pdb"))
refined_paths = sorted(glob.glob(sys.argv[2] + "/*.pdb"), key=number_of)

if len(raw_paths) != len(refined_paths):
    raise RuntimeError("the two folders hold a different number of models")

raw_verdicts = verdicts(raw_paths)
refined_verdicts = verdicts(refined_paths)

print("%-14s %-14s %8s %8s %7s  %s" % ("model", "refined", "before", "after", "kept", "verdict"))
changed = 0
for i in range(len(raw_paths)):
    before_pairs, before_atoms = interface(raw_paths[i])
    after_pairs, after_atoms = interface(refined_paths[i])
    kept = 100.0 * len(before_pairs & after_pairs) / max(1, len(before_pairs))
    same = raw_verdicts[i] == refined_verdicts[i]
    if not same:
        changed = changed + 1
    print("%-14s %-14s %8d %8d %6.0f %%  %s" % (
        raw_paths[i].split("/")[-1], refined_paths[i].split("/")[-1],
        before_atoms, after_atoms, kept,
        refined_verdicts[i] if same else raw_verdicts[i] + " became " + refined_verdicts[i]))

print("")
print("%d of %d models change their verdict" % (changed, len(raw_paths)))
