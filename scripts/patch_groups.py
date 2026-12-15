"""Group the docked models by the patch of PtkA they cover, naming no site first.

`contacts.py` asks which of three known surfaces a model covers most. That can
only return a known surface, so a patch nobody has named would be filed under
whichever known set it happens to graze. This script asks the other question.
It reads the PtkA interface of every model from the `contacts.txt` files, groups
models whose patches overlap, and only then reports how much of each group lies
in a known site.

Two patches are called the same when the share of residues they have in common,
over the residues in either, reaches OVERLAP. The model with the most neighbours
starts a group and takes its neighbours with it, as in
[Rodrigues et al. (2012)](https://doi.org/10.1002/prot.24078).

Use: python3 patch_groups.py RESULTS_FOLDER
"""
import os
import sys

OVERLAP = 0.5
SHOWN = 12

ATP_POCKET = {10, 11, 14, 52, 55, 56, 57, 58, 59, 60, 61, 83, 88, 161, 215, 216}
SUBSTRATE_SITE = {54, 55, 59, 83, 85, 86, 163, 164, 166, 167, 194}
ACTIVATOR_SITE = {1, 2, 3, 4, 5, 16, 25, 28, 29, 31, 32, 35, 36, 61, 62, 182, 185,
                  187, 188, 189, 190, 191, 192, 195, 196, 199, 209, 210, 211, 212,
                  213, 214, 215, 216, 217, 219, 220, 221, 224, 225}
TYR_CLUSTER = {225, 227, 228}
KNOWN = ATP_POCKET | SUBSTRATE_SITE | ACTIVATOR_SITE | TYR_CLUSTER


def read_models(root):
    models = []
    for here, folders, names in os.walk(root):
        if "contacts.txt" not in names:
            continue
        path = os.path.join(here, "contacts.txt")
        folder = os.path.basename(here)
        name = ""
        for line in open(path):
            if line.startswith("== "):
                name = line.split()[1]
            if line.strip().startswith("PtkA interface:"):
                text = line.split(":")[1].strip()
                if text:
                    residues = set()
                    for part in text.split(","):
                        residues.add(int(part))
                    models.append((name, folder, residues))
    return models


def same_patch(one, other):
    shared = len(one & other)
    if shared == 0:
        return False
    return shared / len(one | other) >= OVERLAP


def group(models):
    """The model with the most neighbours starts a group and takes them with it,
    Single linkage would chain two patches that merely
    share an edge into one group."""
    neighbours = {}
    for i in range(len(models)):
        neighbours[i] = set()
    for i in range(len(models)):
        for j in range(i + 1, len(models)):
            if same_patch(models[i][2], models[j][2]):
                neighbours[i].add(j)
                neighbours[j].add(i)
    left = set(range(len(models)))
    groups = {}
    while left:
        best = max(left, key=lambda i: len(neighbours[i] & left))
        members = [best] + sorted(neighbours[best] & left)
        groups[best] = members
        left = left - set(members)
    return groups


def describe(residues):
    if not residues:
        return "nothing"
    parts = []
    for name, site in [("activator", ACTIVATOR_SITE), ("substrate", SUBSTRATE_SITE),
                       ("ATP", ATP_POCKET), ("Tyr", TYR_CLUSTER)]:
        shared = len(residues & site)
        if shared:
            parts.append("%s %d" % (name, shared))
    if not parts:
        return "no known site"
    return ", ".join(parts)


def main():
    root = sys.argv[1]
    models = read_models(root)
    groups = group(models)
    order = sorted(groups.values(), key=len, reverse=True)

    print("%d models, %d groups at an overlap of %.1f" % (len(models), len(groups), OVERLAP))
    print()
    print("%-7s %-6s %-30s %-24s %s" % ("models", "core", "methods", "known sites", "outside"))

    for members in order[:SHOWN]:
        counted = {}
        for i in members:
            for residue in models[i][2]:
                counted[residue] = counted.get(residue, 0) + 1
        core = set()
        for residue in counted:
            if counted[residue] > len(members) / 2:
                core.add(residue)
        methods = sorted({models[i][1].split("_")[0] for i in members})
        outside = sorted(core - KNOWN)
        print("%-7d %-6d %-30s %-24s %d of %d" % (
            len(members), len(core), ",".join(methods)[:30], describe(core),
            len(outside), len(core)))

    singles = 0
    for members in groups.values():
        if len(members) == 1:
            singles = singles + 1
    print()
    print("%d groups hold a single model" % singles)

    unknown = 0
    for name, folder, residues in models:
        if not residues & KNOWN:
            unknown = unknown + 1
    print("%d models of %d touch no residue of any known site" % (unknown, len(models)))


main()
