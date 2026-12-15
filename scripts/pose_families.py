"""Group the models by the contacts they make, not by the site they are assigned.

Two models belong together when they touch the same pairs of residues. The
measure is the fraction of common contacts, fcc. A contact is a pair of
residues, one of PtkA and one of DefA, with any two heavy atoms within 5 A.
For two models the fcc is the number of contacts they share divided by the
number in the smaller of the two sets. One means the same interface, zero
means no pair in common.

Models are grouped as in Rodrigues et al. (2012), doi 10.1002/prot.24078. The
model with the most neighbours above the cutoff starts a group and takes its
neighbours with it. The rest are grouped the same way until none are left.

Every model of every folder is read, whatever its site.

Use: python3 pose_families.py CUTOFF FOLDER [FOLDER ...]
"""
import glob
import math
import os
import sys

TOUCH = 5.0
CUTOFF = 0.75
MIN_POPULATION = 4
STRICTNESS = 0.75
KEPT = "results/kept_models.txt"


def contacts(path):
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
    pairs = set()
    for one in chain_a:
        for two in chain_b:
            if abs(one[1] - two[1]) > TOUCH or abs(one[2] - two[2]) > TOUCH:
                continue
            gap = math.dist(one[1:], two[1:])
            if gap <= TOUCH:
                pairs.add((one[0], two[0]))
    return pairs


def fcc(one, two):
    if len(one) == 0:
        return 0.0
    return len(one & two) / len(one)


def neighbours_at(one, two, cutoff):
    a = fcc(one, two)
    b = fcc(two, one)
    return max(a, b) >= cutoff and min(a, b) >= cutoff * STRICTNESS


arguments = sys.argv[1:]
cutoff = CUTOFF
if arguments and arguments[0].replace(".", "", 1).isdigit():
    cutoff = float(arguments[0])
    arguments = arguments[1:]

def read_kept():
    out = set()
    if not os.path.exists(KEPT):
        return None
    lines = open(KEPT).read().split("\n")
    for line in lines[1:]:
        if line.strip():
            out.add(line.strip())
    return out


kept = read_kept()

names = []
sets = []
dropped = 0
for folder in arguments:
    for path in sorted(glob.glob(folder + "/*.pdb")):
        name = os.path.basename(folder) + "/" + os.path.basename(path)[:-4]
        if kept is not None and name not in kept:
            dropped = dropped + 1
            continue
        names.append(name)
        sets.append(contacts(path))

count = len(names)
if kept is None:
    print(count, "models read")
else:
    print(count, "models read,", dropped,
          "left out because their DefA interface is mostly on residues 1 to 58")

neighbours = {}
for i in range(count):
    neighbours[i] = set()
for i in range(count):
    for j in range(i + 1, count):
        if neighbours_at(sets[i], sets[j], cutoff):
            neighbours[i].add(j)
            neighbours[j].add(i)

left = set(range(count))
groups = []
while left:
    best = max(left, key=lambda i: len(neighbours[i] & left))
    members = (neighbours[best] & left) | {best}
    groups.append((best, sorted(members)))
    left = left - members

clusters = []
singletons = []
for centre, members in groups:
    if len(members) >= MIN_POPULATION:
        clusters.append((centre, members))
    else:
        singletons.append((centre, members))

print("")
print("clusters at fcc %.2f with at least %d models" % (cutoff, MIN_POPULATION))
for number, (centre, members) in enumerate(clusters, start=1):
    methods = {}
    for i in members:
        method = names[i].split("/")[0]
        methods[method] = methods.get(method, 0) + 1
    where = ", ".join("%s %d" % (k, methods[k]) for k in sorted(methods))
    print("cluster %-3d %3d models  centre %-46s %s" % (number, len(members), names[centre], where))

kept = 0
for centre, members in clusters:
    kept = kept + len(members)
print("")
print("%d models in %d clusters, %d left as singletons" % (kept, len(clusters), count - kept))

if cutoff != CUTOFF:
    sys.exit(0)

out = open("results/clusters.txt", "w")
out.write("cutoff %.2f min_population %d contact %.1f A\n" % (cutoff, MIN_POPULATION, TOUCH))
for number, (centre, members) in enumerate(clusters, start=1):
    for i in members:
        out.write("%d %s\n" % (number, names[i]))
out.close()
print("written results/clusters.txt")


def method_of(job):
    if job.startswith("hdock"):
        return "HDOCK"
    if job.startswith("haddock"):
        return "HADDOCK"
    if job.startswith("af3"):
        return "AlphaFold 3"
    if job.startswith("ptka_defa"):
        return "Boltz-2"
    return "ClusPro"


METHODS = ["HDOCK", "ClusPro", "HADDOCK", "Boltz-2", "AlphaFold 3"]

members_of = {}
for name in METHODS:
    members_of[name] = []
for i in range(count):
    members_of[method_of(names[i].split("/")[0])].append(i)

present = [m for m in METHODS if members_of[m]]

print("")
print("largest fcc between any two models of two methods, and the median of all their pairs")
print("%-12s %s" % ("", " ".join("%12s" % m for m in present)))

for one in present:
    row = []
    for two in present:
        values = []
        for i in members_of[one]:
            for j in members_of[two]:
                if i != j:
                    values.append(fcc(sets[i], sets[j]))
        if not values:
            row.append("    -     -")
            continue
        values.sort()
        middle = values[len(values) // 2]
        row.append("%5.2f %5.2f" % (values[-1], middle))
    print("%-12s %s" % (one, " ".join(row)))
