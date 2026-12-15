"""How much of each DefA interface lies on residues 1 to 58.

Shi et al. 2024, doi 10.1073/pnas.2321890121, show that the DefA fragment 59
to 155 still binds PtkA in a yeast two hybrid assay. That shows residues 1 to
58 are not needed for a detectable interaction. It does not show that they
make no contacts when the whole protein binds, so this script reports the
share and removes nothing.

A model is counted as N terminal when more than LIMIT of its DefA interface
residues are at or below LAST_DISPENSABLE.

The first table counts by job, the second by cluster, read from
results/clusters.txt, which pose_families.py writes.

Use: python3 nterm_filter.py FOLDER [FOLDER ...]
"""
import os
import sys

LAST_DISPENSABLE = 58
LIMIT = 0.5
CLUSTERS = "results/clusters.txt"


def read_models(path, job):
    models = []
    name = None
    for line in open(path):
        if line.startswith("=="):
            name = os.path.basename(line.split()[1])[:-4]
        if line.strip().startswith("DefA interface:"):
            residues = line.split(":")[1].replace(",", " ").split()
            low = 0
            for residue in residues:
                if int(residue) <= LAST_DISPENSABLE:
                    low = low + 1
            share = low / len(residues) if residues else 0.0
            models.append([job + "/" + name, share])
    return models


def read_clusters():
    out = {}
    if not os.path.exists(CLUSTERS):
        return out
    lines = open(CLUSTERS).read().split("\n")
    for line in lines[1:]:
        parts = line.split()
        if len(parts) == 2:
            out[parts[1]] = int(parts[0])
    return out


def report(label, models):
    if not models:
        return
    many = 0
    total = 0.0
    for name, share in models:
        total = total + share
        if share > LIMIT:
            many = many + 1
    print("%s, %d, %d, %.2f" % (label, len(models), many, total / len(models)))


every = []
print("job, models, models mostly on 1 to 58, mean share on 1 to 58")
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    models = read_models(path, os.path.basename(folder))
    every.extend(models)
    report(os.path.basename(folder), models)
report("all jobs", every)

cluster_of = read_clusters()
if not cluster_of:
    sys.exit(0)

print("")
print("cluster, models, models mostly on 1 to 58, mean share on 1 to 58")
for number in sorted(set(cluster_of.values())):
    models = []
    for name, share in every:
        if cluster_of.get(name) == number:
            models.append([name, share])
    report(str(number), models)
