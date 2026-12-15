"""Remove the models whose DefA interface sits mostly on residues 1 to 58.

Shi et al. 2024, doi 10.1073/pnas.2321890121, show that the DefA fragment 59
to 155 still binds PtkA, so residues 1 to 58 are not required for binding. A
model that makes more than half of its DefA contacts there disagrees with that
experiment.

A model is kept when fewer than LIMIT of its DefA interface residues are at or
below LAST_DISPENSABLE.

The first table counts by job, the second by cluster, read from
results/clusters.txt, which pose_families.py writes.

Use: python3 nterm_filter.py FOLDER [FOLDER ...]
"""
import os
import sys

LAST_DISPENSABLE = 58
LIMIT = 0.5
CLUSTERS = "results/clusters.txt"
KEPT = "results/kept_models.txt"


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
            keep = low < LIMIT * len(residues)
            models.append([job + "/" + name, keep])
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


every = []
print("job, models, models kept")
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    models = read_models(path, os.path.basename(folder))
    kept = 0
    for name, keep in models:
        if keep:
            kept = kept + 1
    every.extend(models)
    print("%s, %d, %d" % (os.path.basename(folder), len(models), kept))

total = 0
for name, keep in every:
    if keep:
        total = total + 1
print("all jobs, %d, %d" % (len(every), total))

out = open(KEPT, "w")
out.write("models whose DefA interface is less than %.2f on residues 1 to %d\n"
          % (LIMIT, LAST_DISPENSABLE))
for name, keep in every:
    if keep:
        out.write(name + "\n")
out.close()
print("written " + KEPT)

cluster_of = read_clusters()
if not cluster_of:
    sys.exit(0)

print("")
print("cluster, models, models kept")
for number in sorted(set(cluster_of.values())):
    models = 0
    kept = 0
    for name, keep in every:
        if cluster_of.get(name) == number:
            models = models + 1
            if keep:
                kept = kept + 1
    print("%d, %d, %d" % (number, models, kept))
