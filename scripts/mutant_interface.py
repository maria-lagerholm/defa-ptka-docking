"""Count the models in which Asn95, Tyr150 or Glu152 of DefA lies in the interface.

Shi et al. 2024, doi 10.1073/pnas.2321890121, report that each of these three
point mutations abolishes binding to PtkA in vivo. A model that places none of
them in its interface disagrees with that experiment.

The first table counts by job. The second counts by cluster, read from
results/clusters.txt, which pose_families.py writes. A cluster is a group of
models that make the same interface, so it is the unit the experiment can
speak to.

Use: python3 mutant_interface.py FOLDER [FOLDER ...]
"""
import os
import sys

MUTANTS = [95, 150, 152]
CLUSTERS = "results/clusters.txt"


def read_models(path):
    models = []
    name = None
    for line in open(path):
        if line.startswith("=="):
            name = line.split()[1]
        if line.strip().startswith("DefA interface:"):
            residues = line.split(":")[1].replace(",", " ").split()
            found = False
            for number in MUTANTS:
                if str(number) in residues:
                    found = True
            models.append([name, found])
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
print("job, models, models with a mutant residue in the interface")
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    models = read_models(path)
    hits = 0
    for name, found in models:
        if found:
            hits = hits + 1
        key = os.path.basename(folder) + "/" + os.path.basename(name)[:-4]
        every.append([key, found])
    print("%s, %d, %d" % (os.path.basename(folder), len(models), hits))

total = 0
for name, found in every:
    if found:
        total = total + 1
print("all jobs, %d, %d" % (len(every), total))

cluster_of = read_clusters()
if not cluster_of:
    sys.exit(0)

print("")
print("cluster, models, models with a mutant residue in the interface")
numbers = sorted(set(cluster_of.values()))
for number in numbers:
    models = 0
    hits = 0
    for name, found in every:
        if cluster_of.get(name) == number:
            models = models + 1
            if found:
                hits = hits + 1
    print("%d, %d, %d" % (number, models, hits))
