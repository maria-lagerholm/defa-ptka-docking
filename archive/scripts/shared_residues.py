"""Which residues the models of one cluster hold in common.

A cluster is a group of models that make the same interface, written by
pose_families.py into results/clusters.txt. For each cluster this lists the
residues of PtkA and of DefA that lie in the interface of half or more of its
models, which is the footprint the cluster agrees on.

The same count is made for each method over all its models, as a check on
whether a method agrees with itself outside its cluster.

Use: python3 shared_residues.py FOLDER [FOLDER ...]
"""
import os
import sys

OFTEN = 0.5
CLUSTERS = "results/clusters.txt"
SITES = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "..", "structures", "ptka", "ptka_sites.txt")


def read_site(name):
    out = set()
    for line in open(SITES):
        if line.startswith(name):
            for text in line.split()[1:]:
                out.add(int(text))
    return out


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


def read_models(path, job):
    models = []
    current = {}
    name = None
    for line in open(path):
        if line.startswith("=="):
            name = os.path.basename(line.split()[1])[:-4]
            current = {"name": job + "/" + name}
        text = line.strip()
        if text.startswith("DefA interface:"):
            current["DefA"] = set(int(x) for x in text.split(":")[1].replace(",", " ").split())
        if text.startswith("PtkA interface:"):
            current["PtkA"] = set(int(x) for x in text.split(":")[1].replace(",", " ").split())
            models.append(current)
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


def common(models, protein):
    counts = {}
    for model in models:
        for residue in model[protein]:
            counts[residue] = counts.get(residue, 0) + 1
    out = set()
    for residue in counts:
        if counts[residue] >= OFTEN * len(models):
            out.add(residue)
    return out


every = []
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if os.path.exists(path):
        every.extend(read_models(path, os.path.basename(folder)))

cluster_of = read_clusters()
numbers = sorted(set(cluster_of.values()))

for number in numbers:
    models = []
    for model in every:
        if cluster_of.get(model["name"]) == number:
            models.append(model)
    print("cluster %d, %d models" % (number, len(models)))
    footprint = common(models, "PtkA")
    print("  PtkA in half or more: %s" % sorted(footprint))
    print("  DefA in half or more: %s" % sorted(common(models, "DefA")))
    for site in ["ATP_POCKET", "SUBSTRATE_SITE", "ACTIVATOR_SITE"]:
        shared = sorted(footprint & read_site(site))
        print("  of those, %-15s %d  %s" % (site, len(shared), shared))

print("")
for method in ["HDOCK", "ClusPro", "HADDOCK", "Boltz-2", "AlphaFold 3"]:
    models = []
    for model in every:
        if method_of(model["name"].split("/")[0]) == method:
            models.append(model)
    if not models:
        continue
    print("%s, %d models" % (method, len(models)))
    for protein in ["PtkA", "DefA"]:
        print("  %s in half or more: %s" % (protein, sorted(common(models, protein))))
