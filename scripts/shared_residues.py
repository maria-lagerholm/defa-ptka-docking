# Which residues the activator site models of each method hold in common.
import glob
import os
import sys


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


def read_models(path):
    models = []
    activator = False
    for line in open(path):
        if line.startswith("=="):
            activator = line.split("->")[1].strip().startswith("activator site")
            current = {}
        text = line.strip()
        if text.startswith("DefA interface:"):
            current["DefA"] = set(int(x) for x in text.split(":")[1].replace(",", " ").split())
        if text.startswith("PtkA interface:"):
            current["PtkA"] = set(int(x) for x in text.split(":")[1].replace(",", " ").split())
            if activator:
                models.append(current)
    return models


models_of = {}
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    job = os.path.basename(folder)
    if "dcter" in job or "mini" in job:
        continue
    models_of.setdefault(method_of(job), []).extend(read_models(path))

often = {}
for method in ["HDOCK", "ClusPro", "HADDOCK", "Boltz-2"]:
    models = models_of[method]
    for protein in ["PtkA", "DefA"]:
        counts = {}
        for model in models:
            for residue in model[protein]:
                counts[residue] = counts.get(residue, 0) + 1
        common = set()
        for residue in counts:
            if counts[residue] >= 0.5 * len(models):
                common.add(residue)
        often.setdefault(protein, []).append(common)
        print(method, len(models), "models,", protein, "in half or more:", sorted(common))

for protein in ["PtkA", "DefA"]:
    sets = often[protein]
    in_all = sets[0] & sets[1] & sets[2] & sets[3]
    in_three = set()
    for residue in sets[0] | sets[1] | sets[2] | sets[3]:
        count = 0
        for one in sets:
            if residue in one:
                count = count + 1
        if count >= 3:
            in_three.add(residue)
    print(protein, "in all four methods:", sorted(in_all))
    print(protein, "in three of four:", sorted(in_three))
