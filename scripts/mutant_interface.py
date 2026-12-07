# Count the models in which Asn95, Tyr150 or Glu152 of DefA lies in the interface.
import os
import sys

MUTANTS = [95, 150, 152]

total = {"activator": [0, 0], "other": [0, 0]}
print("folder, models on the activator site (with a mutant residue), other models (with a mutant residue)")
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    counts = {"activator": [0, 0], "other": [0, 0]}
    site = "other"
    for line in open(path):
        if line.startswith("=="):
            site = "other"
            if line.split("->")[1].strip().startswith("activator site"):
                site = "activator"
        if line.strip().startswith("DefA interface:"):
            residues = line.split(":")[1].replace(",", " ").split()
            found = False
            for number in MUTANTS:
                if str(number) in residues:
                    found = True
            counts[site][0] = counts[site][0] + 1
            if found:
                counts[site][1] = counts[site][1] + 1
    for site in ["activator", "other"]:
        total[site][0] = total[site][0] + counts[site][0]
        total[site][1] = total[site][1] + counts[site][1]
    print("%s, %d (%d), %d (%d)" % (os.path.basename(folder), counts["activator"][0], counts["activator"][1], counts["other"][0], counts["other"][1]))
print("all folders, %d (%d), %d (%d)" % (total["activator"][0], total["activator"][1], total["other"][0], total["other"][1]))
