import os
import sys

LAST_DISPENSABLE = 58
LIMIT = 0.5

total = [0, 0, 0, 0]
print("folder, models, models kept, kept on the activator site, removed on the activator site")
for folder in sys.argv[1:]:
    path = os.path.join(folder, "contacts.txt")
    if not os.path.exists(path):
        continue
    counts = [0, 0, 0, 0]
    activator = False
    for line in open(path):
        if line.startswith("=="):
            activator = line.split("->")[1].strip().startswith("activator site")
        if line.strip().startswith("DefA interface:"):
            residues = line.split(":")[1].replace(",", " ").split()
            low = 0
            for residue in residues:
                if int(residue) <= LAST_DISPENSABLE:
                    low = low + 1
            counts[0] = counts[0] + 1
            if low < LIMIT * len(residues):
                counts[1] = counts[1] + 1
                if activator:
                    counts[2] = counts[2] + 1
            elif activator:
                counts[3] = counts[3] + 1
    for i in range(4):
        total[i] = total[i] + counts[i]
    print("%s, %d, %d, %d, %d" % (os.path.basename(folder), counts[0], counts[1], counts[2], counts[3]))
print("all folders, %d, %d, %d, %d" % (total[0], total[1], total[2], total[3]))
