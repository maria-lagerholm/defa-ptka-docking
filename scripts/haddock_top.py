import gzip
import os
import shutil
import sys

run = sys.argv[1]
target = os.path.join(run, "top")
os.makedirs(target, exist_ok=True)

rows = open(os.path.join(run, "5_clustfcc", "clustfcc.tsv")).read().splitlines()[1:11]
for i in range(len(rows)):
    name = rows[i].split()[1]
    source = os.path.join(run, "4_emref", name + ".gz")
    with gzip.open(source, "rb") as packed:
        with open(os.path.join(target, "model_%d.pdb" % (i + 1)), "wb") as plain:
            shutil.copyfileobj(packed, plain)
    print("model_%d.pdb" % (i + 1), "is", name, "score", rows[i].split()[2])
