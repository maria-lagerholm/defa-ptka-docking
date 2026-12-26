import sys
import glob
import math

import kabsch
from active_site import read_model

CORE = set(range(20, 216))


def alpha(path):
    return {a["resi"]: a["xyz"] for a in read_model(path)
            if a["chain"] == "A" and a["name"] == "CA"}


def main():
    paths = []
    for pattern in sys.argv[1:]:
        paths.extend(sorted(glob.glob(pattern)))
    models = [alpha(p) for p in paths]
    reference = models[0]
    placed = []
    for model in models:
        shared = sorted(set(model) & set(reference) & CORE)
        rot, origin, target = kabsch.fit([model[k] for k in shared],
                                         [reference[k] for k in shared])
        placed.append({k: kabsch.place(v, rot, origin, target)
                       for k, v in model.items()})
    every = sorted(set.intersection(*[set(m) for m in placed]))
    print(f"models {len(placed)}")
    print("residue\tspread")
    for resi in every:
        points = [m[resi] for m in placed]
        middle = [sum(p[i] for p in points) / len(points) for i in range(3)]
        spread = math.sqrt(sum(math.dist(p, middle) ** 2
                               for p in points) / len(points))
        print(f"{resi}\t{spread:.2f}")


if __name__ == "__main__":
    main()
