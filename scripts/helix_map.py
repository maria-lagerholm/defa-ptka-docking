import json
import math

RECEPTOR = "structures/ptka/ptka_holo.pdb"
RING = "structures/ptka/reference/2ved_ring.pdb"
CMAP = "structures/ptka/reference/cmap.json"
SITE = [25, 28, 29, 32, 35, 185, 186, 187, 190, 191, 192, 199, 208,
        210, 211, 212, 213, 214, 215, 217, 225]
LOW = 4.8
HIGH = 6.8
CUT = 4.5


def alpha(path, chain):
    out = {}
    for line in open(path):
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        if line[12:16].strip() != "CA":
            continue
        out[int(line[22:26])] = (float(line[30:38]), float(line[38:46]),
                                 float(line[46:54]))
    return out


def helices(points):
    keys = sorted(points)
    flag = set()
    for k in keys:
        if k + 4 in points:
            if LOW <= math.dist(points[k], points[k + 4]) <= HIGH:
                for j in range(k, k + 5):
                    flag.add(j)
    runs = []
    start = None
    previous = None
    for k in keys:
        if k in flag:
            if start is None:
                start = k
            previous = k
        else:
            if start is not None and previous - start >= 5:
                runs.append((start, previous))
            start = None
    if start is not None and previous - start >= 5:
        runs.append((start, previous))
    return runs


def ring_interface():
    pairs = json.load(open(CMAP))
    forward = {}
    for capb, ptka in pairs.items():
        forward[int(capb) + 1000] = ptka
    rows = []
    for line in open(RING):
        if not line.startswith("ATOM"):
            continue
        rows.append((line[21], int(line[22:26]),
                     (float(line[30:38]), float(line[38:46]),
                      float(line[46:54]))))
    first = []
    rest = []
    for row in rows:
        if row[0] == "A" and row[1] > 1000:
            first.append(row)
        elif row[0] != "A":
            rest.append(row)
    found = set()
    for ra in first:
        for rb in rest:
            if math.dist(ra[2], rb[2]) <= CUT:
                if ra[1] in forward:
                    found.add(forward[ra[1]])
    return found


if __name__ == "__main__":
    ring = ring_interface()
    site = set(SITE)
    runs = helices(alpha(RECEPTOR, "A"))
    print("%-4s %-10s %5s %5s %s" % ("name", "residues", "ring", "tkma",
                                     "ring residues"))
    for index, (start, end) in enumerate(runs):
        span = set(range(start, end + 1))
        hits = sorted(span & ring)
        print("%-4s %-10s %5d %5d %s"
              % ("H%d" % (index + 1), "%d to %d" % (start, end),
                 len(hits), len(span & site), hits))
