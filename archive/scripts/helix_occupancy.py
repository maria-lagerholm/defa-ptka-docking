"""How often the inhibitory helix of DefA touches a surface of PtkA.

Shi et al. 2024, doi 10.1073/pnas.2321890121, place inhibition in DefA 156 to
160 and propose that this helix blocks the ATP site of PtkA. A complex that
explains inhibition must hold the helix on that surface, or on the activator
site whose occupation would keep TkmA away.

The input is a multi model PDB written from a simulation, PtkA first and DefA
second, hydrogens included or not. For each frame the shortest heavy atom
distance is taken from DefA 156 to 160 to each site of ptka_sites.txt. A frame
counts as touching when that distance is 4 A or less. It counts as a salt
bridge when a charged nitrogen and a charged oxygen are 4 A or less apart.

Use: python3 helix_occupancy.py FRAMES.pdb [FRAMES.pdb ...]
"""
import math
import os
import sys

SITES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "..", "structures", "ptka", "ptka_sites.txt")
CUTOFF = 4.0
HELIX_FIRST = 156
HELIX_LAST = 160
POSITIVE = {("LYS", "NZ"), ("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE")}
NEGATIVE = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
TERMINAL = {"OT1", "OT2", "OXT"}


def read_sites():
    sites = {}
    for line in open(SITES_FILE):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        sites[parts[0]] = set(int(v) for v in parts[1:])
    return sites


def read_frames(path):
    frames = []
    current = []
    for line in open(path):
        if line.startswith("ATOM"):
            current.append(line)
        elif line.startswith("ENDMDL"):
            frames.append(current)
            current = []
    if current:
        frames.append(current)
    return frames


def split_chains(frame):
    ptka = []
    defa = []
    previous = None
    second = False
    for line in frame:
        number = int(line[22:26])
        if previous is not None and number < previous:
            second = True
        previous = number
        name = line[12:16].strip()
        if name.startswith("H") or line[76:78].strip() == "H":
            continue
        atom = (number, name, line[17:20].strip(),
                float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if second:
            defa.append(atom)
        else:
            ptka.append(atom)
    return ptka, defa


def is_positive(atom):
    return (atom[2], atom[1]) in POSITIVE


def is_negative(atom):
    return (atom[2], atom[1]) in NEGATIVE or atom[1] in TERMINAL


def distance(one, two):
    dx = one[3] - two[3]
    dy = one[4] - two[4]
    dz = one[5] - two[5]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def measure(frames, site):
    touching = 0
    bridging = 0
    shortest = []
    for frame in frames:
        ptka, defa = split_chains(frame)
        surface = [a for a in ptka if a[0] in site]
        helix = [a for a in defa if HELIX_FIRST <= a[0] <= HELIX_LAST]
        best = 1e9
        bridge = False
        for one in surface:
            for two in helix:
                value = distance(one, two)
                if value < best:
                    best = value
                if value > CUTOFF:
                    continue
                if is_positive(one) and is_negative(two):
                    bridge = True
                if is_negative(one) and is_positive(two):
                    bridge = True
        shortest.append(best)
        if best <= CUTOFF:
            touching += 1
        if bridge:
            bridging += 1
    shortest.sort()
    count = len(frames)
    return count, touching / count, bridging / count, shortest[count // 2]


sites = read_sites()
print("run\tsite\tframes\ttouching\tsalt_bridge\tmedian_A")
for path in sys.argv[1:]:
    frames = read_frames(path)
    if not frames:
        continue
    name = os.path.basename(path).split(".")[0]
    for label in ("ATP_POCKET", "ACTIVATOR_SITE"):
        count, touching, bridging, median = measure(frames, sites[label])
        print("%s\t%s\t%d\t%.2f\t%.2f\t%.2f"
              % (name, label, count, touching, bridging, median))
