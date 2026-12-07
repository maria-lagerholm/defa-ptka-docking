import glob
import os
import sys

CUT = 4.0
PAIRS = [[152, 88], [152, 91], [150, 19], [150, 94], [95, 95]]


def read(path):
    ptka = []
    defa = []
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        chain = line[21]
        number = int(line[22:26])
        point = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if chain == "A":
            ptka.append([number, point])
        if chain == "B":
            defa.append([number, point])
    return ptka, defa


def close(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 < CUT * CUT


for folder in sorted(glob.glob("results/*/")) + sorted(glob.glob("results/boltz/*/")):
    paths = sorted(glob.glob(folder + "*.pdb"))
    if not paths:
        continue
    name = folder.replace("results/", "").rstrip("/")
    sequence_based = name.startswith("af3_") or name.startswith("boltz/")
    shift = 4 if ("noends" in name and sequence_based) else 0
    hits = [0] * len(PAIRS)
    any_hit = 0
    for path in paths:
        ptka, defa = read(path)
        found = [False] * len(PAIRS)
        for i in range(len(PAIRS)):
            want_defa, want_ptka = PAIRS[i]
            for number_d, point_d in defa:
                if number_d + shift != want_defa:
                    continue
                for number_p, point_p in ptka:
                    if number_p == want_ptka and close(point_d, point_p):
                        found[i] = True
                        break
                if found[i]:
                    break
        for i in range(len(PAIRS)):
            if found[i]:
                hits[i] = hits[i] + 1
        if True in found:
            any_hit = any_hit + 1
    print("%-32s %2d models  any %2d  E152-T88 %d  E152-T91 %d  Y150-T19 %d  Y150-F94 %d" % (name, len(paths), any_hit, hits[0], hits[1], hits[2], hits[3]))
