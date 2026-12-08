"""Look for the four DefA to PtkA contacts that Shi et al. 2024 name.

They are Glu152 of DefA to Thr88 and to Thr91 of PtkA, and Tyr150 of DefA to
Thr19 and to Phe94 of PtkA. The atom selection matches contacts.py: every
heavy atom of ATOM and HETATM records, hydrogens left out, 4.0 A limit.

Use: python3 shi_pairs.py
"""
import glob
import os
import sys

CUT = 4.0
PAIRS = [[152, 88], [152, 91], [150, 19], [150, 94]]


def read(path):
    ptka = []
    defa = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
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
    hits = [0] * len(PAIRS)
    any_hit = 0
    for path in paths:
        ptka, defa = read(path)
        found = [False] * len(PAIRS)
        for i in range(len(PAIRS)):
            want_defa, want_ptka = PAIRS[i]
            for number_d, point_d in defa:
                if number_d != want_defa:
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
