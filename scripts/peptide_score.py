"""Compare the PtkA to peptide interface score of two co-folded peptides.

Boltz-2 diffusion samples from one seed share a trunk and are not
independent, so the test is run on one number per seed, the median over that
seed's five models, by an exact two sided permutation test.

Use: python3 peptide_score.py SYSTEM_A SYSTEM_B PAIR_INDEX
"""
import glob
import itertools
import json
import statistics
import sys

ROOT = "results/pep"


def seed_medians(system, index):
    out = []
    for folder in sorted(glob.glob("%s/%s/s*" % (ROOT, system))):
        values = []
        for path in sorted(glob.glob(folder + "/confidence_*.json")):
            data = json.load(open(path))
            values.append(data["pair_chains_iptm"]["0"][index])
        if values:
            out.append(statistics.median(values))
    return out


def permutation(first, second):
    pool = first + second
    n = len(first)
    observed = statistics.mean(first) - statistics.mean(second)
    hits = 0
    total = 0
    for pick in itertools.combinations(range(len(pool)), n):
        left = [pool[i] for i in pick]
        right = [pool[i] for i in range(len(pool)) if i not in pick]
        total += 1
        if abs(statistics.mean(left) - statistics.mean(right)) \
                >= abs(observed) - 1e-12:
            hits += 1
    return observed, hits / total


def main(first, second, index):
    a = seed_medians(first, index)
    b = seed_medians(second, index)
    print(first, "seeds", len(a), [round(x, 3) for x in a])
    print(second, "seeds", len(b), [round(x, 3) for x in b])
    diff, p = permutation(a, b)
    print("difference of means %.3f" % diff)
    print("exact two sided permutation p %.5f" % p)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
