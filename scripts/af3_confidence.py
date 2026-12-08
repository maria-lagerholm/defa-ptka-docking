"""Read the confidence that AlphaFold 3 wrote beside its own models.

Each model comes with a summary_confidences JSON. The field chain_pair_iptm
holds one value for every pair of chains. Chain 0 is PtkA and chain 1 is DefA,
so chain_pair_iptm[0][1] is the confidence in the placement of DefA on PtkA.
The field iptm covers the whole complex, ADP and Mg included.

Use: python3 af3_confidence.py
"""
import glob
import json
import os

print("%-24s %6s %22s %22s" % ("folder", "models", "PtkA-DefA ipTM", "whole complex ipTM"))
for folder in sorted(glob.glob("results/af3_*")):
    pair = []
    whole = []
    for path in sorted(glob.glob(folder + "/*summary_confidences_*.json")):
        data = json.load(open(path))
        pair.append(data["chain_pair_iptm"][0][1])
        whole.append(data["iptm"])
    if not pair:
        raise RuntimeError("no confidence files in " + folder)
    print("%-24s %6d %12.2f to %.2f %12.2f to %.2f" % (
        os.path.basename(folder), len(pair), min(pair), max(pair), min(whole), max(whole)))
