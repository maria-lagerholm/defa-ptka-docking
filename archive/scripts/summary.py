"""Summarise the contacts.py output of one or more folders of docked models.

For each folder it prints one row: how many models were scored, how many put a
PtkA ATP pocket residue in the interface, whether the best ranked model does,
whether Lys59 is touched, and how many models put the DefA tail 156 to 160 in
the pocket. Lys59 and Thr88 are the two pocket residues that line the
nucleotide, so Lys59 marks a deep pose.

The models are ranked by the number in the file name, so model.000.00,
model_1 and *_model_0 are each read as the best of their folder.

The rows are recalculated from the model files every time. The stored
contacts.txt of a folder is not read here. The script stops on a folder
without model files, on a failure of contacts.py, and when the number of
scores does not match the number of model files, so a short table cannot be
mistaken for a complete one.

Use: python3 summary.py FOLDER [FOLDER ...]
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CONTACTS = os.path.join(HERE, "contacts.py")


def rank(path):
    numbers = re.findall(r"\d+", os.path.basename(path))
    out = []
    for n in numbers:
        out.append(int(n))
    return out


def models(folder):
    files = []
    for name in os.listdir(folder):
        if name.endswith(".pdb"):
            files.append(os.path.join(folder, name))
    files.sort(key=rank)
    return files


def score(folder):
    files = models(folder)
    if not files:
        raise RuntimeError(
            "no model files in " + folder +
            ". The AlphaFold 3 folders hold .cif files until Step 11b.4 converts them.")
    result = subprocess.run([sys.executable, CONTACTS] + files,
                            capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        raise RuntimeError("contacts.py failed on " + folder)
    blocks = []
    for block in result.stdout.split("\n== ")[1:]:
        pocket = []
        found = re.search(r"^  ATP pocket: +(.+)$", block, re.M)
        if found:
            for value in found.group(1).split(","):
                pocket.append(int(value))
        blocks.append({"pocket": pocket, "tail": "[TAIL IN POCKET]" in block})
    if len(blocks) != len(files):
        raise RuntimeError("%s: %d model files but %d scores" % (folder, len(files), len(blocks)))
    return blocks


def row(folder):
    blocks = score(folder)
    in_pocket = 0
    lys59 = 0
    tail = 0
    for block in blocks:
        if block["pocket"]:
            in_pocket = in_pocket + 1
        if 59 in block["pocket"]:
            lys59 = lys59 + 1
        if block["tail"]:
            tail = tail + 1
    best = "yes" if blocks[0]["pocket"] else "no"
    return "%-22s %7d %10d %8s %8d %8d" % (
        os.path.basename(folder.rstrip("/")), len(blocks), in_pocket, best, lys59, tail)


if __name__ == "__main__":
    print("%-22s %7s %10s %8s %8s %8s" % (
        "folder", "models", "in pocket", "best", "Lys59", "tail"))
    for folder in sys.argv[1:]:
        print(row(folder))
