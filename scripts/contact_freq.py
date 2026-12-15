"""How often each residue of one chain touches the other chain.

`contact_freq.sh` of the folder `md` writes, for every tenth frame of a run,
the list of atoms of one chain that lie within 0.4 nm of the other chain.

  contact_atoms.dat       the PtkA atoms that touch DefA
  contact_atoms_defa.dat  the DefA atoms that touch PtkA

Both lists hold atom numbers of the protein only structure, where PtkA is
atoms 1 to 3577 and DefA atoms 3578 to 6082. `complex_frame0.pdb` reads an
atom number back to its residue. A residue counts as touching in a frame when
at least one of its atoms is in the list. The frequency is the share of frames
in which it touches, so 1.00 means every frame.

Use: python3 contact_freq.py PDB CHAIN FOLDER [FOLDER ...]
     CHAIN is ptka or defa.
"""
import os
import sys

PTKA_LAST_ATOM = 3577
SHOWN = 25
OFTEN = 0.5


def read_residues(path):
    residue_of = {}
    name_of = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        atom = int(line[6:11])
        number = int(line[22:26])
        if atom > PTKA_LAST_ATOM:
            number = number + 1000
        residue_of[atom] = number
        name_of[number] = line[17:20].strip()
    return residue_of, name_of


def read_frequency(path, residue_of):
    frames = 0
    seen = {}
    for line in open(path):
        if line.startswith(("#", "@")):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        frames = frames + 1
        here = set()
        for text in parts[2:]:
            atom = int(text)
            if atom in residue_of:
                here.add(residue_of[atom])
        for number in here:
            seen[number] = seen.get(number, 0) + 1
    out = {}
    for number in seen:
        out[number] = seen[number] / frames
    return out, frames


def main():
    pdb = sys.argv[1]
    chain = sys.argv[2]
    folders = sys.argv[3:]
    if chain == "ptka":
        table = "contact_atoms.dat"
        shift = 0
    else:
        table = "contact_atoms_defa.dat"
        shift = 1000

    residue_of, name_of = read_residues(pdb)
    frequency = {}
    for folder in folders:
        frequency[folder], frames = read_frequency(folder + "/" + table, residue_of)

    every = set()
    for folder in folders:
        for number in frequency[folder]:
            every.add(number)

    def total(number):
        out = 0.0
        for folder in folders:
            out = out + frequency[folder].get(number, 0.0)
        return out

    order = sorted(every, key=total, reverse=True)

    names = []
    for folder in folders:
        names.append(os.path.basename(folder))
    print("%-10s" % "residue", end="")
    for name in names:
        print(" %14s" % name, end="")
    print("   runs touched more than %.0f per cent of frames" % (OFTEN * 100))

    for number in order[:SHOWN]:
        label = "%s%d" % (name_of[number], number - shift)
        print("%-10s" % label, end="")
        often = 0
        for folder in folders:
            value = frequency[folder].get(number, 0.0)
            print(" %14.2f" % value, end="")
            if value > OFTEN:
                often = often + 1
        print("   %d of %d" % (often, len(folders)))

    print()
    print("%d frames per run, %d residues touch at all" % (frames, len(every)))


if __name__ == "__main__":
    main()
