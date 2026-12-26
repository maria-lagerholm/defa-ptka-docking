import sys

LAST_ORDERED = 216
LIGAND_CHAINS = {"C": ("ADP", 1), "D": ("MG", 2)}


def keep(line, with_ligands):
    if not line.startswith(("ATOM", "HETATM")):
        return None
    chain = line[21]
    resi = int(line[22:26])
    if chain == "A":
        if resi > LAST_ORDERED:
            return None
        return "ATOM  " + line[6:]
    if not with_ligands or chain not in LIGAND_CHAINS:
        return None
    name, number = LIGAND_CHAINS[chain]
    body = line[20:22]
    return ("HETATM" + line[6:17] + f"{name:>3s}" + body +
            f"{number:>4d}" + line[26:])


def write(source, target, with_ligands):
    out = []
    for line in open(source):
        kept = keep(line, with_ligands)
        if kept is not None:
            out.append(kept)
    out.append("END\n")
    open(target, "w").writelines(out)
    return len(out) - 1


def main():
    source, holo, apo = sys.argv[1:4]
    print(holo, write(source, holo, True), "atoms")
    print(apo, write(source, apo, False), "atoms")


if __name__ == "__main__":
    main()
