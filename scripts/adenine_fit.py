import sys

import kabsch
from active_site import read_model

CORE_PTKA = list(range(53, 63)) + list(range(157, 166))
CORE_CAPB = list(range(1049, 1059)) + list(range(1153, 1162))

ADENINE = ["N1", "C2", "N3", "C4", "C5", "C6", "N6", "N7", "C8", "N9"]
RIBOSE = ["C1'", "C2'", "C3'", "C4'", "O4'", "O2'", "O3'"]

LIGAND_NAMES = {"ADP", "LIG"}


def backbone(atoms, residues, chain):
    found = {}
    for atom in atoms:
        if atom["chain"] != chain:
            continue
        if atom["resi"] in residues and atom["name"] in ("N", "CA", "C", "O"):
            found[(atom["resi"], atom["name"])] = atom["xyz"]
    return found


def ligand(atoms, names, chain=None):
    found = {}
    for atom in atoms:
        if chain is not None and atom["chain"] != chain:
            continue
        if atom["resn"] not in LIGAND_NAMES:
            continue
        if atom["name"] in names and atom["name"] not in found:
            found[atom["name"]] = atom["xyz"]
    return found


def pair(first, second):
    keys = sorted(set(first) & set(second))
    return [first[k] for k in keys], [second[k] for k in keys]


def compare(model_path, reference_path):
    model = read_model(model_path)
    reference = read_model(reference_path)
    mob, ref = pair(backbone(model, CORE_PTKA, "A"),
                    {(CORE_PTKA[CORE_CAPB.index(k[0])], k[1]): v
                     for k, v in backbone(reference, CORE_CAPB,
                                          "A").items()})
    if len(mob) < 20:
        return None
    rot, origin, target = kabsch.fit(mob, ref)
    core = kabsch.rmsd(mob, ref, rot, origin, target)
    result = {"core_atoms": len(mob), "core_rmsd": core}
    for label, names in (("adenine", ADENINE), ("ribose", RIBOSE)):
        a, b = pair(ligand(model, names),
                    ligand(reference, names, "A"))
        if not a:
            result[label] = None
            continue
        result[label] = kabsch.rmsd(a, b, rot, origin, target)
    return result


def main():
    reference = sys.argv[1]
    print("model\tcore_atoms\tcore_rmsd\tadenine_rmsd\tribose_rmsd")
    for path in sys.argv[2:]:
        result = compare(path, reference)
        if result is None:
            continue
        cells = [path.split("/")[-1], str(result["core_atoms"]),
                 f"{result['core_rmsd']:.2f}"]
        for label in ("adenine", "ribose"):
            value = result[label]
            cells.append("-" if value is None else f"{value:.2f}")
        print("\t".join(cells))


if __name__ == "__main__":
    main()
