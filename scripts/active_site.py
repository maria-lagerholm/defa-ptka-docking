import sys
import math
import json

REFERENCE = {
    "mg_ser_og": 2.18,
    "mg_lys_nz": 5.03,
    "lys_nz_adp_o2b": 2.69,
    "lys_nz_asp_od1": 6.42,
    "lys_nz_thr_o": 4.65,
    "mg_ligands": 6,
}

PTKA = {"lys": 59, "ser": 60, "asp": 161, "thr": 162}
CAPB = {"lys": 1055, "ser": 1056, "asp": 1157, "thr": 1158}


def read_pdb(path):
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atoms.append({
            "chain": line[21],
            "resi": int(line[22:26]),
            "resn": line[17:20].strip(),
            "name": line[12:16].strip(),
            "xyz": (float(line[30:38]), float(line[38:46]),
                    float(line[46:54])),
        })
    return atoms


def read_cif(path):
    columns = {}
    atoms = []
    for line in open(path):
        text = line.strip()
        if text.startswith("_atom_site."):
            columns[text.split(".")[1]] = len(columns)
            continue
        if not columns:
            continue
        if not text.startswith(("ATOM", "HETATM")):
            continue
        field = text.split()
        seq = field[columns["label_seq_id"]]
        atoms.append({
            "chain": field[columns["label_asym_id"]],
            "resi": int(seq) if seq.isdigit() else 0,
            "resn": field[columns["label_comp_id"]],
            "name": field[columns["label_atom_id"]].strip('"'),
            "xyz": (float(field[columns["Cartn_x"]]),
                    float(field[columns["Cartn_y"]]),
                    float(field[columns["Cartn_z"]])),
        })
    return atoms


def read_model(path):
    if path.endswith(".cif"):
        return read_cif(path)
    return read_pdb(path)


def pick(atoms, resi, name):
    for atom in atoms:
        if atom["resi"] == resi and atom["name"] == name:
            return atom
    return None


LIGAND_NAMES = {"ADP", "MG", "MG2", "LIG"}


def pick_het(atoms, resn, name):
    for atom in atoms:
        if atom["resn"] not in LIGAND_NAMES:
            continue
        if atom["name"] == name:
            return atom
    return None


def gap(first, second):
    if first is None or second is None:
        return None
    return math.dist(first["xyz"], second["xyz"])


def coordination(atoms, metal, cutoff=2.6):
    shell = []
    for atom in atoms:
        if atom is metal or atom["name"][0] not in "ON":
            continue
        far = math.dist(metal["xyz"], atom["xyz"])
        if far <= cutoff:
            shell.append((round(far, 2), atom["resn"], atom["name"]))
    return sorted(shell)


def nearest(point, others):
    found = [gap(point, other) for other in others]
    found = [x for x in found if x is not None]
    if not found:
        return None
    return min(found)


def measure(path, numbering):
    atoms = read_model(path)
    metal = pick_het(atoms, "MG", "MG")
    if metal is None:
        metal = pick_het(atoms, "MG2", "MG+2")
    if metal is None:
        return None
    lys = pick(atoms, numbering["lys"], "NZ")
    ser = pick(atoms, numbering["ser"], "OG")
    asp = pick(atoms, numbering["asp"], "OD1")
    thr = pick(atoms, numbering["thr"], "O")
    beta = []
    for name in ("O1B", "O2B", "O3B"):
        found = pick_het(atoms, "ADP", name)
        if found is not None:
            beta.append(found)
    shell = coordination(atoms, metal)
    return {
        "mg_ser_og": gap(metal, ser),
        "mg_lys_nz": gap(metal, lys),
        "mg_adp_o3b": nearest(metal, beta),
        "lys_nz_adp_o2b": nearest(lys, beta),
        "lys_nz_asp_od1": gap(lys, asp),
        "lys_nz_thr_o": gap(lys, thr),
        "mg_ligands": len(shell),
        "shell": shell,
    }


def passes(result):
    if result is None:
        return False
    for key in ["mg_ser_og", "mg_adp_o3b", "mg_lys_nz",
                "lys_nz_adp_o2b", "lys_nz_asp_od1", "lys_nz_thr_o"]:
        if result[key] is None:
            return False
    checks = [
        1.95 <= result["mg_ser_og"] <= 2.30,
        1.95 <= result["mg_adp_o3b"] <= 2.30,
        result["mg_lys_nz"] > 4.20,
        2.50 <= result["lys_nz_adp_o2b"] <= 3.20,
        result["lys_nz_asp_od1"] > 5.00,
        result["lys_nz_thr_o"] > 4.00,
    ]
    return all(checks)


def main():
    rows = []
    for path in sys.argv[1:]:
        numbering = CAPB if "3bfv" in path.lower() else PTKA
        result = measure(path, numbering)
        if result is None:
            continue
        result["model"] = path.split("/")[-1]
        result["pass"] = passes(result)
        rows.append(result)
    keys = ["model", "mg_ser_og", "mg_adp_o3b", "mg_lys_nz",
            "lys_nz_adp_o2b", "lys_nz_asp_od1", "lys_nz_thr_o",
            "mg_ligands", "pass"]
    print("\t".join(keys))
    for row in rows:
        cells = []
        for key in keys:
            value = row[key]
            if value is None:
                cells.append("-")
            elif isinstance(value, float):
                cells.append(f"{value:.2f}")
            else:
                cells.append(str(value))
        print("\t".join(cells))
    print(json.dumps(REFERENCE))


if __name__ == "__main__":
    main()
