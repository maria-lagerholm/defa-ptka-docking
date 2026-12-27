import sys

KEEP = ("ATOM",)


def read(path):
    columns = {}
    rows = []
    for line in open(path):
        text = line.strip()
        if text.startswith("_atom_site."):
            columns[text.split(".")[1]] = len(columns)
            continue
        if not columns or not text.startswith(KEEP):
            continue
        field = text.split()
        rows.append({
            "chain": field[columns["auth_asym_id"]],
            "resi": int(field[columns["auth_seq_id"]]),
            "resn": field[columns["auth_comp_id"]],
            "name": field[columns["auth_atom_id"]].strip('"'),
            "x": float(field[columns["Cartn_x"]]),
            "y": float(field[columns["Cartn_y"]]),
            "z": float(field[columns["Cartn_z"]]),
        })
    return rows


def letter(chain, order):
    if chain not in order:
        order[chain] = chr(ord("A") + len(order))
    return order[chain]


def write(rows, path):
    order = {}
    out = open(path, "w")
    count = 0
    for row in rows:
        count += 1
        out.write("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
                  % (count, row["name"][:4], row["resn"][:3],
                     letter(row["chain"], order), row["resi"],
                     row["x"], row["y"], row["z"]))
    out.write("END\n")
    out.close()
    return order


if __name__ == "__main__":
    rows = read(sys.argv[1])
    order = write(rows, sys.argv[2])
    print("chains", order, "atoms", len(rows))
