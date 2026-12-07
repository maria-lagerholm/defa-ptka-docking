import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "structures")
VARIANTS = [["dcter", 1, 155], ["mini", 59, 155]]
SOURCES = [["ocs90", "ocs90/defa_ocs90_cluster1_dock_cys90.pdb"], ["orig", "af_control/defa_AF_chainB.pdb"]]

for model, source in SOURCES:
    for name, first, last in VARIANTS:
        kept = []
        residues = set()
        for line in open(os.path.join(HERE, source)):
            if line.startswith("ATOM"):
                number = int(line[22:26])
                if number < first or number > last:
                    continue
                residues.add(number)
            kept.append(line)
        target = os.path.join(HERE, "paper_variants", "defa_%s_%s.pdb" % (model, name))
        os.makedirs(os.path.dirname(target), exist_ok=True)
        open(target, "w").writelines(kept)
        print(os.path.basename(target), len(residues), "residues", first, "to", last)
