import os

from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, "..", "structures", "cys90p", "defa_cys90p_cluster1_dock.pdb")
BACKBONE = ["N", "CA", "C", "O", "OXT"]

model = PDBParser(QUIET=True).get_structure("defa", SOURCE)[0]
ShrakeRupley().compute(model, level="A")

for number in [90, 160]:
    residue = model["B"][number]
    whole = 0.0
    side_chain = 0.0
    for atom in residue:
        whole = whole + atom.sasa
        if atom.get_id() not in BACKBONE:
            side_chain = side_chain + atom.sasa
    print(residue.get_resname(), number, "whole residue", round(whole, 1), "side chain", round(side_chain, 1))
