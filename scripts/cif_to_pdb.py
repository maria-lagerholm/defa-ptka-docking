import glob
import sys

from Bio.PDB import MMCIFParser, PDBIO

folder = sys.argv[1]
for source in sorted(glob.glob(folder + "/*_model_*.cif")):
    structure = MMCIFParser(QUIET=True).get_structure("model", source)
    writer = PDBIO()
    writer.set_structure(structure)
    target = source.replace(".cif", ".pdb")
    writer.save(target)
    print("wrote", target)
