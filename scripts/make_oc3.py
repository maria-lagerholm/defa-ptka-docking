"""Build a residue OC3, a copy of OCS that keeps all three sulfonate oxygens.

Boltz-2 drops every atom marked as a leaving atom when it builds a modified
residue into a chain. In the dictionary entry of OCS, OD2 and its hydrogen
carry that mark, so a chain built from OCS comes back one oxygen short.

This script reads the dictionary entry of OCS from the Boltz cache, clears the
mark on OD2, and writes the result as a new entry OC3 in the same folder.
The entry of OCS is left as it is.

Use: python3 make_oc3.py CACHE_DIR
"""
import pickle
import sys

from rdkit import Chem

Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

cache = sys.argv[1]
source = cache + "/mols/OCS.pkl"
target = cache + "/mols/OC3.pkl"

mol = pickle.load(open(source, "rb"))

print("atoms of OCS in the dictionary")
for atom in mol.GetAtoms():
    print("  %-4s %-2s leaving_atom %s" % (atom.GetProp("name"),
                                           atom.GetSymbol(),
                                           atom.GetProp("leaving_atom")))

found = 0
for atom in mol.GetAtoms():
    if atom.GetProp("name") == "OD2":
        atom.SetProp("leaving_atom", "0")
        found = found + 1

if found != 1:
    raise RuntimeError("expected one atom named OD2, found " + str(found))

pickle.dump(mol, open(target, "wb"))

print("")
print("atoms of OC3 that survive when the residue joins a chain")
for atom in mol.GetAtoms():
    if atom.GetSymbol() == "H":
        continue
    if int(atom.GetProp("leaving_atom")):
        continue
    print("  " + atom.GetProp("name"))
print("")
print("written:", target)
