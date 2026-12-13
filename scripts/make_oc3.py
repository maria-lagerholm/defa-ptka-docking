"""Build a residue OC3, the sulfonate of the simulation, for Boltz-2.

Two things are wrong with the dictionary entry of OCS for this purpose.

Boltz-2 drops every atom marked as a leaving atom when it builds a modified
residue into a chain. In the entry of OCS, OD2 and its hydrogen carry that
mark, so a chain built from OCS comes back one oxygen short.

The entry is also the neutral acid, with a hydrogen on OD2 and a formal
charge of zero. The simulation uses the sulfonate, which has no such hydrogen
and carries one negative charge. Boltz-2 reads the formal charge of every
atom, so the two are not the same input.

This script reads the entry of OCS from the Boltz cache, clears the leaving
mark on OD2, gives OD2 the charge minus one and no hydrogen, and writes the
result as a new entry OC3 in the same folder. The entry of OCS is left as it
is.

Use: python3 make_oc3.py CACHE_DIR
"""
import os
import pickle
import sys
from pathlib import Path

from rdkit import Chem

Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

cache = sys.argv[1]
source = cache + "/mols/OCS.pkl"
target = cache + "/mols/OC3.pkl"

if not os.path.exists(source):
    print("the dictionary is not in the cache yet, downloading it")
    from boltz.main import download_boltz2
    Path(cache).mkdir(parents=True, exist_ok=True)
    download_boltz2(Path(cache))
    if not os.path.exists(source):
        raise RuntimeError("the download left no file at " + source)

mol = pickle.load(open(source, "rb"))

print("atoms of OCS in the dictionary")
for atom in mol.GetAtoms():
    print("  %-4s %-2s leaving_atom %s" % (atom.GetProp("name"),
                                           atom.GetSymbol(),
                                           atom.GetProp("leaving_atom")))

editable = Chem.RWMol(mol)

drop = []
for atom in editable.GetAtoms():
    if atom.GetProp("name") == "HD2":
        drop.append(atom.GetIdx())
for index in sorted(drop, reverse=True):
    editable.RemoveAtom(index)

found = 0
for atom in editable.GetAtoms():
    if atom.GetProp("name") == "OD2":
        atom.SetProp("leaving_atom", "0")
        atom.SetFormalCharge(-1)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        found = found + 1

if found != 1:
    raise RuntimeError("expected one atom named OD2, found " + str(found))

mol = editable.GetMol()
Chem.SanitizeMol(mol)

charge = 0
for atom in mol.GetAtoms():
    if int(atom.GetProp("leaving_atom")):
        continue
    charge = charge + atom.GetFormalCharge()
print("")
print("formal charge of the residue in a chain:", charge)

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
