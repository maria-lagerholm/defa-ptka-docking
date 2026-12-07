"""Make server-ready copies of the DefA cluster centres for ClusPro and HDOCK.

GROMACS writes the cluster centres with CHARMM names that the docking servers do not
know: histidine is HISE / HISD / HISH (four letters), isoleucine CD1 is called CD, the
two C terminal oxygens are OT1 and OT2, hydrogens are present and the element column
is empty. A server that meets an unknown residue name drops the residue or rejects the
file, and His132 and His136 are in the face of DefA that the models put against PtkA.

For each  <model>/defa_<model>_clusterN.pdb  this writes
  <model>/defa_<model>_clusterN_dock.pdb     heavy atoms only, standard PDB names, chain B
and for ocs90 also
  ocs90/defa_ocs90_clusterN_dock_cys90.pdb   the same with the three sulfonate oxygens
                                             removed and residue 90 named CYS. A fallback
                                             for a server that drops the residue OCS.

The coordinates are not changed. Use: python3 prepare_for_servers.py [FOLDER]
FOLDER holds the model folders; it defaults to structures beside this script.
"""
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HERE = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "structures")
MODELS = ["ocs90", "cys90", "hie136"]
HIS = {"HISE", "HISD", "HISH", "HSE", "HSD", "HSP"}


def convert(src, dst, cys90=False):
    out, serial = [], 0
    for l in open(src):
        if not l.startswith("ATOM"):
            continue
        name = l[12:16].strip()
        res = l[17:21].strip()
        resnum = int(l[22:26])
        if name[0] == "H" or (name[0].isdigit() and name[1] == "H"):
            continue                                   # hydrogens
        if res in HIS:
            res = "HIS"
        if res == "ILE" and name == "CD":
            name = "CD1"
        if name == "OT1":
            name = "O"
        if name == "OT2":
            name = "OXT"
        if res == "OCS" and cys90:
            if name in ("OD1", "OD2", "OD3"):
                continue
            res = "CYS"
        if len(res) != 3:
            raise SystemExit("unexpected residue name %r in %s" % (res, src))
        serial += 1
        element = name[0]
        out.append("ATOM  %5d %-4s %3s B%4d    %s  1.00  0.00          %2s\n"
                   % (serial, (" " + name) if len(name) < 4 else name, res, resnum,
                      l[30:54], element))
    out.append("TER\nEND\n")
    open(dst, "w").writelines(out)
    residues = len({int(x[22:26]) for x in out if x.startswith("ATOM")})
    print("%-52s %4d atoms  %3d residues" % (os.path.relpath(dst, HERE), serial, residues))


for m in MODELS:
    for n in (1, 2, 3):
        src = os.path.join(HERE, m, "defa_%s_cluster%d.pdb" % (m, n))
        if not os.path.exists(src):
            continue
        convert(src, src.replace(".pdb", "_dock.pdb"))
        if m == "ocs90":
            convert(src, src.replace(".pdb", "_dock_cys90.pdb"), cys90=True)
