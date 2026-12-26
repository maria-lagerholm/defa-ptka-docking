Files to upload to the two web servers, and what to ask for.

ptka_holo.pdb        receptor, PtkA 1 to 216 chain A with ADP residue 300 and
                     Mg residue 301 in the same chain
ptka_holo_nolig.pdb  the same coordinates with ADP and Mg removed
ptka_old.pdb         the archived transplanted receptor, residues 14 to 216, the
                     same 1542 atoms, kept so the receptor is the only variable
defa_AF.pdb          ligand, DefA chain B, AlphaFold model of UniProt P94462

ClusPro, https://cluspro.bu.edu, Kozakov et al. Nat Protoc 2017, 12:255.
  Submit ptka_holo_nolig.pdb as receptor and defa_AF.pdb as ligand, balanced
  coefficients, no attraction or repulsion set, no masking.
  Submit ptka_old.pdb the same way as the matched control.
  ClusPro removes hetero atoms, which is why the ligand free receptor is the
  one submitted. Record the job number and the date.

HDOCK, http://hdock.phys.hust.edu.cn, Yan et al. Nat Protoc 2020, 15:1829.
  Submit ptka_holo.pdb as receptor and defa_AF.pdb as ligand, no binding site
  given, template free.
  Submit ptka_old.pdb the same way as the matched control.
  Record the job id and the date, because neither server versions its releases.

Both servers return 10 models. Score them with
  python3 scripts/contacts.py MODEL.pdb
  PYTHONPATH=scripts python3 scripts/activator_fit.py "MODEL*.pdb"
