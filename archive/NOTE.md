# Archived approach

Everything in this folder was produced with a PtkA receptor whose nucleotide site is wrong. It is kept for the record and is not part of the current work.

The receptor was the AlphaFold model AF-P96716-F1-model_v6 with ADP and Mg transplanted from PDB 2VED by superposition. In that file Mg lies 2.08 Å from Lys59 NZ and ADP O2' lies 1.99 Å from Asn14 ND2. Both are closer than any pair of non bonded heavy atoms can be.

The transplant is not at fault. Repeating it from the wild type donor PDB 3BFV reproduces the same contacts. The cause is Lys59. In the apo AlphaFold model its NZ is 3.34 Å from the Walker B aspartate Asp161 OD1 and 2.79 Å from the Thr162 backbone carbonyl, which is the nucleotide free arrangement seen in the apo CapB2 crystal PDB 4JMP at 2.76 and 2.95 Å. In the two holo crystals, PDB 3BFV and PDB 4JLV, that lysine lies 6.42 and 6.00 Å from the aspartate and holds an ADP beta phosphate oxygen at 2.69 and 2.83 Å. Dropping a nucleotide into the apo model without rebuilding Lys59 puts Mg where the lysine already is.

`README.md` in this folder is the write up of the archived work. `defa_ptka_docking.ipynb` is its notebook. `md` holds the molecular dynamics of the archived complexes.

Two results in it do not depend on the receptor and still stand. The five method comparison and the clustering by fraction of common contacts are described in `README.md`. Everything that depends on the nucleotide site does not stand, including every statement about DefA reaching the ATP pocket.
