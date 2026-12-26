PtkA receptor files for docking DefA.

ptka_holo.pdb        The current receptor. PtkA residues 1 to 216, chain A, with
                     ADP as chain C and Mg as chain D. Built by Boltz-2 cofolding
                     of full length PtkA (UniProt P96716) with the TkmA activator
                     segment (UniProt P96715 residues 220 to 248), ADP and Mg,
                     seed 1, five diffusion samples, ten recycling steps,
                     use_potentials on. Model 4 of five. The TkmA chain was deleted
                     after folding and residues 217 to 237 were cut, their pLDDT
                     being 48.2 and below while residue 216 scores 65.2.
ptka_holo_nolig.pdb  The same coordinates with ADP and Mg removed. Use this where
                     a server strips hetero atoms, so that every method sees one
                     receptor.
ptka_sites.txt       The three surfaces of PtkA, with their provenance.
reference/           PDB 2VED, plus the neighbouring subunit's Tyr tail (chain E)
                     and the activator domain (chain T) placed in the PtkA frame,
                     and the scripts that produced them.

Why this receptor and not a transplant. See archive/NOTE.md. The acceptance test
is in scripts/active_site.py and scripts/adenine_fit.py, and both are anchored on
PDB 3BFV, the 1.80 A phosphorylated monomeric wild type CapAB with ADP and Mg
(Olivares-Illana et al., PLoS Biol 2008, 6:e143).

Measured for ptka_holo.pdb against 3BFV, in A.
  Mg to Ser60 OG          2.07   3BFV 2.18
  Mg to ADP O3B           2.03   3BFV 2.13
  Mg to Lys59 NZ          4.59   3BFV 5.03
  Lys59 NZ to ADP O2B     2.97   3BFV 2.69
  Lys59 NZ to Asp161 OD1  5.97   3BFV 6.42
  Lys59 NZ to Thr162 O    4.35   3BFV 4.65
  adenine heavy atom RMSD 0.51, ribose 0.66, after fitting the Walker A and
  Walker B backbone, 76 atoms at 0.30 A.

One correction to the archived README. It said the nucleotide free AlphaFold model
is the receptor Shi et al. 2024 used. Their Figure 4 includes ADP and Mg and
describes predicted DefA contacts with ADP, so that statement needs the
qualification that their figure is not nucleotide free.
