PtkA receptor files for docking DefA.

ptka_holo.pdb        The current receptor. PtkA residues 14 to 216 in chain A,
                     with ADP as residue 300 and Mg as residue 301 in the same
                     chain, because HADDOCK3 counts a separate chain as a separate
                     molecule. Built by Boltz-2 cofolding of full length PtkA
                     (UniProt P96716) with the TkmA activator segment (UniProt
                     P96715 residues 220 to 248), ADP and Mg, seed 3, five
                     diffusion samples, ten recycling steps, use_potentials on.
                     Model 4 of five, one of the five models of fifteen in which
                     the activator peptide runs parallel to the crystallographic
                     reference. The TkmA chain was deleted after folding.
                     Residues 1 to 13 and 217 to 237 were cut because their Ca
                     positions vary by 10 to 16 A across the same fifteen models,
                     against 0.15 A for the folded core. See DISORDERED in
                     ptka_sites.txt and scripts/backbone_spread.py.
ptka_holo_nolig.pdb  The same coordinates with ADP and Mg removed. Use this where
                     a server strips hetero atoms, so that every method sees one
                     receptor.
ptka_sites.txt       The three surfaces of PtkA, with their provenance.
reference/           PDB 2VED, plus the neighbouring subunit's Tyr tail (chain E)
                     and the activator domain (chain T) placed in the PtkA frame,
                     and the scripts that produced them.

Why this receptor and not a transplant. See archive/NOTE.md. The acceptance test
is in scripts/active_site.py and scripts/adenine_fit.py, and both are anchored on
PDB 3BFV, the 1.80 A monomeric wild type CapAB with ADP and Mg. No
phosphotyrosine is modelled in 3BFV and the chain stops at 1215, before the
tyrosine cluster, so the deposited file does not record a phosphorylation state
(Olivares-Illana et al., PLoS Biol 2008, 6:e143).

Measured for ptka_holo.pdb against 3BFV, in A.
  Mg to Ser60 OG          2.04   3BFV 2.18
  Mg to ADP O3B           2.10   3BFV 2.13
  Mg to Lys59 NZ          4.70   3BFV 5.03
  Lys59 NZ to ADP O2B     2.93   3BFV 2.69
  Lys59 NZ to Asp161 OD1  6.11   3BFV 6.42
  Lys59 NZ to Thr162 O    4.37   3BFV 4.65
  adenine heavy atom RMSD 0.60, ribose 0.42, after fitting the Walker A and
  Walker B backbone, 76 atoms at 0.30 A.

One correction to the archived README. It said the nucleotide free AlphaFold model
is the receptor Shi et al. 2024 used. Their Figure 4 includes ADP and Mg and
describes predicted DefA contacts with ADP, so that statement needs the
qualification that their figure is not nucleotide free.
