# The DefA inhibitory element binds the PtkA activator groove, not the nucleotide pocket

DefA is the peptide deformylase of *Bacillus subtilis* ([UniProt P94462](https://www.uniprot.org/uniprotkb/P94462)), PtkA its tyrosine kinase ([UniProt P96716](https://www.uniprot.org/uniprotkb/P96716)), TkmA the separate protein that activates the kinase ([UniProt P96715](https://www.uniprot.org/uniprotkb/P96715)). [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) measured that DefA inhibits PtkA, proposed from their own docking that the DefA C terminal helix sits in the nucleotide pocket, and proposed separately that the same helix blocks access to TkmA. This repository asks which of those two sites the calculation supports.

The answer is the activator groove, with one reservation. Four calculations place DefA or its inhibitory element there and none places it in the nucleotide pocket, while a fifth, blind docking, discriminates nothing. Two decoy proteins land in the same groove, so the site is what these methods return for a protein partner in general, and DefA is separated from the decoys by score alone. The route to that answer went through a broken receptor, and the broken receptor gave the opposite answer with better scores, which is the methodological result reported here. The archived approach is in `archive/`.

| Calculation | restraint on DefA | restraint on PtkA | clusters or models at the nucleotide pocket | at the activator groove |
| --- | --- | --- | --- | --- |
| HADDOCK3 `defa` | Asn95, Tyr150, Glu152 | none | 0 of 11 | 6 of 11 |
| HADDOCK3 `cter` | 156 to 160 | none | 0 of 14 | 9 of 14 |
| HADDOCK3 `dual` | Asn95, Glu152, 156 to 160 | none | 0 of 14 | 11 of 14 |
| HADDOCK3 blind, holo receptor | none | none | 4 of 11 | 4 of 11, and its two best clusters are tied and disagree |
| HDOCK, three receptors | none | none | top model no, 3 times | top model yes, 3 times |
| ClusPro, three receptors | none | none | largest cluster yes, with the nucleotide stripped by the server | 4 of 10 models |

A cluster counts at a site if any of its contacts fall in that surface, as listed in `structures/ptka/ptka_sites.txt`. The two surfaces are contiguous and share PtkA 215, whose Asn OD1 lies 2.82 Å from the adenine N6 while its nearest atom is 7.99 Å from the β phosphorus, so the question is how far along one continuous surface a partner reaches rather than which of two separate sites it picks. The two calculations that do choose the pocket are blind docking against a receptor with the pocket left empty and ClusPro, which empties it itself. That is one artefact, described below. Blind docking against the correct receptor chooses nothing.

## The receptor was broken, and the cause was one side chain

Every earlier result used the AlphaFold model AF-P96716-F1-model_v6 with ADP and Mg transplanted from [PDB 2VED](https://www.rcsb.org/structure/2VED). That file puts Mg 2.08 Å from Lys59 NZ and ADP O2' 1.99 Å from Asn14 ND2. No two non bonded heavy atoms sit that close.

The donor is not at fault. Repeating the transplant from the wild type [PDB 3BFV](https://www.rcsb.org/structure/3BFV) reproduces the same contacts. The cause is the Walker A lysine, which in an apo model points at the Walker B aspartate and occupies the volume the metal needs.

| Structure | nucleotide | Lys NZ to Walker B Asp OD1 | Lys NZ to next residue O | Lys NZ to ADP βP |
| --- | --- | --- | --- | --- |
| [4JMP](https://www.rcsb.org/structure/4JMP) apo CapA2B2, 1.30 Å | none | 2.76 | 2.95 | none |
| AlphaFold apo PtkA | none | 3.34 | 2.79 | none |
| [4JLV](https://www.rcsb.org/structure/4JLV) holo CapA1B1, 2.20 Å | ADP, Mg | 6.00 | 4.57 | 2.83 |
| [3BFV](https://www.rcsb.org/structure/3BFV) holo CapAB, 1.80 Å | ADP, Mg | 6.42 | 4.65 | 2.69 |

Distances in Å. 4JMP and 3BFV carry the identical CapB2 kinase and superpose at 0.76 Å over 218 Cα, which matches the 0.8 Å over 225 Cα reported by [Gruszczyk et al. (2013)](https://doi.org/10.1371/journal.pone.0075958). There is therefore no open to closed backbone change to appeal to in a Firmicute BY-kinase. The difference between apo and holo at this site is the lysine alone.

[Hajredini et al. (2023)](https://doi.org/10.1016/j.jbc.2022.102737) describe the same rearrangement in *Escherichia coli* Wzc from simulation and write that the apo arrangement "neither allows optimal coordination of Mg2+ nor the availability of K540 for chemistry". Their global open and closed states are a molecular dynamics result on a Gram negative kinase and are not asserted here as a claim about PtkA.

## The receptor is already the ring conformation, and the ring does not differ from the monomer

A reviewer asked for a closed ring competent subunit taken from an octamer rather than a free monomer. The receptor used here was co-folded with the TkmA activator segment, so it carries the activator bound conformation, and the measurements below show that the distinction the objection rests on is not present in this family.

Only one BY-kinase octamer exists, [PDB 2VED](https://www.rcsb.org/structure/2VED), deposited as a Homo 8-mer, and it is the CapB K55M mutant that lacks the Walker A lysine. [3BFV](https://www.rcsb.org/structure/3BFV), [4JMP](https://www.rcsb.org/structure/4JMP) and [4JLV](https://www.rcsb.org/structure/4JLV) all deposit as monomeric assemblies. The kinase domain of a ring subunit superposes on the free monomers at the level of two chains in one crystal.

| Comparison, kinase domain Cα | atoms | RMSD |
| --- | --- | --- |
| 2VED ring subunit versus 3BFV holo monomer | 215 | 0.69 |
| 2VED ring subunit versus 4JLV holo monomer | 203 | 0.68 |
| 2VED ring subunit versus 4JMP apo monomer | 206 | 0.85 |
| 2VED subunit A versus subunit B | 226 | 0.41 |
| 3BFV chain A versus chain B | 215 | 0.09 |
| `ptka_holo.pdb` versus 2VED ring subunit | 203 | 1.10 |
| `ptka_holo.pdb` versus 3BFV holo monomer | 203 | 1.27 |
| `ptka_holo.pdb` versus 4JMP apo monomer | 202 | 1.29 |

`scripts/ring_vs_monomer.py` fits every residue number the two structures share and rejects no outlier. The receptor is closer to the ring subunit than to either monomeric crystal form.

The objection says the helices a subunit uses to grip its ring neighbour are the ones that move on closing. Those helices are measurable. Taking every chain A kinase atom within 4.5 Å of another chain in the 2VED octamer gives 43 PtkA positions, 38 of which the receptor contains, and their deviation from the ring subunit after a global Cα fit is a median of 0.70 Å for the receptor, 0.45 Å for 3BFV, 0.60 Å for 4JLV and 0.74 Å for the apo 4JMP. The gripping surface of a free monomer, apo included, is the gripping surface of a ring subunit. `scripts/ring_interface.py` and `scripts/make_ring.py` produce this.

The objection also says the closed state pairs the Walker B aspartate with the Walker A hydroxyl while the open state pairs it with the Walker A lysine. The hydroxyl is Ser60 in PtkA, the residue after the Walker A lysine, which aligns to Thr541 in *E. coli* Wzc where [Hajredini et al. (2023)](https://doi.org/10.1016/j.jbc.2022.102737) describe the switch.

| Structure | Asp161 to Ser60 OG | Asp161 to Thr61 OG1 | Asp161 to Lys59 NZ |
| --- | --- | --- | --- |
| `ptka_holo.pdb` | 2.51 | 8.27 | 6.11 |
| AlphaFold apo PtkA | 2.56 | 8.16 | 3.34 |
| 2VED ring subunit | 2.71 | 7.85 | no lysine |
| 3BFV holo monomer | 2.60 | 7.97 | 6.42 |
| 4JLV holo monomer | 2.48 | 8.20 | 6.00 |
| 4JMP apo monomer | 2.68 | 8.32 | 2.76 |

Distances in Å from `scripts/walker_switch.py`. The aspartate to hydroxyl contact is present at 2.5 to 2.7 Å in every structure, the apo ones included, so it does not distinguish states here. The apo crystal 4JMP holds that contact and the aspartate to lysine contact at the same time, so the two are not mutually exclusive in a Firmicute BY-kinase as they are in the Wzc simulation. The lysine alone moves, from 2.76 and 3.34 Å in the two apo models to 6.00 to 6.42 Å in the three holo crystals and 6.11 Å in the receptor.

## The activator groove and the ring interface share one helix

The two surfaces a partner could use are the TkmA activator groove and the subunit to subunit interface of the ring. They are not far apart. `scripts/helix_map.py` assigns the helices of the receptor by Cα i to i+4 distance and counts how much of each lies in either surface.

| Helix | residues | ring interface residues | TkmA footprint residues |
| --- | --- | --- | --- |
| H2 | 22 to 41 | 22, 27, 28, 30, 31, 33, 34, 35, 38 | 25, 28, 29, 32, 35 |
| H6 | 134 to 156 | 135, 136, 137, 140 | none |
| H7 | 164 to 178 | 164, 166, 167, 168, 169, 172, 173, 176 | none |
| H8 | 186 to 204 | 194, 197, 201, 204 | 185, 186, 187, 190, 191, 192, 199 |

H2 is the helix called α2 in the Wzc and CapB literature, and it carries both surfaces, which interdigitate along it and share only residues 28 and 35. The oligomerisation motif EX2RX2R of that helix is Glu27, Arg30 and Arg33 in PtkA, and all three contact the neighbouring subunit in the octamer. None of the three is in the TkmA footprint.

Two of the six PtkA residues that recur across the free surface runs lie on the ring interface and not in the TkmA footprint, Thr31 and Phe38. Asn35 lies in both. Lys192, Lys199 and Lys208 make no ring contact. Phe38 contacts the neighbouring subunit at residues 172, 173, 176, 204 and 205. So the DefA footprint straddles the two surfaces, and a binder reaching Thr31 or Phe38 would sit on the ring assembly interface rather than on the activator site.

Whether DefA prefers the oligomerisation motif over a decoy is not settled, because the two methods disagree. `scripts/motif_hits.py` counts models contacting Glu27, Arg30 or Arg33.

| Set | models | contacting the motif |
| --- | --- | --- |
| HDOCK DefA, holo receptor | 10 | 5 |
| HDOCK DefA, ligand free receptor | 10 | 4 |
| HDOCK DefA, archived transplant | 10 | 6 |
| HDOCK hen lysozyme | 10 | 1 |
| HDOCK *E. coli* deformylase | 10 | 2 |
| HADDOCK3 blind DefA | 11 | 0 |
| HADDOCK3 blind hen lysozyme | 11 | 2 |

HDOCK enriches DefA at the motif over both decoys across three receptors. HADDOCK3 reverses it. Nearly every model of every ligand touches the 43 residue ring interface somewhere, which is expected of a surface that large. Motif contact is therefore not a reproducible discriminator as it stands, and settling it needs a matched decoy distribution rather than one decoy per method.


## The nucleotide is ADP because every BY-kinase structure has ADP

A reviewer asked for ATP rather than ADP, on the grounds that ADP goes with an open free monomer and ATP with the closed ring. The structural record says otherwise. `scripts/nucleotide_survey.py` runs a sequence search from PtkA at a 30 per cent identity cutoff and reads the bound components of every hit. Every BY-kinase entry carrying a nucleotide carries ADP, sixteen of them, and twelve are octamers, including the CapB ring [2VED](https://www.rcsb.org/structure/2VED), the Wzc ring [3LA6](https://www.rcsb.org/structure/3LA6) and the Wzc cryo-EM series 7NIH, 7NII, 9EXO, 9EXP, 9EXQ, 9EXR, 9I2Q, 9I2R, 9R62, 9R63, 9R64 and 9R65. No BY-kinase structure of any oligomeric state contains ATP or a non hydrolysable analogue.

The simulation the objection draws on says the opposite of the objection. [Hajredini and Ghose (2021)](https://doi.org/10.1126/sciadv.abj5836) write that "unliganded monomeric WzcCDΔC exists in an open state", which is why an apo receptor is wrong, and then that "Binding of ATP·Mg2+ [or adenosine diphosphate (ADP)·Mg2+] induces partial population transfer to a closed state (CS; similar to those of the crystallographic monomers)". Their numbers, from [Hajredini et al. (2020)](https://doi.org/10.1126/sciadv.abd3718), are that the closed state "becomes the dominant state, being populated to the extent of 45 and 60% in the ATP·Mg2+ and ADP·Mg2+ complexes, respectively". ADP and Mg close the kinase more than ATP and Mg do. They also report that "Incubation of monomeric WzcCD,K540M with ADP·Mg2+ or ATP·Mg2+ results in the formation of a substantial population of the oligomeric species", so both nucleotides drive ring assembly.

Two caveats are recorded rather than solved. The ring structures are Walker A lysine mutants, K55M in 2VED and K540M in the Wzc series, which is how they were trapped, so they establish that a ring is compatible with ADP and not that a wild type ring prefers it. Rebuilding the receptor with ATP has not been run as a sensitivity control. A γ phosphate would sit at the mouth of the pocket, 8 Å from residue 215, so it would occlude the pocket further rather than open it.

## The acceptance test

`scripts/active_site.py` measures six distances against 3BFV and `scripts/adenine_fit.py` fits the Walker A and Walker B backbone onto 3BFV and reports the adenine and ribose RMSD. The thresholds were fixed before any candidate was scored. Mg to Ser60 OG and Mg to the β phosphate between 1.95 and 2.30 Å, Mg to Lys59 NZ above 4.20 Å, Lys59 NZ to the β phosphate between 2.50 and 3.20 Å, Lys59 NZ to Asp161 OD1 above 5.00 Å, Lys59 NZ to Thr162 O above 4.00 Å.

The three terminal oxygens of the β phosphate, O1B, O2B and O3B, are chemically equivalent and a predictor numbers them arbitrarily, so each β phosphate distance is taken to the nearest of the three. Taking the names literally, as an earlier version of the script did, fails models whose site is correct and whose oxygens happen to be labelled the other way round.

The number of atoms coordinating Mg is reported and is not a threshold, because four of the six ligands in 3BFV are waters and a co-folded model has none.

| Receptor | Mg–S60 | Mg–O3B | Mg–K59 | K59–O2B | K59–D161 | K59–T162 | adenine | pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3BFV, the reference | 2.18 | 2.13 | 5.03 | 2.69 | 6.42 | 4.65 | 0 | yes |
| archived transplant | 2.00 | 2.32 | 2.08 | 3.61 | 3.34 | 2.79 | 0.84 | no |
| `ptka_holo.pdb` | 2.04 | 2.10 | 4.70 | 2.93 | 6.11 | 4.37 | 0.60 | yes |

The transplant fails three of the six, all of them on the lysine. The new receptor is Boltz-2 model 4 of seed 3, PtkA co-folded with the TkmA activator segment, ADP and Mg, with TkmA deleted afterwards. It keeps residues 14 to 216, the stretch the predictor places reproducibly, for the reason given below. Its provenance is in `structures/ptka/README.txt`.

The activator segment is kept during folding and removed afterwards, because it improves the site.

| Co-folded system | models | passing |
| --- | --- | --- |
| PtkA, ADP, Mg | 5 | 3 |
| PtkA, TkmA segment, ADP, Mg | 15 | 15 |
| PtkA, DefA, ADP, Mg, Fe | 15 | 14 |
| PtkA, TkmA segment, DefA, ADP, Mg, Fe | 15 | 11 |

Without the activator the failures are all on one distance, Mg to Lys59 NZ falling to 4.02 to 4.10 Å against a threshold of 4.20 Å. The site is nearly right without the activator and exactly right with it.

## The activator control works, in position but not in direction

Fifteen models of PtkA with the TkmA segment, ADP and Mg, over three seeds, were compared with the CapA1 activator fragment of 2VED carried into the PtkA frame. The median Cα distance to the nearest reference Cα is under 3.4 Å in 14 of the 15. This is an independent check on the activator footprint in `structures/ptka/ptka_sites.txt`, which was derived by homology and had never been tested.

The peptide runs antiparallel to the reference in 10 of the 15. The site is recovered and the chain direction is not, so a direction blind statistic such as median nearest Cα overstates the agreement. `scripts/activator_fit.py` reports both. The receptor was taken from one of the five models with the correct parallel register, which also passes the acceptance test.

The footprint can now be corrected against measurement rather than homology. The predicted peptide contacts 21 PtkA residues in at least 80 per cent of the models. Two of them, 186 and 208, are absent from the homology list, and 21 residues of that list are never contacted. Residues 1 to 5 are among those never contacted, which matters because the archived conclusion that DefA reaches the activator site rested on them. Both lists are now in `structures/ptka/ptka_sites.txt`.

## Binding and inhibition are separate, and the paper already showed it

Three results in [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) set the target. DefA 59 to 155, which they call DefA-mini, interacts with PtkA in yeast two hybrid and does not inhibit it in vitro, and they write that "inhibition requires separate structural features in addition to the ones required for DefA-PtkA interaction". Removing only residues 156 to 160 leaves a protein that "did not inhibit PtkA in vitro" and that gives the same phenotype in vivo as deleting the gene. The catalytic mutant E133A inhibits normally, so deformylase activity is not involved.

The inhibitory element is therefore the C terminal tip, and the binding anchor is the folded body. Three point mutants were made, Asn95 to Thr, Tyr150 to Phe and Glu152 to Lys, and all three abolish both the interaction and the inhibition. There is no Tyr149 mutant, contrary to an earlier reading in this repository.

The same architecture holds on the activator. [Mijakovic et al. (2003)](https://doi.org/10.1093/emboj/cdg458) report that PtkA autophosphorylates on Tyr228 on its own but phosphorylates its substrates only in the presence of TkmA, that the last 50 residues of TkmA suffice, and that cutting the last 5 residues of that segment "reduced the radioactive signal by 70%" while cutting 10 reduced it by 95 per cent. Activator and inhibitor both act through their last few residues.

One structural coincidence bears on this. The measured TkmA footprint and the tyrosine cluster that PtkA autophosphorylates share residue 225, so a binder in the groove could affect both outputs. Residue 225 is in the segment the predictor does not place, so this is a hypothesis and not a measurement.

An apparent tension follows and may not be one. Shi et al. report that DefA inhibits PtkA autophosphorylation as well as substrate phosphorylation, and autophosphorylation does not need TkmA. Their assay contains TkmA, however, and basal autophosphorylation without it is weak, so displacing TkmA could lower both readouts. The experiment that separates the two is autophosphorylation measured with no TkmA present at all.

## The DefA C terminal helix runs from 152 to 160 and is partly buried

Sequence 140 to 160 is VLFTSKISKYYTEDELADMEG, which matches [UniProt P94462](https://www.uniprot.org/uniprotkb/P94462) residues 136 to 160, HLDGVLFTSKISKYYTEDELADMEG. Tyr150 and Glu152 lie in or at the start of that helix and Asn95 does not. Backbone torsions put the regular helix at Glu152, with Tyr150 extended.

| DefA residue | side chain atoms within 4.5 Å of residues below 140 |
| --- | --- |
| Tyr149 | 4 of 8 |
| Tyr150 | 5 of 8 |
| Glu152 | 4 of 5 |
| Asp153, Glu154, Ala156, Asp157, Glu159 | 0 |

Measured on both `structures/defa/defa_AF.pdb` and `structures/defa/defa_fe.pdb`, which agree atom for atom here and carry a pLDDT of 92 to 98 over 140 to 156. Asn95 is left out because residues below 140 include its own covalent neighbours, so the count means nothing for it. `haddock3-restraints calc_accessibility` with a 0.15 relative side chain cutoff lists Asn95 and Glu152 as accessible and does not list Tyr150.

Tyr150 therefore packs against the DefA body and is not on the surface. Tyr150 to Phe removes a buried hydroxyl, so that mutation can act by unpacking the helix rather than by touching PtkA, and residue level NMR of wild type against the mutant is what would settle it. Glu152 both packs and stays accessible, so it can be read either way. Asn95 is exposed and lies 2.4 Å from Glu152, so the loop around 95 and the start of the C terminal helix form one surface, with the inhibitory tip projecting 11 to 17 Å further out.

## Co-folding cannot place the inhibitory element

Across 30 Boltz-2 models of PtkA with DefA, the DefA C terminal helix touches PtkA only at residues 4 to 10, 218 and 221. The number of contacts with residues 14 to 216 is zero in 30 of 30 models. Those contacted residues have a Cα spread of 3.2 to 8.8 Å across the 15 models of PtkA with DefA, against 0.15 Å for the folded core, measured by `scripts/backbone_spread.py`. The prediction of where the inhibitory element binds carries no information, which is why the question was handed to docking.

## The predicted DefA site is on a part of PtkA the predictor cannot place

Superposing the 15 two chain models on their own folded core gives the spread of each Cα across the set.

| PtkA residues | median spread | largest |
| --- | --- | --- |
| 1 to 5 | 16.01 | 19.00 |
| 6 to 13 | 9.85 | 13.80 |
| 14 to 19 | 0.39 | 2.06 |
| 20 to 215 | 0.15 | 0.94 |
| 216 to 237 | 8.45 | 16.21 |

Spread in Å, from `scripts/backbone_spread.py`. The folded core is reproduced to 0.15 Å while the first 13 residues move by 10 to 16 Å between one model and the next. Two independent predictions of the same thing differ by 4.17 Å over 211 Cα, and 0.57 Å once residues 6 to 12 are set aside.

DefA is predicted to contact PtkA 1 to 7 and 10. That is the segment with no reproducible position. A contact with a piece of chain the predictor throws in a different direction each time carries no information about where DefA binds, whatever the confidence score attached to it. The docking receptor therefore starts at residue 14.

This also removes the one apparent agreement with Shi et al. Two residues of the nucleotide pocket, 10 and 11, lie in that disordered arm, and they are the reason the models seem to put DefA in the pocket at all.

| Third chain | models | touches the pocket | touches its ordered part |
| --- | --- | --- | --- |
| DefA | 15 | 14 | 5 |
| DefA with TkmA | 15 | 11 | 2 |
| *E. coli* deformylase | 5 | 4 | 1 |
| lysozyme | 5 | 0 | 0 |

Counting only residues 14 and above, DefA reaches the nucleotide pocket in 7 of 30 models, and in none of them does it cover the Walker A loop 56 to 61 or the Walker B aspartate 161. The co-folding does not place DefA over the catalytic machinery.

## DefA does not displace TkmA

Adding DefA throws the TkmA peptide off its site in every model. That looks like the mechanism Shi et al. propose. It is not, and two controls show why.

| Third chain | models | median Cα under 4.0 Å |
| --- | --- | --- |
| none | 15 | 14 |
| DefA, [P94462](https://www.uniprot.org/uniprotkb/P94462) | 15 | 0 |
| *E. coli* peptide deformylase, [P0A6K3](https://www.uniprot.org/uniprotkb/P0A6K3) | 5 | 0 |
| hen lysozyme, [P00698](https://www.uniprot.org/uniprotkb/P00698) | 5 | 1 |

By a two sided Fisher exact test, adding any third chain destroys the placement, p below 0.0001 against the two chain runs. DefA is indistinguishable from the two decoys, p equal to 0.40. The loss is a property of adding a third chain to the prediction, not a property of DefA.

The geometry says the same thing. DefA rarely comes within 4 Å of the reference activator position, its closest heavy atom usually lying 5 to 19 Å away, so there is no overlap that could displace anything.

## The predicted DefA interface is not specific

DefA contacts PtkA 1 to 4 in all 15 models and 1 to 7 and 10 in at least 80 per cent of them. The *E. coli* deformylase contacts PtkA 3 and 6 in all 5 of its models. Lysozyme binds elsewhere, at PtkA 31, 34, 38 and 225. A deformylase from another organism therefore reaches the same surface as the *B. subtilis* protein.

Two readings are open. The deformylase fold may have a real preference for this surface, or the predictor may share alignment signal between two homologues and return the same answer for both, which is expected since the two proteins are orthologues. Nothing here separates them. Re running without the alignment would test it, and measuring whether the *E. coli* enzyme inhibits PtkA would settle it. Neither was done, so the interface is reported as unresolved, and the preceding section gives the stronger reason to distrust it.

## The models do not satisfy the published mutagenesis

Over all 30 models that contain DefA, measured as the shortest heavy atom distance from each residue to PtkA. Tyr149 is measured for completeness and was never mutated.

| DefA residue | min | median | max | in contact within 4 Å |
| --- | --- | --- | --- | --- |
| Asn95 | 3.2 | 6.5 | 10.6 | 2 of 30 |
| Tyr149 | 9.1 | 11.4 | 15.3 | 0 of 30 |
| Tyr150 | 6.5 | 8.2 | 11.9 | 0 of 30 |
| Glu152 | 2.5 | 4.6 | 8.0 | 13 of 30 |
| C terminus 156 to 160 | 2.4 | 2.7 | 3.7 | 30 of 30 |

Distances in Å, from `scripts/claimed_residues.py`. The arrangement is the reverse of the experiment. The residues whose mutation removes binding are mostly out of contact, while the C terminal piece whose deletion removes inhibition but leaves binding intact touches PtkA in every model.

This does not prove the published pose wrong, and it is not offered as a refutation. A mutation can abolish an interaction without lying in the interface, by unfolding the protein or by disturbing its metal site, and co-folding is known to miss transient regulatory complexes. The honest statement is that unrestrained co-folding does not bring Asn95 or Tyr150 to the PtkA surface, so the mutagenesis of Shi et al. is left uncorroborated by this calculation rather than contradicted by it. Their measurement that DefA inhibits PtkA stands untouched, because nothing here measures inhibition.

ADP contacts DefA in 3 of 15 and 2 of 15 models of the two DefA systems, against the contact with the ADP head group that Shi et al. predict for Asn95.

## The mutagenesis of Shi et al. marks a real surface on DefA

Their three residues sit next to one another. The shortest heavy atom gap is 2.4 Å between Asn95 and Glu152, 4.2 Å between Tyr150 and Glu152 and 4.9 Å between Asn95 and Tyr150. All three lie 11 to 15 Å from the catalytic iron, so they are not part of the active site and a mutation there need not disturb the metal.

A single contiguous patch, away from the catalytic centre, is what a binding epitope looks like. Tyr150 is nonetheless not on the surface, as measured above, so the patch is Asn95 and Glu152 with Tyr150 behind them. Tyr150 is an active restraint only in the `defa` run and is dropped from the `dual` run for that reason.

## Blind docking decides nothing, and shows why an empty pocket misleads

HADDOCK3 ran blind against three receptors that differ only in coordinates, 10000 rigid body models each, and the clusters were scored against the same surfaces.

| Receptor | best two cluster scores | where those two sit | clusters touching the pocket |
| --- | --- | --- | --- |
| `ptka_holo.pdb`, with ADP and Mg | -117.70 and -117.65 | activator groove with 7 of 12 contacts, and neither site with 2 pocket contacts | 4 of 11 |
| `ptka_holo_nolig.pdb`, same coordinates, no ligand | -135.70 and -121.33 | nucleotide pocket with 10 of 23 contacts, and neither site | 10 of 16 |
| `ptka_old.pdb`, the archived transplant | -81.93 and -73.81 | activator groove, then neither site | 4 of 11 |

The two best clusters of the holo run are tied to within 0.05 units and sit in different places, so blind docking against the correct receptor does not choose a site. What it does show is the cost of an empty pocket. Emptying the pocket of ADP and Mg raises the best score by 18 units and moves that cluster into the pocket, where it makes 10 pocket contacts. A docking run against an apo kinase is therefore not evidence that an inhibitor competes with ATP. This is the one calculation here in which the nucleotide pocket wins, and it wins because nothing is in it.

No blind pose satisfies the mutagenesis. Two or more of DefA Asn95, Tyr150 and Glu152 lie in the interface in 0 of 11 clusters against the holo receptor, 1 of 16 against the ligand free one and 0 of 11 against the transplant.

## Where the epitope and the tip go when PtkA is free to choose

Three HADDOCK3 runs restrained DefA and left the whole PtkA surface open, each with 2000 rigid body models, 200 refined and the same receptor `ptka_holo.pdb`. They differ only in which DefA residues are required to be in the interface.

| Run | DefA active residues | clusters | at the nucleotide pocket | touching the activator footprint | best cluster score |
| --- | --- | --- | --- | --- | --- |
| `defa` | 95, 150, 152 | 11 | 0 | 6 | -103.5 |
| `cter` | 156 to 160 | 14 | 0 | 9 | -79.4 |
| `dual` | 95, 152, 156 to 160 | 14 | 0 | 11 | -82.0 |
| `cterold`, archived transplant | 156 to 160 | 9 | 1 | 3 | -91.6 |

Scores are of the best model of the best cluster. Against the corrected receptor the nucleotide pocket is never chosen, in 39 clusters out of 39, whichever experimentally supported element is required to bind. The fourth run repeats the second against the archived transplant and also puts its best cluster in the activator groove, 8 of its 13 contacts. The broken receptor only produces the pocket answer when the restraints demand the pocket, which is the subject of the section below.

One salt bridge recurs. Counting each residue pair once per cluster with `scripts/salt_bridges.py`, PtkA Lys199 pairs with DefA Asp157 in 5 of the 14 `dual` clusters and PtkA Lys192 pairs with the same aspartate in 3, and Lys192 to Asp157 recurs in 4 of the 14 `cter` clusters. Asp157 lies inside the 156 to 160 deletion that abolishes inhibition, and both lysines lie in the measured TkmA footprint. No single pair is present in most clusters, so this is a tendency and not a pose.

PtkA residues recurring in half or more of the `dual` clusters are Thr31, Asn35, Phe38, Lys192, Lys199 and Lys208. Asn35, Lys192, Lys199 and Lys208 are in the TkmA footprint and Phe38 is not, which makes Phe38 the one candidate for a contact that an inhibitor makes and the activator does not.

## An independent server agrees

HDOCK ran template free with no binding site given, against the same three receptors, ligand `defa_AF.pdb` ([Yan et al. 2020](https://doi.org/10.1038/s41596-020-0312-x)).

| Receptor | top model docking score | confidence | activator contacts | nucleotide pocket contacts |
| --- | --- | --- | --- | --- |
| `ptka_holo.pdb` | -223.1 | 0.81 | 10 of 24 | 3 |
| `ptka_old.pdb`, archived transplant | -181.8 | 0.65 | 9 of 17 | 3 |
| `ptka_holo_nolig.pdb` | -196.8 | 0.72 | 11 of 24 | 3 |

The top ranked model lands in the activator groove for every receptor, and its DefA side carries Asn95, Glu152 and the C terminal tail. No model of the 30 reaches more than 5 pocket residues. A second search algorithm with a different scoring function and no restraints returns the same site.

The groove is partly a generic site, which this measures. Two decoy proteins docked to `ptka_holo.pdb` the same way also put their top model there.

| Ligand | top docking score | confidence | activator contacts, top model | models of 10 reaching 4 or more pocket residues |
| --- | --- | --- | --- | --- |
| DefA | -223.1 | 0.81 | 10 of 24 | 0 |
| hen lysozyme, [PDB 193L](https://www.rcsb.org/structure/193L) | -194.2 | 0.71 | 11 of 18 | 5 |
| *E. coli* peptide deformylase, [PDB 1G2A](https://www.rcsb.org/structure/1G2A) chain A | -168.6 | 0.59 | 10 of 22 | 0 |

Landing in the groove is therefore not by itself evidence of specificity, and the groove is the site an unrelated protein picks as well. What separates DefA is the score, 29 units better than lysozyme and 55 better than its own *E. coli* orthologue, with the highest confidence of the three.

The same gap appears in the other program. Hen lysozyme run blind through HADDOCK3 against `ptka_holo.pdb`, 10000 rigid body models, the same protocol as the blind DefA run, gives a best cluster of -91.25 against -117.70 for DefA, and touches the nucleotide pocket in 6 of its 11 clusters against 4 of 11.

| Ligand | HDOCK top score | HADDOCK3 blind best cluster |
| --- | --- | --- |
| DefA | -223.1 | -117.7 |
| hen lysozyme | -194.2 | -91.3 |

Two scoring functions that share no terms both put DefA about 27 units ahead of the decoy. The site is generic and the score is not. Two decoys are still a weak comparison and the right test is a distribution over many.


## ClusPro cannot answer this question, and that is worth knowing

Three ClusPro jobs ran with balanced coefficients, no attraction, no repulsion and no masking, the same three receptors and the same ligand. The jobs against `ptka_holo.pdb` and `ptka_holo_nolig.pdb` returned byte for byte the same models, the same cluster sizes and the same scores, which proves that ClusPro deletes the nucleotide rather than docking around it.

| Receptor | largest cluster | members | weighted score | where that cluster sits | models of 10 in the groove |
| --- | --- | --- | --- | --- | --- |
| `ptka_holo.pdb` and `ptka_holo_nolig.pdb`, identical output | 0 | 129 | -616.7 | nucleotide pocket, 4 contacts, no activator contact | 4 |
| `ptka_old.pdb`, archived transplant | 0 | 106 | -454.3 | activator groove, 8 contacts | 7 |

Against a receptor it has emptied, ClusPro puts its largest cluster in the pocket. That is the same artefact as the ligand free HADDOCK run and for the same reason. A server that strips hetero atoms cannot be used to ask whether a partner competes with the nucleotide, and any published docking that ignores this will find the pocket.

## The isolated C terminal peptide binds that groove, and beats its own scramble

The DefA C terminal 16 residues, KISKYYTEDELADMEG, were co-folded with full length PtkA, ADP and Mg over 8 seeds and 5 diffusion samples each. The control is a peptide of identical amino acid composition in scrambled order, EYDKTGSLKEIAMYDE, run identically.

| Peptide | seeds | models | PtkA to peptide ipTM, median per seed | ordered contacts, median | reproducible footprint |
| --- | --- | --- | --- | --- | --- |
| DefA 145 to 160 | 8 | 40 | 0.805 to 0.849 | 18 | 25, 28, 29, 32, 35, 192, 199, 209 to 216 |
| scramble | 8 | 40 | 0.707 to 0.763 | 19 | 24, 25, 28, 29, 32, 35, 38, 39, 208 to 216 |
| TkmA 220 to 248 | 3 | 15 | not comparable, different length | 24 | 25, 28, 29, 32, 35, 185 to 192, 199, 208 to 215 |

A footprint lists the PtkA residues touched in at least 80 per cent of the models. The two peptide distributions do not overlap at all, and an exact two sided permutation test on the eight seed medians, which is the right unit because diffusion samples from one seed share a trunk, gives p equal to 0.00016 by `scripts/peptide_score.py`.

The native peptide also keeps its conformation. Measured as the Cα distance from residue i to i+4, which is 6.2 Å in an α helix, the DefA peptide is helical over its last 11 residues, DefA 150 to 160, in the median of 40 models, and extended over 145 to 149. That is the same split the segment has inside the intact protein. The scramble is helical at two positions out of twelve and extended elsewhere. The element therefore folds the same way whether it is cut out or left in place, which is the main thing a short peptide usually fails to do.

The site is not sequence specific and the score is. Both peptides occupy the activator groove, so the groove accepts an acidic 16 residue peptide whatever its order, and only the interface score separates the native sequence from its scramble. Adding TkmA to the same calculation does not adjudicate competition, because the groove accommodates both peptides at once, the DefA peptide moving to PtkA 185 to 195 and TkmA keeping its own footprint.

## The broken receptor gives the better looking answer

Two more runs required the DefA epitope to sit in the nucleotide pocket, one against the corrected receptor and one against the archived transplant, with identical restraints, identical protocol and the identical 1542 atoms.

| Run | receptor | clusters | best cluster | models in it |
| --- | --- | --- | --- | --- |
| `shi` | corrected | 9 | -86.9 ± 4.7 | fewer than 40 |
| `shiold` | archived transplant | 1 | -109.0 ± 1.8 | 184 of 200 |

The broken receptor converges on a single cluster, scores 22 units better with a quarter of the spread, buries all three mutagenesis residues and covers the whole Walker A loop 55 to 61 and the Walker B aspartate 161. By every usual sign of a good docking result it gives the better answer, and that answer is the hypothesis the restraints encode.

A mis-built nucleotide site does not add noise. It manufactures a convergent, high scoring result that agrees with whatever the restraints ask for. Part of the explanation is measurable. The transplanted nucleotide is jammed 25 heavy atom contacts deeper into the protein than the co-folded one, 97 against 72, which is the clash the acceptance test rejects, and it leaves the mouth of the pocket free for a partner to fill.

Removing the restraint energy from the score does not change this. The HADDOCK score adds 0.1 times the ambiguous restraint energy, which shifts the best model of the most heavily restrained run by 14 units and of the others by less than 1, and leaves every comparison above in the same order.

## What to build

The target is the TkmA activator groove of PtkA. Its measured footprint is residues 25, 28, 29, 32, 35, 185, 186, 187, 190, 191, 192, 199, 208, 210, 211, 212, 213, 214, 215, 217 and 225, from 15 co-folded models. The residues a DefA binder should engage, from the three free surface runs, are Lys192, Lys199 and Lys208 as charge partners for the acidic DefA tail, Phe38 as the one recurrent contact outside the TkmA footprint, and Asn35 as the overlap with it. The receptor truncates at 216, so 217 and 225 are untested here.

The first binder to make is the DefA C terminal peptide itself, KISKYYTEDELADMEG, residues 145 to 160. It carries the element whose deletion abolishes inhibition, it binds the target groove in 40 of 40 co-folded models, and it outscores its own composition matched scramble over 8 seeds at p equal to 0.00016.

One argument says it will not work. Shi et al. show that Asn95 to Thr abolishes binding in a protein whose 145 to 160 is untouched, so Asn95 is needed and the peptide does not contain it. Asn95 lies 2.4 Å from Glu152, which is inside the peptide, so the full epitope is the C terminal helix plus the loop that carries Asn95, and a peptide of the helix alone presents part of it. The 16 residue peptide is cheap to make and to assay, so it is worth making as the first test of whether that part suffices. If it binds weakly or not at all, the next construct is the two segments grafted on a scaffold, or DefA 92 to 160 as a single chain. A staple across DefA 150 to 160 is the first modification to try, because that is the span the calculation predicts to be helical when bound. Make the scramble EYDKTGSLKEIAMYDE as the specificity control and a TkmA segment as the positive control. The construct Mijakovic et al. validated is the last 50 residues of TkmA, 199 to 248, not the 29 residue segment used in the calculations here, so the longer one is the control to synthesise.

Do not target the nucleotide pocket with a peptide. No unrestrained calculation chooses it, the only calculation that does is one with the pocket left empty, and a peptide would have to displace ADP and Mg at cellular concentration.

Four risks are stated rather than solved.

The peptide loses the DefA body against which Lys145, Ile146, Tyr149, Tyr150 and Glu152 pack, and it loses Asn95, so its affinity may be far below the affinity of the whole protein. The calculation shows only that its bound conformation matches the one it has in the protein, not that it holds that conformation free in solution, which is why a staple is the first modification.

A groove binder could act as an agonist rather than an antagonist, because the natural ligand of that groove activates the kinase, so any binder must be assayed for activation as well as inhibition.

The groove accepts a scrambled peptide of the same composition in the same place, and it accepts two unrelated proteins, so these methods do not establish specificity of site, only of score.

No number here is an affinity. The whole case rests on predicted structures and docking scores.

The experiment that decides the whole question is a kinase assay with and without TkmA. [Mijakovic et al. (2003)](https://doi.org/10.1093/emboj/cdg458) separate the two outputs, autophosphorylation of Tyr228 which needs no TkmA and substrate phosphorylation which does. A binder in the activator groove should abolish substrate phosphorylation and leave autophosphorylation alone, and should be relieved by raising TkmA and unaffected by raising ATP. The structural predictions that go with it are that PtkA Lys199 and Lys192 are required for DefA inhibition and that DefA Asp157 is required, the last being a single point mutation inside the deletion that Shi et al. already showed to be essential. Lys199 is the one PtkA residue that recurs across methods, pairing with DefA Asp157 in the protein docking and with DefA Glu159 in 26 of the 40 isolated peptide models.

## What stands and what does not

The receptor error, its cause in the Walker A lysine rotamer and its correction stand, and so does the acceptance test that anybody can rerun on any candidate. The activator footprint is measured rather than transferred by homology. The site assignment stands in its negative half and is weaker in its positive half. Nothing chooses the nucleotide pocket, in 39 clusters of three restrained runs and 30 models of three HDOCK jobs, unless the pocket is left empty. The activator groove is chosen by DefA and also by two decoy proteins, so the groove is the generic answer of these methods and DefA is separated from the decoys only by score.

The claim that DefA displaces TkmA does not stand, because two decoy proteins do the same and there is no steric overlap to do it with. The claim that DefA binds the PtkA N terminus does not stand, because that segment has no reproducible position. The reading that Tyr150 and Glu152 are interface residues does not stand on this evidence, because both pack against the DefA body. The pose of Shi et al. in the nucleotide pocket is not supported, while their own alternative proposal, that DefA blocks TkmA, is.

Nothing here measures affinity or inhibition. Every number is a structure prediction or a docking score.

## Methods

| Method | Principle | Role here | Reference |
| --- | --- | --- | --- |
| Boltz-2 | prediction of a complex from sequence | receptor construction, the co-folding tests and the peptide runs | [Passaro et al. (2025)](https://doi.org/10.1101/2025.06.14.659707), a preprint |
| AlphaFold 3 | prediction of a complex from sequence | archived models, scored with the same test | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |
| HADDOCK3 | flexible docking driven by ambiguous restraints | blind and restrained docking against the new receptor | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| HDOCK | template search, then rigid shape fitting | unrestrained docking, three receptors | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| ClusPro | rigid shape fitting | unrestrained docking, three receptors, with the nucleotide stripped by the server | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| fcc clustering | contact based clustering of docked models | every HADDOCK3 run | [Rodrigues et al. (2012)](https://doi.org/10.1002/prot.24078) |

Every Boltz-2 run used five diffusion samples, ten recycling steps and `use_potentials`. Diffusion samples from one seed share a trunk and are not independent, so every test here is run on one number per seed. The peptide comparison has 8 seeds in each arm, the DefA systems and the two chain control 3 seeds, and the two decoys 1 seed each, which makes the decoy comparison the weakest number quoted. Every co-folding run used full length PtkA, residues 1 to 237, and only the docking receptor is truncated. The inputs are in `docking/boltz`.

DefA carries its catalytic Fe in every co-folding run reported here, held by Cys90, His132 and His136 ([UniProt P94462](https://www.uniprot.org/uniprotkb/P94462)).

HADDOCK3 blind runs used `ranair` with 10000 rigid body models and 400 taken forward. Restrained runs used 2000 rigid body models and 200 taken forward, with the active and passive lists in the `.actpass` files and the restraints in the `.tbl` files. The PtkA passive list in every free surface run is the 114 residues that `haddock3-restraints calc_accessibility` returns at a 0.15 cutoff, so the whole surface including the pocket was available. ADP and Mg sit in chain A as residues 300 and 301, because HADDOCK3 counts a separate chain as a separate molecule and then fails to find parameters for it. The configurations are in `docking/haddock`. The web server jobs are listed in `docking/upload/jobs.txt`.

## Contents

| Path | What it holds |
| --- | --- |
| `structures/ptka` | the receptor, the surfaces and their provenance |
| `structures/defa` | the DefA models used as the ligand |
| `docking/boltz` | the Boltz-2 inputs, including `pep` for the peptide runs |
| `docking/haddock` | the HADDOCK3 configurations, restraints and receptors |
| `docking/upload` | the files sent to ClusPro and HDOCK, and the job ids |
| `docking/af3` | the AlphaFold Server job file |
| `results/holo` | the co-folding models of PtkA with DefA and with TkmA, by seed |
| `results/pep` | the peptide co-folding models, by seed |
| `results/haddock` | the cluster representatives of every HADDOCK3 run |
| `results/hdock` | the top ten models of each HDOCK job |
| `scripts` | the Python that measures everything stated above |
| `archive` | the previous approach, and `archive/NOTE.md` on why it was replaced |

## Limits

No calculation here measures binding or inhibition. Co-folding returns a structure and a confidence, neither of which is an affinity, and a docking score is not a free energy. No experimental structure of PtkA or of DefA exists, so both are models throughout, and the receptor's credential is agreement with a homologue at 43.6 per cent identity. The activator reference is a homology placement from a *Staphylococcus aureus* chimera. The TkmA construct is a free 29 residue peptide whereas every Firmicute crystal structure fuses the activator to the kinase, which makes it easier to dislodge in a calculation than in a cell. The docking receptor stops at residue 216 and so omits two residues of the measured activator footprint, 217 and 225. The decoy arms have one seed each.
