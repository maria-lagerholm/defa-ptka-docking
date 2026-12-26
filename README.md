# Where DefA binds PtkA, and why the earlier answer could not be trusted

DefA is the peptide deformylase of *Bacillus subtilis* ([UniProt P94462](https://www.uniprot.org/uniprotkb/P94462)), PtkA its tyrosine kinase ([UniProt P96716](https://www.uniprot.org/uniprotkb/P96716)), TkmA the separate protein that activates the kinase ([UniProt P96715](https://www.uniprot.org/uniprotkb/P96715)). [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) measured that DefA inhibits PtkA and proposed, from their own docking, that DefA binds in the nucleotide pocket and so blocks TkmA. This repository asks where DefA binds.

The answer here is negative. With a receptor whose nucleotide site is correct and with the controls that decide the question, co-folding does not reproduce the interface Shi et al. propose, and it does not support any specific alternative. What the work does deliver is a receptor built to a stated standard, a test anybody can rerun, and three controls that show why the earlier reading was wrong. The archived approach is in `archive/`.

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

## The acceptance test

`scripts/active_site.py` measures six distances against 3BFV and `scripts/adenine_fit.py` fits the Walker A and Walker B backbone onto 3BFV and reports the adenine and ribose RMSD. The thresholds were fixed before any candidate was scored. Mg to Ser60 OG and Mg to ADP O3B between 1.95 and 2.30 Å, Mg to Lys59 NZ above 4.20 Å, Lys59 NZ to ADP O2B between 2.50 and 3.20 Å, Lys59 NZ to Asp161 OD1 above 5.00 Å, Lys59 NZ to Thr162 O above 4.00 Å.

The number of atoms coordinating Mg is reported and is not a threshold, because four of the six ligands in 3BFV are waters and a co-folded model has none.

| Receptor | Mg–S60 | Mg–O3B | Mg–K59 | K59–O2B | K59–D161 | K59–T162 | adenine | pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3BFV, the reference | 2.18 | 2.13 | 5.03 | 2.69 | 6.42 | 4.65 | 0 | yes |
| archived transplant | 2.00 | 4.54 | 2.08 | 3.61 | 3.34 | 2.79 | 0.84 | no |
| `ptka_holo.pdb` | 2.04 | 2.10 | 4.70 | 2.93 | 6.11 | 4.37 | 0.60 | yes |

The transplant fails four of the six. The new receptor is Boltz-2 model 4 of seed 3, PtkA co-folded with the TkmA activator segment, ADP and Mg, with TkmA deleted afterwards. It keeps residues 14 to 216, the stretch the predictor places reproducibly, for the reason given below. Its provenance is in `structures/ptka/README.txt`.

Co-folding PtkA alone with ADP and Mg never bridges Mg to the β phosphate, 0 of 5 models passing, while the adenine still lands within 1.33 Å. The activator segment is therefore kept during folding and removed afterwards.

## The activator control works, in position but not in direction

Fifteen models of PtkA with the TkmA segment, ADP and Mg, over three seeds, were compared with the CapA1 activator fragment of 2VED carried into the PtkA frame. The median Cα distance to the nearest reference Cα is under 3.4 Å in 14 of the 15. This is an independent check on the activator footprint in `structures/ptka/ptka_sites.txt`, which was derived by homology and had never been tested.

The peptide runs antiparallel to the reference in 10 of the 15. The site is recovered and the chain direction is not, so a direction blind statistic such as median nearest Cα overstates the agreement. `scripts/activator_fit.py` reports both. The receptor was taken from one of the five models with the correct parallel register, which also passes the acceptance test.

The footprint can now be corrected against measurement rather than homology. The predicted peptide contacts 21 PtkA residues in at least 80 per cent of the models. Two of them, 186 and 208, are absent from the homology list, and 21 residues of that list are never contacted. Residues 1 to 5 are among those never contacted, which matters because the archived conclusion that DefA reaches the activator site rested on them. Both lists are now in `structures/ptka/ptka_sites.txt`.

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

[Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) report that mutating DefA Asn95, Tyr150 or Glu152 abolishes the interaction in vivo. Over all 30 models that contain DefA, measured as the shortest heavy atom distance from each residue to PtkA.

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

## Blind docking finds the activator groove, not the nucleotide pocket

HADDOCK3 ran blind against three receptors that differ only in coordinates, 10000 rigid body models each, and the clusters were scored against the same surfaces.

| Receptor | best cluster score | where its best cluster sits | clusters touching the pocket |
| --- | --- | --- | --- |
| `ptka_holo.pdb`, with ADP and Mg | -113.1 | activator groove, 7 of 12 contacts | 4 of 11 |
| `ptka_holo_nolig.pdb`, same coordinates, no ligand | -113.1 | nucleotide pocket, residues 14, 55, 56, 88 | 10 of 16 |
| `ptka_old.pdb`, the archived transplant | -79.0 | activator groove, 4 of 8 contacts | 4 of 11 |

Whether DefA appears to occupy the nucleotide pocket turns on whether the nucleotide is in the receptor. Leave the pocket empty and the best scoring pose moves into it. Fill it with ADP and Mg and the best scoring pose moves to the activator groove instead. A docking run against an apo kinase is therefore not evidence that an inhibitor competes with ATP, and the archived transplant scores 34 units worse than the corrected receptor for the same reason the acceptance test rejects it.

No blind pose satisfies the mutagenesis. Two or more of DefA Asn95, Tyr150 and Glu152 lie in the interface in 0 of 11 clusters against the holo receptor, 1 of 16 against the ligand free one and 0 of 11 against the transplant.

## The mutagenesis of Shi et al. marks a real surface on DefA

Their three residues sit next to one another. The shortest heavy atom gap is 2.4 Å between Asn95 and Glu152, 4.2 Å between Tyr150 and Glu152 and 4.9 Å between Asn95 and Tyr150. All three lie 11 to 15 Å from the catalytic iron, so they are not part of the active site and a mutation there need not disturb the metal.

A single contiguous patch, away from the catalytic centre, is what a binding epitope looks like. The mutagenesis is therefore best read as marking a genuine interface on DefA, which is what Shi et al. concluded. The question this repository can address is not whether that patch binds PtkA but where on PtkA it binds.

## Where that surface docks, when it is made to dock

Two restrained HADDOCK3 runs put Fe bound DefA against the corrected receptor with Asn95, Tyr150 and Glu152 required to be in the interface. The first also required the PtkA nucleotide pocket. The second left the whole PtkA surface open, the pocket included, and let the search choose.

| Run | receptor | PtkA side | best cluster | clusters | burying all three | touching the pocket |
| --- | --- | --- | --- | --- | --- | --- |
| `shi` | corrected | pocket required | -86.9 ± 4.7 | 9 | 6 of 9 | 9 of 9 |
| `defa` | corrected | whole surface open | -92.3 ± 7.7 | 11 | 8 of 11 | 0 of 11 |
| `shiold` | archived transplant | pocket required | -109.0 ± 1.8 | 1 | 1 of 1 | 1 of 1 |

A pose that satisfies the mutagenesis and keeps ADP and Mg in place does exist, so the nucleotide does not forbid the published mechanism. It is simply not preferred. Given the free choice the epitope went elsewhere in all 11 clusters, and the two scores overlap within one standard deviation, so the scores themselves decide nothing.

The third run is the one to take away. The archived receptor, given the identical restraints, the identical protocol and the identical 1542 atoms, returns a single cluster holding 184 of the 200 selected models at -109.0 ± 1.8. It buries all three mutagenesis residues, covers the whole Walker A loop 55 to 61 and the Walker B aspartate 161, and scores 22 units better with a quarter of the spread of the corrected receptor. By every usual sign of a good docking result, the broken receptor gives the better answer, and that answer is the published hypothesis.

A mis-built nucleotide site does not add noise. It manufactures a convergent, high scoring, apparently excellent result that agrees with whatever hypothesis the restraints encode. This is how the archived conclusion arose, and it is the reason the acceptance test above exists. Part of the explanation is measurable. The transplanted nucleotide is jammed 25 heavy atom contacts deeper into the protein than the co-folded one, 97 against 72, which is the same clash the test rejects, and it leaves the mouth of the pocket free for a partner to fill.

The DefA side of the free run is reproducible and the PtkA side is not. DefA residues 94, 95, 96 and 149 to 157 lie in the interface in at least half the clusters, with Asn95 in 11 of 11, Tyr150 in 10 of 11 and Glu152 in 9 of 11. On PtkA only residue 38 survives that test. The clusters favour PtkA 22 to 43 and 185 to 214, which touches the activator groove rather than the nucleotide site, but they do not agree closely enough to name a site.

## What stands and what does not

The receptor error, its cause and its correction stand, and so does the test that anybody can rerun on any candidate. The activator footprint is now measured rather than transferred, and residues 1 to 5 are out of it. The claim that DefA displaces TkmA does not stand, because two decoys do the same and there is no steric overlap to do it with. The claim that DefA binds the PtkA N terminus does not stand, because that segment has no reproducible position across replicate predictions of the kinase alone. Neither the interface of Shi et al. nor the one predicted here is corroborated by this calculation.

What this leaves is a well defined epitope on DefA and an unresolved site on PtkA. The epitope is worth testing directly, by mutating the PtkA residues that recur in the restrained clusters, 35, 38 and 42, and asking whether DefA still inhibits. That is an experiment, and no further calculation substitutes for it.

## Methods

| Method | Principle | Role here | Reference |
| --- | --- | --- | --- |
| Boltz-2 | prediction of a complex from sequence | receptor construction and the co-folding tests | [Passaro et al. (2025)](https://doi.org/10.1101/2025.06.14.659707), a preprint |
| AlphaFold 3 | prediction of a complex from sequence | archived models, scored with the same test | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |
| HADDOCK3 | flexible docking, the surfaces move where they touch | blind docking against the new receptor | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| ClusPro | rigid shape fitting | blind docking, submitted by hand | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | blind docking, submitted by hand | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |

Every Boltz-2 run used seed 1, 2 or 3, five diffusion samples, ten recycling steps and `use_potentials`. Diffusion samples from one seed share a trunk and are not independent trials, so the counts above are over models, not over independent draws, and the Fisher tests treat them as independent, which they are not. The two DefA systems and the two chain control have three seeds each. The two decoys have one seed each, so the decoy comparison rests on 5 models apiece and is the weakest number quoted here. Every co-folding run used full length PtkA, residues 1 to 237, and only the docking receptor is truncated. The inputs are in `docking/boltz`.

DefA carries its catalytic Fe in every co-folding run reported here. It is held by Cys90, His132 and His136 ([UniProt P94462](https://www.uniprot.org/uniprotkb/P94462)) and was absent from every archived run.

HADDOCK3 runs blind with `ranair`, 10000 rigid body models and 400 taken forward, against three receptors that differ only in coordinates, the new one with ADP and Mg, the same coordinates without them for servers that strip hetero atoms, and the archived transplant truncated to the same residues, 14 to 216, and the same 1542 atoms. ADP and Mg sit in chain A as residues 300 and 301, because HADDOCK3 counts a separate chain as a separate molecule and then fails to find the parameters for it. The configurations are in `docking/haddock`. The web server submissions are described in `docking/upload/README.txt`.

## Contents

| Path | What it holds |
| --- | --- |
| `structures/ptka` | the receptor, the three surfaces and their provenance |
| `structures/defa` | the AlphaFold model of DefA used as the ligand |
| `docking/boltz` | the Boltz-2 inputs and the job script |
| `docking/haddock` | the three HADDOCK3 configurations and their receptors |
| `docking/upload` | the files for ClusPro and HDOCK, and what to ask for |
| `docking/af3` | the AlphaFold Server job file |
| `results/holo` | the co-folding models, by seed |
| `scripts` | the Python that measures everything stated above |
| `scripts/backbone_spread.py` | the per residue spread across replicate models |
| `archive` | the previous approach, and `archive/NOTE.md` on why it was replaced |

## Limits

The statistics are weaker than the counts suggest, because five diffusion samples from one seed are not five independent trials. A proper test would use one number per seed and five to ten seeds in every arm, compared by an exact rank test. The decoy arms have one seed each. No calculation here measures binding or inhibition. Co-folding returns a structure and a confidence, neither of which is an affinity. The activator reference is a homology placement from a *Staphylococcus aureus* chimera, not a *B. subtilis* structure. The TkmA construct is a free 29 residue peptide whereas every Firmicute crystal structure fuses the activator to the kinase, which makes it easier to dislodge in a calculation than it would be in a cell. No experimental structure of PtkA exists, so the receptor is a model throughout, and the test it passes is agreement with a homologue at 43.6 per cent identity.
