# Docking iron free DefA to PtkA

 DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA.

| Method | Principle | What was submitted | Where it runs | Reference |
| --- | --- | --- | --- | --- |
| ClusPro | rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control. Used a second time to relax the 30 HDOCK models of those same three inputs, see Step 11d | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | 4 jobs, 5 models each: each sequence with and without ADP and Mg | the cluster Arrhenius | a preprint only |
| AlphaFold 3 | prediction of the complex from the two sequences | 2 jobs, 5 models each: the plain sequence with and without ADP and Mg | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

## Contents

| Path | What it holds |
| --- | --- |
| `defa_ptka_docking.ipynb` | every step as cells with one task in each |
| `structures` | PtkA, the DefA control and the two docked shapes, `ocs90` and `cys90p`. Each shape holds the file the servers read, ending `_dock.pdb`, and `ocs90` holds a second one ending `_dock_cys90.pdb`, the same coordinates with residue 90 as a plain cysteine, for the methods that cannot read OCS |
| `results` | the models of each docking job, with their scores in `contacts.txt`. The AlphaFold 3 models are the `.cif` files the server wrote, which Step 11b.4 converts |
| `af3` | the job file `af3_jobs.json` for the AlphaFold Server |
| `scripts` | the Python helpers the steps call |
| `jobs.txt` | which job was submitted where, and when |
| `boltz` | the Boltz-2 job scripts and the log |
| `known_hosts` | the public key of the Arrhenius login node |

## The sulfonated cysteine

Both shapes come from the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), where they differ in the oxidation of Cys90. In `cys90p` Cys90 is unchanged. In `ocs90` it is oxidised to sulfonic acid, the residue OCS. ClusPro, AF3 and HADDOCK have no parameters for it and receive the `_dock_cys90.pdb` copies, in which residue 90 is plain cysteine. HDOCK keeps OCS. Boltz-2 builds it from a modification line. A third input, the control, is the AlphaFold model of DefA docked as it comes, with no simulation behind it. It tests whether the simulation changed the answer.

## Result

Each number counts the models that cover the activator site of PtkA, the surface where its activator TkmA binds. PtkA and TkmA are proteins of *Bacillus subtilis* ([UniProt P96716](https://www.uniprot.org/uniprotkb/P96716)), and no crystal of them together exists. The site is therefore inferred from a different organism. [PDB 2VED](https://www.rcsb.org/structure/2VED) is the crystal of the homologous pair CapA1 and CapB of *Staphylococcus aureus*, solved by [Olivares-Illana et al. (2008)](https://doi.org/10.1371/journal.pbio.0060143), in which the activator domain of CapA1 is bound to the kinase CapB. CapB of 2VED is 226 residues and PtkA is 237. They align over 225 columns with 98 identities, which is 43.6 per cent, so the two are homologues and not merely similar in fold. The AlphaFold model of PtkA was then superposed on the CapB kinase domain of that crystal, 202 alpha carbon pairs at 0.82 A, and the CapA1 footprint was read off in PtkA numbering as 41 residues.

CapB Tyr225, the tyrosine that sits in the active site of the neighbouring subunit of the ring, maps onto PtkA Tyr228, the autophosphorylation site measured by [Mijakovic et al. (2003)](https://doi.org/10.1093/emboj/cdg498).

[`structures/ptka/reference`](structures/ptka/reference), the crystal itself, [`2ved.pdb`](structures/ptka/reference/2ved.pdb). [`align.py`](structures/ptka/reference/align.py) aligns the two sequences and gives the identity above. It is a global alignment in the sense of [Needleman and Wunsch (1970)](https://doi.org/10.1016/0022-2836(70)90057-4), scored with the BLOSUM62 matrix of [Henikoff and Henikoff (1992)](https://doi.org/10.1073/pnas.89.22.10915) and with gaps charged once for opening and again per residue, the three state recursion of [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9). The penalties are 11 to open and 1 to extend, which are the defaults of BLAST for this matrix. [`superpose.py`](structures/ptka/reference/superpose.py) fits the model on the crystal and gives the 202 pairs and the 0.82 A. [`probe2ved.py`](structures/ptka/reference/probe2ved.py) reads the footprints off the fitted structure. The result and its checks are written out in [`structures/ptka/ptka_sites.txt`](structures/ptka/ptka_sites.txt), which holds all four surfaces with the reason for each residue list, and the lists are repeated in [`scripts/contacts.py`](scripts/contacts.py), which scores the models. The site is never measured on PtkA itself. A model is scored against four surfaces of PtkA and takes the verdict of the one it covers most.

| Method | `ocs90` | `cys90p` | control |
| --- | --- | --- | --- |
| HDOCK | 7 of 10 | 9 of 10 | 10 of 10 |
| ClusPro | 5 of 10 | 9 of 10 | 9 of 10 |
| HADDOCK | 8 of 10 | 9 of 10 | 5 of 10 |
| Boltz-2 | 4 of 5 | 5 of 5 | no such input |
| AlphaFold 3 | cannot build OCS | 1 of 5 | no such input |

The three shape methods return ten models, Boltz-2 returned five and the AlphaFold 3 server returns five and offers no setting. The two Boltz-2 columns also come from separate jobs with different random seeds, neither recorded, so the row reads as two results and not as a comparison between the two chemistries.

A heavy atom is any atom that is not hydrogen. Docking servers return models without hydrogens, so every distance here is measured between heavy atoms. Eight of the ten HDOCK models of the `ocs90` shape hold a pair of heavy atoms from the two proteins closer than 2 A, as do 8 of 10 for `cys90p` and 7 of 10 for the control. The closest such pair in the `ocs90` models is Thr34 of PtkA to Glu15 of DefA at 1.41 A. Two heavy atoms that are not bonded keep about 3 A apart, so these models are not physical at the atom level, and their contact counts rest in part on atoms that are too close. ClusPro, HADDOCK and Boltz-2 hold no such pair, and AlphaFold 3 holds one in 2 of 5 models of the run without the nucleotide. Cell 12.1b of the notebook gives the counts.

Step 11d refines all thirty HDOCK models with HADDOCK, energy minimisation with no restraints. Every overlap goes away, and the closest pair between the chains becomes 2.3 A or more. No model changes its verdict. The atom contacts fall by about a third, from 94 to 190 pairs down to 75 to 130 in the `ocs90` job, and 69 to 91 % of the residue pairs survive. So the overlaps are an artefact of rigid fitting, the HDOCK rows of the table above rest on contact counts about a third too high, and the sites themselves are unchanged.

The models do not form two families. Step 12.5 compares whole interfaces by the fraction of common contacts and groups the 120 models: 66 groups at a cutoff of 0.4, the two largest being 20 models of Boltz-2 and 10 of AlphaFold 3, each from one method alone. The median fraction between two methods is zero in every pair, and zero within HDOCK, ClusPro and HADDOCK as well. The largest value across methods, 0.86, is between ClusPro and HADDOCK, which crosses the pairing that the half threshold suggests. The methods agree on a region of PtkA and not on a way of sitting on it.

The four do not agree on a placement. The verdict names the region of PtkA with the largest number of contacted residues, so a model counted as activator site may touch only a few of them. No PtkA residue reaches half the models of three of the four methods. HDOCK and HADDOCK share residues 38, 217, 222 and 228. ClusPro and Boltz-2 share residues 1 to 4, 6 and 7. The two pairs share nothing. Cell 12.4 of the notebook gives the lists and says what the half threshold leaves out.

AlphaFold 3 does not place DefA there. It puts DefA on PtkA 87 to 96 in 5 of 5 models, with a confidence in the pair of 0.69 to 0.72, and of 0.78 to 0.81 when ADP and Mg are added. The [AlphaFold 3 documentation](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md) calls 0.6 to 0.8 "a gray zone where predictions could be correct or incorrect," so neither run is a confident prediction.

Neither site is settled. Both rest on calculation. The PtkA residues that Shi et al. name come from their own docking, and the DefA mutations they measured show that binding is lost without showing where the partner sat. Step 12 of the notebook gives the full comparison and the reading of it.

## Three complexes in water

A docking model is a still picture. Step 13 simulates three of them with GROMACS and CHARMM36m, 100 ns each at 310.15 K, to ask which interfaces hold when both proteins move.

| Run | Placement |
| --- | --- |
| `cplx_haddock` | the refined HDOCK model with the best HADDOCK score, minus 155.9, on the activator site |
| `cplx_boltz` | the Boltz-2 model with the largest activator site interface, 19 residues of PtkA |
| `cplx_af3` | the AlphaFold 3 placement on PtkA 87 to 96, which no docking program gives |

All three carry the same atoms, PtkA 1 to 232 and DefA 1 to 160 with a plain Cys90, so they differ in the placement alone. A run that holds does not make a placement right, since at most one of the three can be the complex. A run that falls apart rejects one.

The three runs were submitted on 10 December 2026 as jobs 6447560, 6447562 and 6447563. Their results are not in this repository yet.

## How to run

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/maria-lagerholm/defa-ptka-docking/blob/main/defa_ptka_docking.ipynb)

Click the badge, then "Copy to Drive". Add three Colab secrets with "Notebook access" switched on, and run the cells from the top. The text above each cell says what it does, the text below it describes the result.

| Secret | Value |
| --- | --- |
| `CLUSTER_USER` | your Arrhenius user name |
| `ACCOUNT` | your GPU project account |
| `ROOT` | your run folder, such as `/nobackup/proj/disk/your_project/defa-ptka` |

| First line of a cell | Where it runs |
| --- | --- |
| `%%cluster` | on the login node of Arrhenius |
| `%%gpu` | on a GPU node of Arrhenius |
| anything else | in Colab |

Step 1 opens the SSH connection and asks for your password and the verification code from your phone. Skip it unless you run Boltz-2 or HADDOCK. Skip Step 3 unless a new molecular dynamics run has produced new cluster centres.

ClusPro, HDOCK and the AlphaFold Server are driven by hand in a browser. The lists under cells 5.6, 6.3 and 11b.2 say what to upload and what to download. Give no restraints, because the residues in question are the claim under test. All results are already in `results`, so these steps can be skipped when reading that run.
