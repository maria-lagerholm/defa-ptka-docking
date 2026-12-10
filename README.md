# Docking iron free DefA to PtkA

Five docking programs applied to the same pair of proteins, and their results set side by side. DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA, and whether it covers the ATP pocket.

| Method | Principle | Where it runs | Reference |
| --- | --- | --- | --- |
| ClusPro | rigid shape fitting | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | the cluster Arrhenius | a preprint only |
| AlphaFold 3 | prediction of the complex from the two sequences | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

The five rest on three principles. A site found under all three is not the product of one shared assumption. Boltz-2 and AlphaFold 3 share a principle, and here they disagree with each other.

## Contents

| Path | What it holds |
| --- | --- |
| `defa_ptka_docking.ipynb` | every step as cells with one task in each |
| `structures` | PtkA, the DefA control and the two docked shapes, `ocs90` and `cys90p` |
| `results` | the models of each docking job, with their scores in `contacts.txt`. The AlphaFold 3 models are the `.cif` files the server wrote, which Step 11b.4 converts |
| `af3` | the job file `af3_jobs.json` for the AlphaFold Server |
| `scripts` | the Python helpers the steps call |
| `jobs.txt` | which job was submitted where, and when |
| `boltz_rerun` | the job script and the log of the Boltz-2 rerun, job 6443683, with the user name, the account and the project folder replaced |
| `known_hosts` | the public key of the Arrhenius login node |

## The sulfonated cysteine

Two shapes of iron free DefA are docked. Both come from the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), where they differ in the oxidation of Cys90 alone. In `cys90p` Cys90 is unchanged. In `ocs90` it is oxidised to sulfonic acid, the residue OCS. ClusPro and HADDOCK have no parameters for it and receive the `_dock_cys90.pdb` copies, in which residue 90 is plain cysteine. HDOCK keeps OCS. AlphaFold 3 cannot build it and runs the plain sequence.

Boltz-2 builds it from a modification line, and the entry of OCS is wrong for this in two ways. It marks OD2 as a leaving atom, and Boltz-2 drops leaving atoms when it builds a modified residue into a chain, so the first run of 20 November 2026 modelled a sulfinate. It is also the neutral acid, charge zero with a hydrogen on OD2, where the simulation uses the sulfonate at minus one, and Boltz-2 reads the formal charge of every atom. `scripts/make_oc3.py` writes a corrected entry, OC3, with the oxygen kept and the charge set, and the two jobs were rerun with it on 10 December 2026 as job 6443683. All ten models now carry the three oxygens at minus one.

What Boltz-2 builds from that entry is still not a sulfonate in shape. Its sulfur to oxygen bonds run 1.31 to 1.69 A and its oxygen to sulfur to oxygen angles 86 to 150 degrees, against about 1.44 A and about 113 degrees in a sulfonate, and 1.40 to 1.48 A and 109 to 120 degrees in the file that carries the geometry of the simulation. The atoms and the charge are right and the local shape is not, so a distance measured from one of these oxygens is worth little, and whether the placements depend on the distortion is untested. Step 9.2b builds the entry, Step 11.4 measures what came back, and `boltz_rerun` holds the job script and the log.

How close residue 90 comes to PtkA depends on the method, where a contact needs 4 A. In the ten HDOCK models of the `ocs90` shape it never reaches that, lying 5.9 to 20.3 A away, and its oxygens 8.1 to 20.3 A. In the ten HADDOCK models the closest is 4.5 A and in the ten ClusPro models 4.4 A, so it reaches no interface there either. It does in the Boltz-2 jobs, in 4 of 5 models without the nucleotide and 3 of 5 with it. Three of those models bring a sulfonate oxygen within 4 A of PtkA, in each case against the first residue Met1, two at its backbone nitrogen, 3.86 and 3.83 A, and one at the carbon CG of its side chain, 2.54 A. A carbon is no partner for a charged oxygen, so none is read as an attraction. In the ten HDOCK models the nearest oxygen stays beyond 8.1 A. The side chain of residue 90 has an open surface of 7.5 Å², against 144.6 Å² for Gly160 at the free end of the tail. Cell 2.3 of the notebook gives the table.

## What came out

Each number is the count of models whose verdict is the activator site.

| Method | `ocs90` | `cys90p` | control |
| --- | --- | --- | --- |
| HDOCK | 7 of 10 | 9 of 10 | 10 of 10 |
| ClusPro | 5 of 10 | 9 of 10 | 9 of 10 |
| HADDOCK | 8 of 10 | 9 of 10 | 5 of 10 |
| Boltz-2 | 4 of 5 | 5 of 5 | no such input |
| AlphaFold 3 | cannot build OCS | 1 of 5 | no such input |

Four programs, covering all three principles, give the verdict activator site in most models. The one exception is ClusPro on the `ocs90` shape, where half the models give it. AlphaFold 3 names another site.

Eight of the ten HDOCK models of the `ocs90` shape hold a pair of heavy atoms from the two proteins closer than 2 A, as do 8 of 10 for `cys90p` and 7 of 10 for the control. The closest such pair in the `ocs90` models is Thr34 of PtkA to Glu15 of DefA at 1.41 A. Two heavy atoms that are not bonded keep about 3 A apart, so these models are not physical at the atom level, and their contact counts rest in part on atoms that are too close. ClusPro, HADDOCK and Boltz-2 hold no such pair, and AlphaFold 3 holds one in 2 of 5 models of the run without the nucleotide. Cell 12.1b of the notebook gives the counts.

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
