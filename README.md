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
| `known_hosts` | the public key of the Arrhenius login node |

## The sulfonated cysteine

Two shapes of iron free DefA are docked. Both come from the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), where they differ in the oxidation of Cys90 alone. In `cys90p` Cys90 is unchanged. In `ocs90` it is oxidised to sulfonic acid, the residue OCS. ClusPro and HADDOCK have no parameters for it and receive the `_dock_cys90.pdb` copies, in which residue 90 is plain cysteine. HDOCK keeps OCS. AlphaFold 3 cannot build it and runs the plain sequence.

Boltz-2 was asked to build it from a modification line, and it returned the residue without OD2. The chemical dictionary of OCS marks that oxygen as a leaving atom, and Boltz-2 drops leaving atoms when it builds a modified residue into a chain. Both oxidised Boltz-2 jobs therefore model a sulfinate, one oxygen short. They still show where Boltz-2 puts DefA, and they say nothing about the oxidation. Step 11.4 of the notebook measures this. The input has not been corrected and the jobs have not been rerun.

How close residue 90 comes to PtkA depends on the method, where a contact needs 4 A. In the ten HDOCK models of the `ocs90` shape it never reaches that, lying 5.9 to 20.3 A away, and its oxygens 8.1 to 20.3 A. In the ten HADDOCK models the closest is 4.5 A and in the ten ClusPro models 4.4 A, so it reaches no interface there either. It does in each oxidised Boltz-2 job, in 2 of 5 models. No sulfonate oxygen touches PtkA in any of the 20 models that carry one. The side chain of residue 90 has an open surface of 7.5 Å², against 144.6 Å² for Gly160 at the free end of the tail. Cell 2.3 of the notebook gives the table.

## What came out

Each number is the count of models whose verdict is the activator site.

| Method | `ocs90` | `cys90p` | control |
| --- | --- | --- | --- |
| HDOCK | 7 of 10 | 9 of 10 | 10 of 10 |
| ClusPro | 5 of 10 | 9 of 10 | 9 of 10 |
| HADDOCK | 8 of 10 | 9 of 10 | 5 of 10 |
| Boltz-2 | 5 of 5 | 5 of 5 | no such input |
| AlphaFold 3 | cannot build OCS | 1 of 5 | no such input |

Four programs, covering all three principles, give the verdict activator site in most models. The one exception is ClusPro on the `ocs90` shape, where half the models give it. AlphaFold 3 names another site.

The four do not agree on a placement. The verdict names the region of PtkA with the largest number of contacted residues, so a model counted as activator site may touch only a few of them. No PtkA residue reaches half the models of three of the four methods. HDOCK and HADDOCK share residues 38, 217, 222 and 228. ClusPro and Boltz-2 share residues 1 to 4, 6 and 7. The two pairs share nothing. Cell 12.4 of the notebook gives the lists and says what the half threshold leaves out.

AlphaFold 3 does not place DefA there. It puts DefA on PtkA 87 to 96 in 5 of 5 models, with a confidence in the pair of 0.69 to 0.72, and of 0.78 to 0.81 when ADP and Mg are added. The [AlphaFold 3 documentation](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md) calls 0.6 to 0.8 "a gray zone where predictions could be correct or incorrect," so neither run is a confident prediction.

Neither site is settled. Both rest on calculation. The PtkA residues that Shi et al. name come from their own docking, and the DefA mutations they measured show that binding is lost without showing where the partner sat. Step 12 of the notebook gives the full comparison and the reading of it.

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
