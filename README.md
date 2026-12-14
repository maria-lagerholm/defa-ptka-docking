# Docking iron free DefA to PtkA

DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA.

Everything is run from one notebook. This page says what was submitted, what is in the repository and how to run it again. The results and the reading of them are in the notebook, where each step prints its own numbers.

| Method | Principle | What was submitted | Where it runs | Reference |
| --- | --- | --- | --- | --- |
| ClusPro | rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control. Used a second time to relax the 30 HDOCK models of those same three inputs, see Step 11d | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | 4 jobs, 5 models each: each sequence with and without ADP and Mg | the cluster Arrhenius | a preprint only |
| AlphaFold 3 | prediction of the complex from the two sequences | 2 jobs, 5 models each: the plain sequence with and without ADP and Mg | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

Three inputs go to the three shape methods. `ocs90` and `cys90p` are cluster representatives of two simulations in the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), alike except that Cys90 is oxidised to the residue OCS in the first. The control is the AlphaFold model of DefA with no simulation behind it, which asks whether the simulation changed the answer. The two methods that read a sequence take no structure, so they have no control.

ClusPro, AlphaFold 3 and HADDOCK have no parameters for OCS and receive the `_dock_cys90.pdb` copy of `ocs90`, in which residue 90 is a plain cysteine. HDOCK keeps OCS. Boltz-2 builds it from a modification line. Only two of the five methods therefore ever see the sulfonate, so across all five the comparison that holds is shape against shape.

## Contents

| Path | What it holds |
| --- | --- |
| `defa_ptka_docking.ipynb` | every step as cells with one task in each, and every result |
| `structures` | PtkA, the DefA control and the two docked shapes, `ocs90` and `cys90p`. Each shape holds the file the servers read, ending `_dock.pdb`, and `ocs90` holds a second one ending `_dock_cys90.pdb`, the same coordinates with residue 90 as a plain cysteine |
| `structures/ptka/reference` | PDB 2VED and the scripts that carried the four PtkA surfaces over from it, with the result in `ptka_sites.txt`. Step 4 of the notebook explains it |
| `results` | the models of each docking job, with their scores in `contacts.txt`. The AlphaFold 3 models are the `.cif` files the server wrote, which Step 11b.4 converts |
| `af3` | the job file `af3_jobs.json` for the AlphaFold Server |
| `scripts` | the Python helpers the steps call |
| `jobs.txt` | which job was submitted where, and when |
| `boltz` | the Boltz-2 job scripts and the log |
| `known_hosts` | the public key of the Arrhenius login node |

## What came out

Four methods of three kinds put DefA on the activator site of PtkA, the surface where its activator TkmA binds, in most models of every input. AlphaFold 3 puts it elsewhere, on PtkA 87 to 96 beside the ATP pocket, in all ten of its models. Neither site is established, and the four that agree on the region do not agree on a placement within it.

The numbers and the reading of them are in the notebook. Step 12 compares the five methods, Step 12.3b tests the models against the truncation experiment of Shi et al., and the closing cell weighs the two sites against each other.

Three of the placements were then put in water. Step 13 simulates `cplx_haddock`, `cplx_boltz` and `cplx_af3` with GROMACS and CHARMM36m, 100 ns each at 310.15 K, to ask which interfaces hold when both proteins move. All three carry the same atoms, so they differ in the placement alone. The runs were submitted on 10 December 2026 as jobs 6447560, 6447562 and 6447563, and their results are not in this repository yet.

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
