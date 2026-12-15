# Docking iron free DefA to PtkA

DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA.

| Method | Principle | What was submitted | Where it runs | Reference |
| --- | --- | --- | --- | --- |
| ClusPro | rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | 3 jobs, 10 models each: `ocs90`, `cys90p` and the control. Used a second time to relax the 30 HDOCK models of those same three inputs, see Step 11d | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | 4 jobs, 5 models each: each sequence with and without ADP and Mg | the cluster Arrhenius | a preprint only |
| AlphaFold 3 | prediction of the complex from the two sequences | 2 jobs, 5 models each: the plain sequence with and without ADP and Mg | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

 `ocs90` and `cys90p` are cluster representatives of two simulations in the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), alike except that Cys90 is oxidised to the residue OCS in the first. The control is the AlphaFold model of DefA with no simulation behind it, which asks whether the simulation changed the answer. The two methods that read a sequence take no structure, so they have no control.

ClusPro, AlphaFold 3 and HADDOCK have no parameters for OCS and receive the `_dock_cys90.pdb` copy of `ocs90`, in which residue 90 is a plain cysteine. HDOCK keeps OCS. Boltz-2 builds it from a modification line.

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

## Results

The activator site of PtkA, the surface where its activator TkmA binds, takes 74 of the 120 models, against 5 for the ATP pocket and 2 for the substrate site. AlphaFold 3 goes elsewhere, to PtkA 87 to 96 beside the ATP pocket, in 9 of its 10 models. Neither site is established, and the methods that reach the activator site do not agree on a placement within it.

A model is given a site only when a quarter of the PtkA residues it touches lie in that site. A quarter and not a half, because a model touches 8 to 35 residues of PtkA while the substrate site has 9 open residues and the ATP pocket 12, so a half would put those two sites out of reach for 42 and 14 of the 120 models. `scripts/threshold_check.py` measures it. The other 39 models are reported as unassigned rather than forced onto the nearest named surface, because the three known surfaces cover 57 of the 232 residues of PtkA. Grouping the models by the patch they cover, with no list of sites, finds a patch of 13 models from three methods over residues 22 to 38, 72 to 74 and 227 to 232 that belongs to no named surface. Step 12.6 of the notebook gives it.

Step 13 simulates `cplx_haddock`, `cplx_boltz` and `cplx_af3` with GROMACS and CHARMM36m, 100 ns each at 310.15 K, to ask which interfaces hold when both proteins move.

None of the three comes apart. The two chains stay about 0.16 nm apart for the whole 100 ns in every run, so no placement is rejected. They differ in what the interface does.

| Run | Contacts, first 5 ns | Contacts, last 20 ns | DefA moved on PtkA |
| --- | --- | --- | --- |
| `cplx_haddock` | 676 | 299 | 1.41 nm |
| `cplx_boltz` | 925 | 901 | 0.66 nm |
| `cplx_af3` | 405 | 366 | 0.98 nm |

`cplx_boltz` keeps its interface. `cplx_haddock` loses more than half its contacts and DefA slides to another part of the same surface, so the placement HADDOCK scored best is not the one that survives. The complex stays at least 1.99 nm from its own image across the wall of the box in every frame of all three runs, so none of this is a box artefact. Step 13.4 of the notebook gives the figure, the fold of each protein, the box check and the limits of reading it this way.

Read residue by residue, the three runs are three different interfaces. No PtkA residue is held for more than half the frames in all three, and only Arg13 in two of them. `cplx_haddock` keeps 16 of its 20 held residues inside the activator site. `cplx_boltz` spreads over 29 residues from one end of PtkA to the other. `cplx_af3` holds only nine, and three of them are Thr88, Thr91 and Phe94, which Shi et al. 2024 name as the pocket, so the one method that disagreed with the rest is the one whose placement a simulation supports.

One result cuts the other way. Two thirds of the DefA residues that `cplx_boltz` holds lie at 1 to 58, the piece a yeast truncation says is not needed, so the filter of Step 12.3b would drop the pose that the simulation likes best. Step 13.5 sets out both readings.

Six replicates were started on 15 December 2026, two per complex, differing from their parents only in the starting velocities. They will say whether the ranking above is a result or one trajectory's accident.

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


ClusPro, HDOCK and the AlphaFold Server are done in a browser. The lists under cells 5.6, 6.3 and 11b.2 say what to upload and what to download. 
