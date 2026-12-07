# Docking iron free DefA to PtkA

Five docking programs applied to the same pair of proteins, and their results set side by side. DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA, and whether it covers the ATP pocket.

| Method | Principle | Where it runs | Reference |
| --- | --- | --- | --- |
| ClusPro | rigid shape fitting | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | the cluster Arrhenius | a preprint only |
| AlphaFold 3 | prediction of the complex from the two sequences | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

The five programs rest on three principles.

Rigid shape fitting keeps both proteins stiff. The program slides and turns one against the other in millions of placements, scores each by how well the surfaces meet, and keeps the best. HDOCK adds a first step. It searches the known structures for a complex of similar proteins and uses it as a guide when it finds one.

Flexible docking lets the side chains, and some backbone, move where the two proteins touch. It tests whether the answer of the rigid programs survives when the surfaces can adapt. HADDOCK normally uses contacts that the user supplies. We supply none, so it picks random patches of the two surfaces.

Prediction from the two sequences uses a trained network and no structure at all. The network writes out the complex directly. Boltz-2 and AlphaFold 3 are two such networks, trained separately by different groups.

A site found under all three principles is not the product of one shared assumption. A site found by one program only is a property of that program until another finds it too. Boltz-2 and AlphaFold 3 share a principle, so they do not count as two independent answers, and here they disagree with each other.

## Units and words

Every unit and special word of this page is explained here once.

| Unit | Meaning |
| --- | --- |
| A or Å | ångström, a length. 1 A is 0.1 nm. Structure files and docking programs use it. |
| Å² | square ångström, an area. A square with sides of 1 A. |

| Word | Meaning |
| --- | --- |
| docking | a calculation that places two proteins against each other to find where they bind. |
| rigid docking | docking in which both proteins keep their shape and only their position changes. |
| receptor, ligand | the two partners of a docking. Here PtkA is the receptor and DefA the ligand. |
| model | one placement of DefA on PtkA that a method proposes. Each job gives several, ranked from best to worst. |
| contact | two atoms, one from each protein, that lie within 4 A of each other. |
| open surface | the area of a residue that a water molecule can touch. Large for a residue on the outside, near zero for one inside. |
| interface | all residues of the two proteins that are in contact. |
| ATP pocket | the hollow of PtkA that holds ATP, the molecule from which the kinase takes a phosphate group. |
| substrate site | the place on PtkA where the tyrosine tail of the next PtkA molecule lies to receive a phosphate group. |
| activator site | the place on PtkA where its activator protein TkmA binds. |
| Lys59 | a lysine in the ATP pocket of PtkA. A model that touches it reaches deep into the pocket. |
| control | a job whose input is the plain AlphaFold model of DefA, for comparison. |
| shape | the centre of the largest cluster of a simulation, the form DefA holds most of the time. |
| tail, loose ends | residues 151 to 160 and 1 to 4 of DefA, which move freely in the simulations. |
| AlphaFold | a program that predicts the fold of a protein from its sequence. |
| ClusPro, HDOCK | two web servers for rigid docking. |
| HADDOCK | a program for flexible docking. It runs on the cluster. |
| Boltz-2, AlphaFold 3 | two programs that predict the structure of a complex from the sequences alone. |
| ipTM, pLDDT | two scores of confidence that Boltz-2 and AlphaFold 3 give their own models. Higher is more confident. |
| OCS | the code for cysteine sulfonic acid, cysteine with three oxygen atoms on its sulfur. |
| ADP, Mg | adenosine diphosphate and a magnesium ion, which sit in the ATP pocket of a kinase. |
| PDB file | a text file with the positions of all atoms of a structure. |

## Contents

| Path | What it holds |
| --- | --- |
| `defa_ptka_docking.ipynb` | every step as cells with one task in each, namely the files to upload, the scoring, the cluster commands and the comparison |
| `structures` | PtkA, the DefA control and the cluster representatives of three models |
| `results` | the models of each docking job, with their scores in `contacts.txt` |
| `af3` | the job file `af3_jobs.json` that is uploaded to the AlphaFold Server |
| `scripts` | the Python helpers the steps call |
| `jobs.txt` | the record of which job was submitted where, and when |
| `known_hosts` | the public key of the Arrhenius login node |

## The sulfonated cysteine

Cys90 of DefA is oxidised to sulfonic acid in the main model, written as the residue OCS. ClusPro accepts only the 20 standard amino acids and rejects it, so ClusPro receives the copies ending in `_dock_cys90.pdb`, in which residue 90 is plain cysteine. HDOCK keeps OCS and receives the `_dock.pdb` files. HADDOCK has no parameters for OCS either, so it receives the same `_dock_cys90.pdb` copies as ClusPro. Boltz-2 receives the sequence of DefA as letters and no structure. The letter at position 90 stays C, for cysteine. Three extra lines in the input file tell Boltz-2 to build the oxidised residue OCS at position 90 in place of plain cysteine. The AlphaFold Server offers a fixed list of modified residues, and cysteine sulfonic acid is not on it, so AlphaFold 3 runs the plain sequence only.

Residue 90 lies inside the protein.

| Residue | Where it lies | Open surface |
| --- | --- | --- |
| Gly160, the free end of the tail | outside, in the water | 144.6 Å² |
| Residue 90, side chain alone (the sulfur and its three oxygens) | inside | 1.1 Å² |

The side chain of residue 90 has about one hundredth of the open surface of Gly160. Water cannot reach it, and PtkA cannot touch it either.

The script `scripts/surface.py` computes these numbers from `structures/ocs90/defa_ocs90_cluster1_dock.pdb`, and cell 2.4 of the notebook runs it. It uses the rolling ball method of [Shrake and Rupley (1973)](https://doi.org/10.1016/0022-2836%2873%2990011-9) as built into the Python package Biopython.

In the ten HDOCK models of the `ocs90` shape, residue 90 lies 5.4 to 17.5 A from the nearest PtkA atom, while a contact needs about 4 A.

## What came out

Each number is the count of models whose verdict is the activator site. Every input is docked with the loose ends, residues 1 to 4 and 151 to 160, and without them.

| Method | `ocs90`, with ends | `ocs90`, without | `cys90`, with ends | `cys90`, without | control, with ends | control, without |
| --- | --- | --- | --- | --- | --- | --- |
| HDOCK | 8 of 10 | 9 of 10 | 9 of 10 | 8 of 10 | 10 of 10 | 9 of 10 |
| ClusPro | 8 of 10 | 9 of 10 | 9 of 10 | 8 of 10 | 9 of 10 | 8 of 10 |
| HADDOCK | 8 of 10 | not run | 10 of 10 | not run | 5 of 10 | not run |
| Boltz-2 | 5 of 5 | 4 of 5 | 5 of 5 | 4 of 5 | no such input | no such input |
| AlphaFold 3 | cannot build OCS | cannot build OCS | 1 of 5 | 0 of 5 | no such input | no such input |

Four programs, covering all three principles, put DefA on the activator site. AlphaFold 3 does not. With whole DefA it puts DefA on the stretch of PtkA from residue 87 to 96 in 5 of 5 models, with a confidence in the pair of 0.69 to 0.72. Step 12 of the notebook gives the full comparison and the reading of it.

## How to run

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/maria-lagerholm/defa-ptka-docking/blob/main/defa_ptka_docking.ipynb)

The notebook runs in Google Colab. ClusPro, HDOCK and the AlphaFold Server are driven by hand in a browser. Boltz-2 and HADDOCK run on Arrhenius over one SSH connection.

### Have ready

1. Your phone with the app that gives the Arrhenius verification code. It is needed for Boltz-2 only.
2. Three values, namely your Arrhenius user name, your GPU project account, and your project folder under `/nobackup/proj/disk/`.

### Launch

3. Click the "Open In Colab" badge above.
4. Click "Copy to Drive" at the top. You now work in your own copy.

### Setup

5. Click the key in the left bar of Colab. Add three secrets and switch on "Notebook access" for each.

| Name | Value |
| --- | --- |
| `CLUSTER_USER` | your Arrhenius user name |
| `ACCOUNT` | your GPU project account |
| `ROOT` | your run folder, such as `/nobackup/proj/disk/your_project/defa-ptka` |

   Secrets are stored in your Google account. They are not part of the notebook, and nobody else sees them.
6. Run the five Setup cells, one at a time, with the play button or Shift+Enter.

### How the notebook is built

Every cell does one task. The text above a cell says what it does. The text below it describes the result. The first line of a cell says where it runs.

| First line | Where the cell runs |
| --- | --- |
| `%%cluster` | on the login node of Arrhenius |
| `%%gpu` | on a GPU node of Arrhenius |
| anything else | in Colab |

### Step 1, connect

7. Run the cells 1.1 to 1.3. They only define the connection.
8. Run the cell 1.4, `connect()`. Type your Arrhenius password, then the verification code from your phone.
9. The cell prints the name of the login node. Run the cells 1.5 to 1.8.

   Skip Step 1 if you are working on the ClusPro and HDOCK results alone.

### Steps 2 to 4, the files and the scoring

10. Run Step 2. It writes the server copies and counts the atoms of every structure. Cell 2.3 writes a second copy of every DefA file without the loose ends, residues 5 to 150 only. Every shape is docked with and without the ends, following [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169).
11. Skip Step 3 unless a new molecular dynamics run has produced new cluster centres. The shapes in `structures` are the centres of the five joined runs of each model, clustered on the core. One shape of each model is docked, the centre of its largest cluster.
12. Run Step 4. It scores two placements whose answers are known. The tyrosine tail of the neighbouring subunit must score as the substrate site with 9 residues, and the activator domain as the activator site with 27. A script that cannot name two known answers should not be trusted with an unknown one.

### Steps 5 and 6, the two web servers

13. Run the cells 5.1 to 5.5. The last one prints the job table and sends `cluspro_upload.zip` to your computer.
14. Follow the list under 5.6. Submit the six jobs at [cluspro.org](https://cluspro.org) with A in the receptor chain box and B in the ligand chain box. Give no restraints, because the residues in question are the claim under test.
15. An e mail arrives for each job after some hours. Download the ten Balanced models of each into a folder named after the job, put the folders in one zip, and run the cells 5.7 and 5.8.
16. Do the same for Step 6 at [hdock.phys.hust.edu.cn](http://hdock.phys.hust.edu.cn), which takes six jobs and about 30 min each. Record what the server says about templates. The six folders are already in `results`, so this step can be skipped when reading that run. The jobs of the `ocs90` and `cys90` shapes are from 7 December 2026 and use the shapes of the five joined runs.

### Step 7, score the server models

17. Run Step 7. It scores every model by the same rule and writes `contacts.txt` into each folder.
18. Read the two interface lists before the verdict. They show where DefA landed with no assumption made. `OTHER SITE` is not a failure.

### Steps 8 to 11, Boltz-2 on the cluster

19. Run the five cells of Step 8 once. They install Miniforge, PyTorch and Boltz-2 on a GPU node, which takes about ten minutes. The last cell must print a line that ends in `True NVIDIA GH200 120GB`.
20. Run Step 9. It writes the four inputs, uploads them, and submits the batch job. The run takes about seven minutes, plus the download of the model parameters on the first run.
21. Run Step 10 to watch the queue. The job is finished when `squeue` shows only its heading and the message file ends with `Number of failed examples: 0`.
22. Run Step 11 to fetch the models and score them.

### Step 11b, AlphaFold 3 on its web server

AlphaFold 3 is the published method that predicts a complex from the sequences ([Abramson et al., 2024](https://doi.org/10.1038/s41586-024-07487-w)). Run cell 11b.1, which writes `af3_jobs.json` with four jobs. Upload that file at [alphafoldserver.com](https://alphafoldserver.com) after signing in with a Google account, submit the four drafts and download the results as the list under 11b.2 says. Then run cells 11b.3 and 11b.4. The server cannot build the oxidised Cys90, so these jobs use the plain sequence.

### Step 11c, HADDOCK on the cluster

HADDOCK is a docking program that lets the two proteins move where they touch ([van Zundert et al., 2016](https://doi.org/10.1016/j.jmb.2015.09.014)). It runs on Arrhenius and needs the Miniforge install of Step 8. Run the cells 11c.1 to 11c.5 to install it and submit the three jobs, which take about 25 min each. Then run 11c.6 and 11c.7 to fetch and score the ten best models of each job.

### Step 12, compare

23. Run Step 12. It prints one row for each job. The row gives how many models put a residue of the ATP pocket in the interface, whether the best ranked model does, how many touch Lys59, and how many put the DefA tail 156 to 160 in the pocket.

### Coming back later

24. Colab forgets everything when the session ends. Open your copy from Google Drive, run the Setup cells, and continue from the cell you had reached. Run the cells of Step 1 again first if you need the cluster.
