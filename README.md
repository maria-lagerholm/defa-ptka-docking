# Docking iron free DefA to PtkA

Three docking methods applied to the same pair of proteins, and their results set side by side. DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA, and whether it covers the ATP pocket.

| Method | Principle | Where it runs |
| --- | --- | --- |
| ClusPro | rigid shape fitting | web browser |
| HDOCK | template search, then rigid fitting | web browser |
| Boltz-2 | prediction from the two sequences | the cluster Arrhenius |

The three rest on different principles, so a site found by all three is not the product of one shared assumption. A site found by one method only is a property of that method until another finds it too.

## Contents

| Path | What it holds |
| --- | --- |
| `defa_ptka_docking.ipynb` | every step: the files to upload, the scoring, the cluster commands and the comparison |
| `structures` | PtkA, the DefA control and the cluster representatives of three models |
| `results` | the models of each docking job, with their scores in `contacts.txt` |
| `scripts` | the Python helpers the steps call |
| `jobs.txt` | the record of which job was submitted where, and when |
| `known_hosts` | the public key of the Arrhenius login node |

## The sulfonated cysteine

Cys90 of DefA is oxidised to sulfonic acid in the main model, written as the residue OCS. ClusPro accepts only the 20 standard amino acids and rejects it, so ClusPro receives the copies ending in `_dock_cys90.pdb`, in which residue 90 is plain cysteine. HDOCK keeps OCS and receives the `_dock.pdb` files. Boltz-2 never sees a structure, so the oxidation reaches it as a modification line in the input.

The substitution does not touch the interface. The two files hold the same atoms at the same coordinates apart from the three sulfonate oxygens: the largest shift of a shared atom is 0.0 A. The residue is buried, with 200 DefA atoms within 10 A of OD1, against 34 for the tail end Gly160. In all ten HDOCK models of cluster 1, residue 90 lies 8.1 to 21.5 A from the nearest PtkA atom, and a contact needs about 4 A.

## How to run

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/maria-lagerholm/defa-ptka-docking/blob/main/defa_ptka_docking.ipynb)

The notebook runs in Google Colab. The two web servers are driven by hand; Boltz-2 runs on Arrhenius over one SSH connection.

### Have ready

1. Your phone with the app that gives the Arrhenius verification code. Needed for Boltz-2 only.
2. Three values: your Arrhenius user name, your GPU project account, and your project folder under `/nobackup/proj/disk/`.

### Launch

3. Click the "Open In Colab" badge above.
4. Click "Copy to Drive" at the top. You now work in your own copy.

### Setup

5. Click the key in the left bar of Colab. Add three secrets and switch on "Notebook access" for each:

| Name | Value |
| --- | --- |
| `CLUSTER_USER` | your Arrhenius user name |
| `ACCOUNT` | your GPU project account |
| `ROOT` | your run folder, such as `/nobackup/proj/disk/your_project/defa-ptka` |

   Secrets are stored in your Google account. They are not part of the notebook, and nobody else sees them.
6. Run the Setup cell. It prints the four paths it will use.

### Step 1: connect

7. Run the first cell of Step 1. It only defines the connection.
8. Run the cell `connect()`. Type your Arrhenius password, then the verification code from your phone.
9. The cell prints the name of the login node. Run the next cell, which defines `run_step` and `fetch_boltz`.

   Skip Step 1 if you are working on the ClusPro and HDOCK results alone.

### Steps 2 to 4: the files and the scoring

10. Run Step 2. It writes the server copies and counts the atoms of every structure.
11. Skip Step 3 unless a new molecular dynamics run has produced new cluster centres.
12. Run Step 4. It scores two placements whose answers are known: the tyrosine tail of the neighbouring subunit must score as the substrate site with 9 residues, the activator domain as the activator site with 27. A script that cannot name two known answers should not be trusted with an unknown one.

### Steps 5 and 6: the two web servers

13. Run the first cell of Step 5. It prints the job table and sends `cluspro_upload.zip` to your computer.
14. Unpack it, open [cluspro.org](https://cluspro.org) and submit the seven jobs. Type A in the receptor chain box and B in the ligand chain box. Give no restraints: the residues in question are the claim under test.
15. An e mail arrives for each job after some hours. Download the ten Balanced models of each into a folder named after the job, put the folders in one zip, and run the upload cell of Step 5.
16. Do the same for Step 6 at [hdock.phys.hust.edu.cn](http://hdock.phys.hust.edu.cn), which takes four jobs and about 30 min each. Record what the server says about templates. The four folders of the run of 1 December 2026 are already in `results`, so this step can be skipped when reading that run.

### Step 7: score the server models

17. Run Step 7. It scores every model by the same rule and writes `contacts.txt` into each folder.
18. Read the two interface lists before the verdict. They show where DefA landed with no assumption made. `OTHER SITE` is not a failure.

### Steps 8 to 11: Boltz-2 on the cluster

19. Run Step 8 once. It installs Miniforge, PyTorch and Boltz-2 on a GPU node, which takes about ten minutes. The last line must end in `True NVIDIA GH200 120GB`.
20. Run Step 9. It writes the four inputs, uploads them, and submits the batch job. The run takes about seven minutes, plus the download of the model parameters on the first run.
21. Run Step 10 to watch the queue. The job is finished when `squeue` shows nothing and the message file ends with `Number of failed examples: 0`.
22. Run Step 11 to fetch the models and score them.

### Step 12: compare

23. Run Step 12. It prints one row for each job: how many models put a residue of the ATP pocket in the interface, whether the best ranked model does, how many touch Lys59, and how many put the DefA tail 156 to 160 in the pocket.

### Coming back later

24. Colab forgets everything when the session ends. Open your copy from Google Drive, run the Setup cell, and continue from the step you had reached. Run the three cells of Step 1 again first if you need the cluster.

### If something fails

| What you see | What to do |
| --- | --- |
| `connect()` stops with TIMEOUT | wrong password or code; run the cell again |
| `Control socket connect ... No such file` | the connection has closed; run `connect()` again |
| ClusPro reports "error on local system" | the file holds a residue the server does not know; upload the `_dock_cys90.pdb` copy |
| `torch.cuda.is_available()` prints False | the wrong version of torch was installed; run Step 8 again |
