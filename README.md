# Docking iron free DefA to PtkA

DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA.

The aim is to stop DefA inhibiting PtkA. A molecule that covers the place DefA uses leaves the kinase working, so the ATP pocket and the TkmA activator site must stay clear.

How far the AlphaFold 3 complex meets that requirement is measured in Step 12.8 and the answer is partial. DefA buries 125 Å² of the 838 Å² of solvent accessible surface the ATP pocket presents, 94 Å² of it on Arg10, 21 Å² on Asn14 and 10 Å² on Thr88. The other 13 residues of the pocket stay fully solvent accessible, among them the Walker A loop Gly56 to Thr61 with the catalytic Lys59, the Walker B Asp161, and Asn215 and Gly216. The activator site keeps all 3164 Å² of its surface. Asn14 lies 1.99 Å from the transplanted nucleotide, so the overlap touches the pocket proper and not only its outside. Buried area is not activity, and nothing here measures whether ATP still binds, whether TkmA still activates, or whether the kinase still works, so the effect of that overlap is unknown.

Shi et al. predict otherwise, writing that Asn95 of DefA "interacted with the head group of bound ADP" and that Tyr150 interacted with "Thr19, Phe94, and ADP". On that model a peptide covering the DefA site would sit over the nucleotide and the requirement could not be met. Their own measurements are hard to square with that picture. DefA mini is residues 59 to 155 and so carries Asn95, Tyr150 and Glu152, yet it binds PtkA without inhibiting it, and PtkA carrying a mutation of the catalytic lysine in that pocket "was fully capable of interacting with DefA". Those two results separate binding from inhibition. They do not locate the interface and they do not rule out binding beside the pocket, so they weaken their model without supporting ours. Neither pose has been placed by an experiment.

The patch to target first is PtkA 87 to 96. AF 3 returns it in 9 of its 10 models, it survives 100 ns in water in all three simulations, and it holds Thr88, Thr91 and Phe94, three of the four PtkA residues [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) name. Those four come from their own docking on AF 2 models, where "Tyr150 interacted with Thr19, Phe94, and ADP, while Glu152 interacted with Thr88 and Thr91, on the loop covering the active site of PtkA", so they are a calculation and not a measurement. The Boltz-2 complex starts from a different placement and still comes to hold Phe94 and Glu96 in all three of its runs, which are the only PtkA residues held in every run of two complexes. Boltz-2 and AlphaFold 3 are not independent, so that is weak support and it comes from the force field rather than from either network. It is also two residues out of the 11 and 8 the two complexes hold throughout, and on the DefA side the two hold 26 and 14 residues with none in common, so the two interfaces stay different.

The activator site is the second candidate and rests on weaker evidence. HDOCK, ClusPro and HADDOCK put DefA there, and none of the three repeats one interface in four or more of its models. The simulated HADDOCK complex stays on that site and slides within it in two runs of three.

A binder taken from DefA should be DefA 59 to 155, the fragment Shi et al. call DefA mini, and it should stop at 155. That fragment already does both halves of the job. It binds PtkA in a yeast two hybrid assay, and it "was also unable to inhibit PtkA phosphorylation reaction in vitro", because inhibition needs the C-terminal helix at 156 to 160 and binding does not. Keep Asn95, Tyr150 and Glu152, since "all three point mutations abolished the ability of DefA to interact with PtkA in vivo". One caution comes from the simulations of DefA alone, where the rigid core runs 5 to 62 and 68 to 150. A cut at 59 removes most of the first rigid segment, so whether DefA mini holds its shape on its own is untested and is the next thing to simulate.

What the measurement shows about DefA does not carry to a peptide. DefA leaves 13 of the 16 pocket residues untouched because of how DefA is shaped, and a peptide bound on the same patch may reach into the pocket, since Arg10 and Asn14 lie in both. Every design has to be measured the same way before it is called non inhibiting.

The patch reads as a flat strip rather than a pocket, which sets what the peptide has to do. `scripts/patch_pocket.py` measures it in Step 12.8. The dip is our own index and has not been tested on structures whose pockets are known, so the shape conclusion is provisional and the buried areas are the firmer part of this paragraph. DefA buries 378 Å² of the 554 Å² the patch exposes, and 689 Å² of PtkA in all, so the patch carries 55 per cent of the interface. Its dip, the share of the surroundings within 8 Å that is protein, is 0.78 against 0.73 for the whole exposed surface of PtkA and 0.81 for the ATP pocket, so the strip is barely more concave than the protein at large. Phe94 alone buries 163 Å² and has the lowest dip of the ten at 0.54, with Glu96 next at 0.57. The peptide therefore has to carry the pocket that takes Phe94, and it has to win the rest of its contact along its length, because there is no cavity to sink into. The whole interface is small at 689 Å², against 1084 Å² for the HADDOCK complex and 1512 Å² for the Boltz-2 one, so affinity has to come from a well matched strip rather than from area.

No experiment here places DefA on PtkA. No model of any method reproduces any of the four contacts Shi et al. name, the two reproducible interfaces share a fraction of common contacts of only 0.13, and a complex that holds for 100 ns can still be wrong. PtkA 87 to 96 is the first target to test, not a settled site.

| Method | Principle | What was submitted | Where it runs | Reference |
| --- | --- | --- | --- | --- |
| ClusPro | rigid shape fitting | 3 jobs of 10 models, `ocs90`, `cys90p` and the control | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | 3 jobs of 10 models, `ocs90`, `cys90p` and the control | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | 3 jobs of 10 models, `ocs90`, `cys90p` and the control. Used a second time to relax the 30 HDOCK models of those same three inputs, see Step 11d | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | 4 jobs of 5 models, each sequence with and without ADP and Mg | the cluster Arrhenius | [Passaro et al. (2025)](https://doi.org/10.1101/2025.06.14.659707), a preprint |
| AlphaFold 3 | prediction of the complex from the two sequences | 2 jobs of 5 models, the plain sequence with and without ADP and Mg | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

 `ocs90` and `cys90p` are the shapes of two sets of five joined simulations in the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), alike except that Cys90 is oxidised to the residue OCS in the first. A shape is the centre of the largest cluster, the form DefA holds most of the time. The control is the AlphaFold model of DefA with no simulation behind it, which asks whether the simulation changed the answer. The two methods that read a sequence take no structure, so they have no control.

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
| `jobs.txt` | which job was submitted where |
| `boltz` | the Boltz-2 job scripts and the log |
| `known_hosts` | the public key of the Arrhenius login node |

## Results

### The short answer

Of five methods, only the two that read a sequence produce an interface they
repeat. Boltz-2 gives the same one in 15 of its 20 models and AlphaFold 3 in 9
of its 10. HDOCK, ClusPro and HADDOCK produce no group of four models that
agree, so they contribute no reproducible answer.

The two answers overlap on PtkA and differ in how DefA lies on it. Seven of the
ten PtkA residues of the AlphaFold 3 footprint, Arg10, Gln12, His90, Phe94,
Leu95, Glu96 and Asn119, are also in the Boltz-2 footprint of 22 residues. What differs is which residue
of DefA sits against which residue of PtkA, which is why the fraction of common
contacts between them reaches only 0.13.

The one experiment that bears on a placement argues against the AlphaFold 3
answer. No model of that interface brings Asn95, Tyr150 or Glu152 of DefA into
contact, and each of those three mutations abolishes binding
([Shi et al. 2024](https://doi.org/10.1073/pnas.2321890121)). The Boltz-2
interface brings one of them in 4 of its 15 models, which does not confirm it.

So the Boltz-2 interface is the only one the mutagenesis does not argue
against. That is not evidence that it is right, and it does not exclude the
AlphaFold 3 interface either, because the experiment measures loss of binding
and loss of inhibition and never locates the interface. No model of any method
reproduces any of the four contacts the paper names, and the simulations of
Step 13 keep every complex in contact for 100 ns, so they reject nothing.

### Where the two differ

The two footprints share PtkA Arg10, Gln12, His90, Phe94, Leu95, Glu96 and
Asn119. Pro87, Thr88 and Thr91 are in the AlphaFold 3 footprint alone, and
residues 1 to 9 with Asn97, Thr98, Glu112, Gln113, Val115 and Ile131 in the
Boltz-2 footprint alone. Thr88 and Thr91 are also two of the
four PtkA residues Shi et al. name from their own docking, and both fall in the
AlphaFold 3 footprint alone.

All 120 models are grouped by the interface they make, using the fraction of common contacts of [Rodrigues et al. (2012)](https://doi.org/10.1002/prot.24078). `scripts/pose_families.py` does the grouping in Step 12.2 of the notebook.

A contact is a pair of residues, one from PtkA and one from DefA, with any two of their heavy atoms within 5 A, the distance the paper takes from the CAPRI criteria. Every model has a set of such pairs, which is its interface written as a list.

The fraction of common contacts, fcc, compares two models. Count the pairs both models have and divide by the number of pairs in the first model. An fcc of 1 means every contact of the first model is also made by the second, and 0 means they share no pair at all. The value depends on which model is taken first, and the paper keeps that, writing that "the asymmetric matrix approach was chosen for all subsequent work". Two models are paired by both numbers, the larger against `clust_cutoff` and the smaller against `clust_cutoff` times `strictness`.

A group of models that are all the same interface is a cluster, and a group must hold at least `min_population` models to count as one. A model in no cluster is either alone or in a group of two or three, which means its interface was repeated by no model or by one or two, and not that the model is bad.

Every setting comes from that paper. The cutoff is 0.75, which the authors reached by trying 0.5 to 0.9 on six complexes and writing that "these observations suggest that a threshold between 0.7 and 0.8 and empirically 0.75 is the most suitable for generic application of FCC clustering". The minimum population is 4, the default of their own algorithm, whose last step runs until the remaining models "have nearest-neighbor lists shorter than a predefined minimum cluster size threshold (default 4)". The strictness factor is 0.75.

The same group now uses a lower value. HADDOCK3 sets `clust_cutoff` to 0.60 in [clustfcc/defaults.yaml](https://github.com/haddocking/haddock3/blob/main/src/haddock/modules/analysis/clustfcc/defaults.yaml), and [Reys et al. (2024)](https://doi.org/10.1002/prot.26789) write that "the models are then clustered based on the FCC (clustfcc) using a 0.6 cutoff (default)". That sentence names the value and gives no reason for it, and we have found no paper that argues for 0.60 as the 2012 paper argues for 0.75, so the older value is the only one with a published justification.

Rodrigues et al. apply these settings to the output of one run of one program. Pooling five programs is our own analysis, so the clusters say which interfaces recur across this set of 120 models.

Two clusters come out. One holds 15 of the 20 Boltz-2 models across all four of its inputs, the other 9 of the 10 AlphaFold 3 models. The remaining 96 models fall in groups below the population threshold of four, 84 of them alone and 12 in six pairs, so HDOCK, ClusPro and HADDOCK produce no group that counts as a cluster. Two of the six pairs put a HADDOCK model with an HDOCK model of the same DefA shape, two pair HDOCK models of different shapes, one pairs two ClusPro models of different shapes, and one pairs two HADDOCK models of one job. A pair is two models and stays below the threshold of four. A docking program returns ten best guesses for each input and is built to make them different from one another, so these three disagree with themselves. Their best models may still be right, and this test does not judge them.

The two clusters are different interfaces. The largest fcc between any model of one and any model of the other is 0.13. Each comes from a single program, so neither is agreement between programs.

Boltz-2 and AlphaFold 3 are also not independent of each other. Boltz-1, the model Boltz-2 is built from, writes that "At a high level, Boltz-1 follows the general framework and architecture presented by Abramson et al. [2024]" and that "For the model architecture and training, we started by reproducing AlphaFold3", and it trains on "all PDB structures released before 2021-09-30 (same training cut-off date as AlphaFold3)" ([Wohlwend et al. 2024](https://doi.org/10.1101/2024.11.19.624167)). Boltz-2 is its successor from the same group ([Passaro et al. 2025](https://doi.org/10.1101/2025.06.14.659707)). Both are preprints. The two share an architecture, a training set and a cutoff date, so where they agree they may be repeating one answer rather than confirming it, and where they disagree, as here, the disagreement is not between two schools of method.

Neither cluster sits mainly on a named surface. The agreed footprint of the Boltz-2 cluster is 22 residues of PtkA, 5 of them in the activator site and 1 in the ATP pocket. The AlphaFold 3 cluster agrees on 10 residues, 2 of them in the ATP pocket. `scripts/shared_residues.py` measures this in Step 12.4. The three named surfaces are listed in `structures/ptka/ptka_sites.txt`, carried over from [PDB 2VED](https://www.rcsb.org/structure/2VED) ([Olivares-Illana et al. 2008](https://doi.org/10.1371/journal.pbio.0060143)), and they cover 61 of the 237 residues of PtkA. The file holds a fourth entry, the tyrosine cluster, which is the set of autophosphorylation sites and not a surface a partner covers.

2VED is a chimera of the activator domain CapA1 and the kinase CapB2 of *Staphylococcus aureus*, crystallised as an octamer with ADP and Mg bound. Its kinase domain is the structural equivalent of PtkA. [`structures/ptka/reference/align.py`](structures/ptka/reference/align.py) aligns the two sequences, 225 columns and 43.6 per cent identity, and writes the residue map `cmap.json`. [`structures/ptka/reference/superpose.py`](structures/ptka/reference/superpose.py) superposes the AlphaFold model of PtkA on CapB over those pairs, dropping pairs beyond 3.0 Å until 202 alpha carbons fit at an RMSD of 0.82 Å, and then moves each partner of CapB into the frame of PtkA. The third column says which partner and gives the cutoff that turns it into a list of residues.

| Site of PtkA | Residues | Where it comes from |
| --- | --- | --- |
| ATP pocket | Arg10, Met11, Asn14, Ser52, Pro55, Gly56, Glu57, Gly58, Lys59, Ser60, Thr61, Asp83, Thr88, Asp161, Asn215, Gly216 | the ADP and Mg of [2VED](https://www.rcsb.org/structure/2VED) chain A, every PtkA residue within 4.5 Å of them, from 1.99 Å at Asn14 to 4.31 Å at Met11 |
| substrate site | Cys54, Pro55, Lys59, Asp83, Arg85, Lys86, Pro163, Pro164, Leu166, Ala167, Gln194 | the C-terminal tyrosine tail of the neighbouring subunit in the octamer, 2VED chain B residues 215 to 228, every PtkA residue within 4.5 Å of it |
| activator site | Met1, Ala2, Leu3, Arg4, Lys5, Ile16, Asn25, Gln28, Tyr29, Thr31, Ile32, Asn35, Ile36, Thr61, Thr62, Val182, Ile185, Ser187, Gly188, Lys189, Thr190, Glu191, Lys192, Ala195, Ala196, Lys199, Leu209, Leu210, Gly211, Ala212, Ile213, Met214, Asn215, Gly216, Lys217, Leu219, Ser220, Lys221, Glu224, Tyr225 | the CapA1 activator domain, 2VED chain A residues 197 to 222, every CapB residue within 4.5 Å of it read in PtkA numbering |
| tyrosine cluster | Tyr225, Tyr227, Tyr228 | not from 2VED. Tyr228 is the autophosphorylation site measured by [Mijakovic et al. (2003)](https://doi.org/10.1093/emboj/cdg458), Tyr225 and Tyr227 from later work |

The mutagenesis of [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) bears on one of the two. None of the 9 AlphaFold 3 models brings Asn95, Tyr150 or Glu152 of DefA into the interface, against 4 of 15 in the Boltz-2 cluster, measured by `scripts/mutant_interface.py` in Step 12.5.

The test is one sided, for two reasons. It counts against a model only if the three mutations stop binding because those residues touch PtkA, and the experiment does not establish that; a mutation can also stop binding by unfolding DefA. And it cannot count for a model, because bringing one of the three residues into the interface is what a wrong model does by chance as readily as a right one, since 55 of the 120 models do it. So at best the experiment removes the AlphaFold 3 interface and leaves the other untested.


[Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) also show that the DefA fragment 59 to 155 still binds PtkA in a yeast two hybrid assay, so residues 1 to 58 are not needed for a detectable interaction. That does not show those residues make no contact when the whole protein binds, so no model is removed on account of it. Step 12.6 reports the share instead. Across all 120 models a mean of 0.31 of the DefA interface lies on residues 1 to 58 and 18 models put more than half there, none of them in either cluster.

Step 13 simulates `cplx_haddock`, `cplx_boltz` and `cplx_af3` with GROMACS and CHARMM36m, 100 ns each at 310.15 K, to ask which interfaces hold when both proteins move. Each complex is run three times from the same coordinates with different starting velocities, so nine runs in all, and a result that appears in one run alone is an accident of that trajectory.

No complex separates. The two chains stay 0.16 to 0.17 nm apart for the whole 100 ns in all nine runs, so no placement is rejected. The three differ in what the interface does. `scripts/interface_trace.py` measures every number in the table below.

Each complex was run three times, so each cell below holds three numbers, one for the first run and one for each of its two replicates, in that order.

| Complex | Contacts, last 20 ns | DefA moved on PtkA | PtkA residues held in all three runs |
| --- | --- | --- | --- |
| `cplx_haddock` | 299, 482, 527 | 1.41, 0.86, 1.69 nm | 7 |
| `cplx_boltz` | 703, 849, 867 | 0.77, 3.99, 1.90 nm | 11 |
| `cplx_af3` | 366, 666, 502 | 0.98, 0.92, 0.72 nm | 8 |

`cplx_af3` is the only complex whose DefA stays within 1.0 nm of its starting place in all three runs. `cplx_boltz` buries the most surface, 703 to 867 pairs against 299 to 666 for the other two, and moves in two runs of three. `cplx_haddock` moves in two runs of three and keeps only 7 of about 20 residues, so the placement HADDOCK scored best is unsteady. Its first run loses more than half its contacts and neither replicate does, so that loss belongs to one trajectory.

The movement mixes two things and separates neither. DefA is measured after fitting the frame on the PtkA alpha carbons, and PtkA itself changes shape by 0.24 to 0.82 nm, so a change in PtkA shifts the number either way and the result is neither an upper nor a lower limit on how far DefA slid. The largest, 3.99 nm in `cplx_boltz_r2`, comes from the run in which PtkA changes most. Step 13.4 of the notebook gives the figure, the fold of each protein, the box check and the limits of reading it this way.

Read residue by residue with `scripts/contact_freq.py`, no PtkA residue is held in all nine runs. `cplx_haddock` keeps 11 to 16 of its held residues inside the activator site. `cplx_boltz` holds 11 to 19 residues, 5 of them in the activator site in each run, and keeps PtkA 1 to 10 in all three. `cplx_af3` holds 9 to 15, almost none in the activator site, and the eight it holds in all three runs include Thr91 and Phe94, which Shi et al. 2024 name as the pocket.

The two sequence methods come to share two residues of PtkA and no more. Phe94 and Glu96 are held in all three `cplx_boltz` runs and in all three `cplx_af3` runs, out of 11 residues held throughout by the first and 8 by the second, and no other residue is held throughout by two complexes. On the DefA side the two share nothing at all, 26 residues held in every `cplx_boltz` run against 14 in every `cplx_af3` run, with no residue in common. Two residues of one partner and none of the other is a partial overlap of contacts and not one interface reached from two starts.

The DefA side no longer argues against `cplx_boltz`. It holds 30, 30 and 34 DefA residues, of which 7, 7 and 9 lie at 1 to 58, so it binds mostly through the fragment 59 to 155 that the yeast assay shows is enough. `cplx_af3` puts the larger share there, 7 of 15, 10 of 18 and 10 of 20. That is a share and not a test, because the fragment experiment does not show that 1 to 58 makes no contact when the whole protein binds.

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
