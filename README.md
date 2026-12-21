# Docking iron free DefA to PtkA

DefA is the peptide deformylase of *Bacillus subtilis* (UniProt P94462), PtkA the tyrosine kinase (UniProt P96716). The question is where DefA binds on PtkA.

The aim is a peptide that binds PtkA and inhibits it, as DefA does. In *B. subtilis* the measured direction is that less kinase activity gives a better pellicle. [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) write that "high levels of PtkA activity are known to destabilize *B. subtilis* pellicle formation, which leads to higher sensitivity to oxidative stress", and their ΔdefA, *ptkA* overexpression and ΔptpZ strains all "exhibited less dry weight per pellicle compared with the wild type". Inhibition is therefore the wanted effect, so the ATP pocket and the TkmA activator site are surfaces the peptide has to reach and not surfaces to leave clear. An earlier version of this repository required both to stay clear and that requirement is withdrawn.

Inhibition is carried by the last five residues of DefA and binding is not. Shi et al. delete 156 to 160 alone and report that "DefA ΔCter did not inhibit PtkA in vitro", while DefA mini, residues 59 to 155, binds and "was also unable to inhibit PtkA phosphorylation reaction in vitro". They read the deleted piece as a copy of the activator helix, writing that the C-terminal tail of CapA "stabilizes the ATP binding site and increases the affinity of CapB for ATP", that "the C-terminal tail of DefA contains a similar α-helix but lacks the β-sheet" and that "the tight interaction of the DefA C-terminal α-helix with the ATP binding site of PtkA blocks access to TkmA, which normally activates PtkA". They call that a hypothesis and no experiment here or there measures it. A peptide built to inhibit must therefore carry the helix and reach one of those two surfaces.

The design does not transfer to *Escherichia coli* and the repository does not claim it. There the equivalent kinase Wzc phosphorylates Ugd on Tyr71 and that reaction raises the output of colanic acid, the polymer of the *E. coli* biofilm ([Grangeasse et al. 2003](https://doi.org/10.1074/jbc.M305134200), [Lacour et al. 2008](https://doi.org/10.1371/journal.pone.0003053)), so the same inhibition would lower biofilm rather than raise it. The architecture differs as well, since PtkA takes its activation domain from the separate protein TkmA while Wzc carries that domain in its own chain ([UniProt P76387](https://www.uniprot.org/uniprotkb/P76387/entry)), so in *E. coli* there is no activator to displace.

Measured against that aim, none of the three simulated complexes explains inhibition. Step 12.8 reports that in the AlphaFold 3 complex DefA buries 125 Å² of the 838 Å² the ATP pocket exposes, 94 Å² on Arg10, 21 Å² on Asn14 and 10 Å² on Thr88, while the activator site keeps all 3164 Å². The other 13 pocket residues stay fully exposed, among them the Walker A loop Gly56 to Thr61 with the catalytic Lys59, the Walker B Asp161, Asn215 and Gly216. Asn14 lies 1.99 Å from the transplanted nucleotide, so the overlap is the pocket itself and not its outside. Buried area does not measure activity, and whether ATP still binds and whether TkmA still activates are untested here.

`scripts/helix_to_sites.py` measures where the inhibitory helix lands. In no complex does DefA 156 to 160 reach the ATP pocket, the shortest heavy atom distance being 35.18 Å in `cplx_af3`, 15.06 Å in `cplx_boltz` and 15.54 Å in `cplx_haddock`, so none of the three reproduces the mechanism Shi et al. propose. Two of them do put the helix on the activator site, Glu159 to Arg4 at 3.34 Å in `cplx_boltz` and Glu159 to Lys192 at 2.64 Å in `cplx_haddock`, against 29.83 Å in `cplx_af3`. By that measurement `cplx_af3` is the placement furthest from inhibition and the other two are the placements that could block TkmA.

That measurement is the screening rule for every complex simulated from here. A placement goes forward only if DefA 156 to 160 comes within 4 Å of either surface. Two limits hold. The deletion shows the helix is needed for inhibition and not that it touches PtkA, so the rule assumes the hypothesis of Shi et al. The helix also has no fixed position in free DefA, so the distance is read from every frame and not from the docked coordinates alone. A distance alone does not say the contact is favourable. The closest pair is Glu159 OE1 to Lys192 NZ at 2.64 Å in `cplx_haddock`, a salt bridge, and Glu159 OE2 to the backbone oxygen of Arg4 at 3.34 Å in `cplx_boltz`, two oxygens that repel. A pose therefore goes forward only if the pair that meets the 4 Å cutoff is a hydrogen bond or a salt bridge, which leaves `cplx_haddock` and drops the other two.

[Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) predict otherwise, writing that Asn95 of DefA "interacted with the head group of bound ADP" and that "Tyr150 interacted with Thr19, Phe94, and ADP, while Glu152 interacted with Thr88 and Thr91, on the loop covering the active site of PtkA". On that model the DefA site and the nucleotide site are one, which is what the new aim asks for. Two of their own measurements bear on it. DefA mini is residues 59 to 155 and carries all three of those DefA residues, and it binds PtkA without inhibiting it, and PtkA with its catalytic lysine mutated "was fully capable of interacting with DefA". They account for the first by placing inhibition in the helix at 156 to 160 and binding in 59 to 155, which holds together if the contacts their docking draws at Asn95, Tyr150 and Glu152 leave the nucleotide site usable. Nobody has measured that. Neither result locates the interface, so neither decides between their pose and ours.

The segment to target first is PtkA 87 to 96. It is the contiguous stretch to design against and not the whole predicted interface. The AlphaFold 3 footprint holds 10 PtkA residues, 7 of them in 87 to 96 and the other 3 Arg10, Gln12 and Asn119. AF 3 returns that footprint in 9 of its 10 models, it holds for 100 ns in water in all three simulations, and 87 to 96 holds Thr88, Thr91 and Phe94, three of the four PtkA residues [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) name from the docking quoted above, which is a calculation and not a measurement. The Boltz-2 complex starts elsewhere and still comes to hold Phe94 and Glu96 in all three of its runs, the only PtkA residues held in every run of two complexes. Three measurements limit what that shows. Both complexes were simulated with the same force field, CHARMM36m, so the shared contacts are not independent support. It covers two residues of the 11 and 8 held throughout. On the DefA side the two complexes hold 26 and 14 residues with none in common. That segment carries binding. It meets the ATP pocket at Thr88 alone and the activator site nowhere, so a peptide that holds 87 to 96 and nothing more is the non inhibiting kind the withdrawn aim called for, and a peptide meant to inhibit has to add a second anchor on the activator site or deeper in the pocket.

The activator site is the second candidate. Its evidence is weaker and the aim now favours it, since it is the surface whose occupation would keep TkmA off the kinase. HDOCK, ClusPro and HADDOCK put DefA there and none of the three repeats one interface in four or more of its models. `cplx_haddock`, an HDOCK model refined by HADDOCK and not an independent HADDOCK docking, keeps DefA on that site in all three runs and moves it within the site in two of them.

A binder taken from DefA should start as DefA 59 to 160 and run to the end of the chain. It joins the two pieces the experiments separate, since 59 to 155 is the fragment [Shi et al.](https://doi.org/10.1073/pnas.2321890121) call DefA mini, which binds PtkA in a yeast two hybrid assay and "was also unable to inhibit PtkA phosphorylation reaction in vitro", and 156 to 160 is the helix whose deletion alone leaves binding and removes inhibition. Shi et al. built that construct and report that DefA 59 to 160 interacts with PtkA. It is 102 residues, a protein fragment and not yet a peptide, so shortening it is part of the design. Keep Asn95, Tyr150 and Glu152, since "all three point mutations abolished the ability of DefA to interact with PtkA in vivo". The caution is that the rigid core of DefA alone runs 5 to 62 and 68 to 150, so a cut at 59 removes most of the first segment and whether DefA 59 to 160 holds its shape is untested and is the next thing to simulate. The tail 151 to 160 moves most in the ten simulations of DefA alone, with a largest residue RMSF of 0.488 to 0.889 nm by Step 14b.10 of the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), so the helix the design depends on has no fixed position in the free protein.

By that measurement the patch is a flat strip and not a pocket, which sets what the peptide has to do. `scripts/patch_pocket.py` measures it in Step 12.8. DefA buries 378 Å² of the 554 Å² the patch exposes and 689 Å² of PtkA in all, so the patch carries 55 per cent of the interface. Its dip, the share of the surroundings within 8 Å that is protein, is 0.78 against 0.73 for the whole exposed surface of PtkA and 0.81 for the ATP pocket, so the strip is barely more concave than the protein at large. The dip is our own index, untested on structures whose pockets are known, so the shape result is provisional, while the areas are measured directly. Phe94 buries 163 Å² alone and has the lowest dip of the ten at 0.54, with Glu96 next at 0.57. The peptide therefore has to carry a pocket that takes Phe94 and make its remaining contacts along the strip. The whole interface is small, 689 Å² against 1084 Å² for `cplx_haddock` and 1512 Å² for the Boltz-2 complex, so affinity has to come from a well matched strip rather than from area.

No experiment here places DefA on PtkA, no model of any method reproduces any of the four contacts Shi et al. name, and a complex that holds for 100 ns can still be wrong. PtkA 87 to 96 is the first target to test, not a settled site. Inhibition is now the wanted effect, and no complex here produces it, so the surface that carries inhibition is still to be found.

| Method | Principle | What was submitted | Where it runs | Reference |
| --- | --- | --- | --- | --- |
| ClusPro | rigid shape fitting | 3 jobs of 10 models, `ocs90`, `cys90p` and the control | web browser | [Kozakov et al. (2017)](https://doi.org/10.1038/nprot.2016.169) |
| HDOCK | template search, then rigid shape fitting | 3 jobs of 10 models, `ocs90`, `cys90p` and the control | web browser | [Yan et al. (2020)](https://doi.org/10.1038/s41596-020-0312-x) |
| HADDOCK | flexible docking, the surfaces move where they touch | 3 jobs of 10 models, `ocs90`, `cys90p` and the control. Used a second time to relax the 30 HDOCK models of those same three inputs, see Step 11d | the cluster Arrhenius | [van Zundert et al. (2016)](https://doi.org/10.1016/j.jmb.2015.09.014) |
| Boltz-2 | prediction of the complex from the two sequences | 4 jobs of 5 models, each sequence with and without ADP and Mg | the cluster Arrhenius | [Passaro et al. (2025)](https://doi.org/10.1101/2025.06.14.659707), a preprint |
| AlphaFold 3 | prediction of the complex from the two sequences | 2 jobs of 5 models, the plain sequence with and without ADP and Mg | its own web server | [Abramson et al. (2024)](https://doi.org/10.1038/s41586-024-07487-w) |

`ocs90` and `cys90p` are the shapes of two sets of five joined simulations in the [molecular dynamics repository](https://github.com/maria-lagerholm/defa-ptka-md), alike except that Cys90 is oxidised to the residue OCS in the first. A shape is the centre of the largest cluster, the form that holds in most frames. The control is the AlphaFold model of DefA with no simulation behind it, which asks whether the simulation changed the answer. The two methods that read a sequence take no structure and so have no control. ClusPro and HADDOCK have no parameters for OCS and receive the `_dock_cys90.pdb` copy of `ocs90`, in which residue 90 is a plain cysteine. HDOCK keeps OCS. Boltz-2 builds it from a modification line. AlphaFold 3 reads sequence and takes no structure, so it has no oxidised input and no control.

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

### The two reproducible interfaces

Only Boltz-2 and AlphaFold 3 repeat an interface, each clustering within itself at the 0.75 cutoff, and although they share seven PtkA residues they lay DefA on them differently, so their largest fraction of common contacts across the two is 0.13. Models of different methods are therefore compared by the patch of PtkA they touch, with `scripts/patch_groups.py` in Step 12.3, which asks only where a model sits and not which residue pairs it makes. Two patches count as the same when the residues they share, over the residues in either, reach 0.5. That measure is written here and has no source. The grouping algorithm that follows it, in which the model with the most neighbours starts a group and takes its neighbours with it, is the one of [Rodrigues et al. (2012)](https://doi.org/10.1002/prot.24078).

### How the models were grouped

All 120 models are grouped by the interface they make, using the fraction of common contacts of [Rodrigues et al. (2012)](https://doi.org/10.1002/prot.24078). `scripts/pose_families.py` does the grouping in Step 12.2.

A contact is a pair of residues, one from PtkA and one from DefA, with any two heavy atoms within 5 A, the distance the paper takes from the CAPRI criteria. The set of such pairs is a model's interface written as a list. The fcc of two models is the pairs they share divided by the pairs in the first, so 1 means every contact of the first is made by the second and 0 means none. The value depends on which model is taken first, which the paper keeps, writing that "the asymmetric matrix approach was chosen for all subsequent work". Two models are paired by both numbers, the larger against `clust_cutoff` and the smaller against `clust_cutoff` times `strictness`. A group holding at least `min_population` models is a cluster. A model in no cluster is alone or in a group of two or three, which says its interface was repeated by at most two models and not that the model is bad.

Every setting comes from that paper. The cutoff is 0.75, which the authors reached by trying 0.5 to 0.9 on six complexes and writing that "these observations suggest that a threshold between 0.7 and 0.8 and empirically 0.75 is the most suitable for generic application of FCC clustering". The minimum population is 4, the default of their own algorithm, whose last step runs until the remaining models "have nearest-neighbor lists shorter than a predefined minimum cluster size threshold (default 4)". The strictness factor is 0.75. HADDOCK3 now sets `clust_cutoff` to 0.60 in [clustfcc/defaults.yaml](https://github.com/haddocking/haddock3/blob/main/src/haddock/modules/analysis/clustfcc/defaults.yaml), and [Reys et al. (2024)](https://doi.org/10.1002/prot.26789) write that "the models are then clustered based on the FCC (clustfcc) using a 0.6 cutoff (default)" without giving a reason, so 0.75 is the only value with a published justification. Rodrigues et al. apply these settings to one run of one program, so pooling five programs is our own analysis and the clusters say which interfaces recur across this set of 120 models.

The clustering returns two clusters, 15 Boltz-2 models across all four of its inputs and 9 of the 10 AlphaFold 3 models. The remaining 96 fall below the population threshold, 84 alone and 12 in six pairs. Two pairs put a HADDOCK model with an HDOCK model of the same DefA shape, two pair HDOCK models of different shapes, one pairs two ClusPro models of different shapes and one pairs two HADDOCK models of one job. A docking program returns ten models for each input and is built to make them different from one another, so for these three no model of a job repeats the interface of another model of that job. Their top scoring models may still be correct, and this test does not measure that. Each cluster comes from a single program, so neither is agreement between programs.

Boltz-2 and AlphaFold 3 are not independent of each other either. Boltz-1, the model Boltz-2 is built from, writes that "At a high level, Boltz-1 follows the general framework and architecture presented by Abramson et al. [2024]" and that "For the model architecture and training, we started by reproducing AlphaFold3", and it trains on "all PDB structures released before 2021-09-30 (same training cut-off date as AlphaFold3)" ([Wohlwend et al. 2024](https://doi.org/10.1101/2024.11.19.624167)). Boltz-2 is its successor from the same group ([Passaro et al. 2025](https://doi.org/10.1101/2025.06.14.659707)). Both are preprints. The two share an architecture, a training set and a cutoff date, so agreement between them may repeat one answer rather than confirm it, and their disagreement here is not a disagreement between two principles.

### The named surfaces of PtkA

Most of each footprint lies outside the named surfaces. The Boltz-2 footprint of 22 residues has 5 in the activator site and 1 in the ATP pocket, the AlphaFold 3 footprint of 10 has 2 in the ATP pocket, by `scripts/shared_residues.py` in Step 12.4. The surfaces are listed in `structures/ptka/ptka_sites.txt` and cover 61 of the 237 residues of PtkA.

They were carried over from [PDB 2VED](https://www.rcsb.org/structure/2VED) ([Olivares-Illana et al. 2008](https://doi.org/10.1371/journal.pbio.0060143)), a chimera of the activator domain CapA1 and the kinase CapB2 of *Staphylococcus aureus*, crystallised as an octamer with ADP and Mg bound, whose kinase domain is the structural equivalent of PtkA. [`align.py`](structures/ptka/reference/align.py) aligns the two sequences, 225 columns at 43.6 per cent identity, and writes the residue map `cmap.json`. [`superpose.py`](structures/ptka/reference/superpose.py) superposes the AlphaFold model of PtkA on CapB over those pairs, dropping pairs beyond 3.0 Å until 202 alpha carbons fit at an RMSD of 0.82 Å, then moves each partner of CapB into the frame of PtkA. The third column names that partner and the cutoff that turns it into a list of residues.

| Site of PtkA | Residues | Where it comes from |
| --- | --- | --- |
| ATP pocket | Arg10, Met11, Asn14, Ser52, Pro55, Gly56, Glu57, Gly58, Lys59, Ser60, Thr61, Asp83, Thr88, Asp161, Asn215, Gly216 | the ADP and Mg of 2VED chain A, every PtkA residue within 4.5 Å of them, from 1.99 Å at Asn14 to 4.31 Å at Met11 |
| substrate site | Cys54, Pro55, Lys59, Asp83, Arg85, Lys86, Pro163, Pro164, Leu166, Ala167, Gln194 | the C-terminal tyrosine tail of the neighbouring subunit in the octamer, 2VED chain B residues 215 to 228, every PtkA residue within 4.5 Å of it |
| activator site | Met1, Ala2, Leu3, Arg4, Lys5, Ile16, Asn25, Gln28, Tyr29, Thr31, Ile32, Asn35, Ile36, Thr61, Thr62, Val182, Ile185, Ser187, Gly188, Lys189, Thr190, Glu191, Lys192, Ala195, Ala196, Lys199, Leu209, Leu210, Gly211, Ala212, Ile213, Met214, Asn215, Gly216, Lys217, Leu219, Ser220, Lys221, Glu224, Tyr225 | the CapA1 activator domain, 2VED chain A residues 197 to 222, every CapB residue within 4.5 Å of it read in PtkA numbering |
| tyrosine cluster | Tyr225, Tyr227, Tyr228 | not from 2VED. Tyr228 is the autophosphorylation site measured by [Mijakovic et al. (2003)](https://doi.org/10.1093/emboj/cdg458), Tyr225 and Tyr227 from later work. It is a set of phosphorylation sites, not a surface a partner covers |

### What the experiments of [Shi et al. (2024)](https://doi.org/10.1073/pnas.2321890121) decide

None of the 9 AlphaFold 3 models brings Asn95, Tyr150 or Glu152 of DefA into the interface, against 4 of 15 in the Boltz-2 cluster, by `scripts/mutant_interface.py` in Step 12.5. Each of those three mutations abolishes binding.

The test is one sided. It counts against a model only if the mutations stop binding because those residues touch PtkA, which the experiment does not establish, since a mutation can also stop binding by unfolding DefA. It cannot count for a model, because bringing one of the three into the interface is what a wrong model does by chance as readily as a right one, 55 of the 120 models doing it. So the Boltz-2 interface is the one the mutagenesis does not argue against, which neither shows it is right nor excludes the other.

The same paper shows that DefA 59 to 155 still binds PtkA in a yeast two hybrid assay, so residues 1 to 58 are not needed for a detectable interaction. That does not show they make no contact when the whole protein binds, so no model is removed on account of it and Step 12.6 reports the share instead. Across the 120 models a mean of 0.31 of the DefA interface lies at 1 to 58, and the 18 models putting more than half there are in neither cluster.

### What the simulations show

Step 13 simulates `cplx_haddock`, `cplx_boltz` and `cplx_af3` with GROMACS and CHARMM36m, 100 ns each at 310.15 K, to ask which interfaces hold when both proteins move. Each complex is run three times from the same coordinates with different starting velocities, so nine runs in all, and a result that appears in one run alone belongs to that trajectory and not to the complex. Each cell below holds the three runs in that order, all from `scripts/interface_trace.py`.

| Complex | Contacts, last 20 ns | DefA moved on PtkA | PtkA residues held in all three runs |
| --- | --- | --- | --- |
| `cplx_haddock` | 299, 482, 527 | 1.41, 0.86, 1.69 nm | 7 |
| `cplx_boltz` | 703, 849, 867 | 0.77, 3.99, 1.90 nm | 11 |
| `cplx_af3` | 366, 666, 502 | 0.98, 0.92, 0.72 nm | 8 |

No complex separates. Over all 90009 saved frames of the nine runs the shortest distance between the chains never exceeds 0.256 nm, against the 0.4 nm `scripts/interface_trace.py` calls contact, so contact is read from every frame and not from the last 20 ns alone, and no placement is rejected. `cplx_af3` is the only complex whose DefA stays within 1.0 nm of its starting place in all three runs. `cplx_boltz` buries the most surface and moves in two runs of three. `cplx_haddock` moves in two runs of three and keeps only 7 of about 20 residues, so the refined HDOCK placement HADDOCK scored best does not keep its contacts, and the loss of more than half of them happens in its first run alone.

The movement mixes two things and separates neither. DefA is measured after fitting the frame on the PtkA alpha carbons, and PtkA itself changes shape by 0.24 to 0.82 nm, so a change in PtkA shifts the number either way and the result bounds the sliding neither above nor below. The largest, 3.99 nm in `cplx_boltz_r2`, comes from the run in which PtkA changes most. Step 13.4 gives the figure, the fold of each protein, the box check and the limits of reading it this way.

Read residue by residue with `scripts/contact_freq.py`, no PtkA residue is held in all nine runs. `cplx_haddock` keeps 11 to 16 of its held residues inside the activator site. `cplx_boltz` holds 11 to 19 residues, 5 of them in the activator site in each run, and keeps PtkA 1 to 10 in all three. `cplx_af3` holds 9 to 15, almost none in the activator site, and the eight held in all three runs include Thr91 and Phe94.

The two sequence complexes share Phe94 and Glu96 and no other residue. Those two are held in all three runs of each, out of 11 held throughout by `cplx_boltz` and 8 by `cplx_af3`, and no other residue is held throughout by two complexes. On the DefA side the two share nothing, 26 residues against 14 with none in common. Two residues of one partner and none of the other is a partial overlap of contacts, not one interface reached from two starts.

The DefA side does not argue against `cplx_boltz`. It holds 30, 30 and 34 DefA residues with 7, 7 and 9 at 1 to 58, so it binds mostly through the fragment the yeast assay shows is enough, while `cplx_af3` puts 7 of 15, 10 of 18 and 10 of 20 there. That is a share and not a test, for the reason given above.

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
