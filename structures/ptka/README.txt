PtkA receptor files for docking DefA.

ptka_AF_chainA.pdb          AlphaFold model AF-P96716-F1-model_v6, relabelled chain A.
                            Unphosphorylated, monomeric, no nucleotide, no activator.
                            This is the receptor Shi et al. 2024 used.
ptka_AF_chainA_adp_mg.pdb   The same, with ADP (chain C) and Mg (chain D) transplanted
                            from PDB 2VED by superposition. Use this to tell a model
                            that occupies the pocket from one that only touches its rim.
ptka_sites.txt              The three surfaces of PtkA, with their provenance.
reference/                  2VED itself, plus the neighbouring subunit's Tyr tail
                            (chain E) and the activator domain (chain T) placed in the
                            PtkA frame, and the scripts that produced them.
                            Open these beside a docked model to see whether DefA lands
                            where the neighbouring subunit, or TkmA, would be.
