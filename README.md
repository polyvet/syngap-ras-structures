# SynGAP and Ras: co-predicted structures, pocket analysis, and a negative result

Coordinates and pocket analysis for the complex of the human SynGAP GAP domain with H-Ras, built by co-prediction rather than by superposition.

**The headline result is negative.** Across five models and two pocket detectors built on different principles, there is no druggable pocket at the SynGAP-Ras interface. The highest-scoring cavity in the system is the Ras nucleotide pocket, which appears only because the nucleotide was removed before detection.

This repository exists because no experimental structure of SynGAP bound to Ras exists, because the obvious way to make one by hand does not work, and because the author published a preprint that did it the obvious way. It is the corrected coordinate set, the full pocket table, and the measurements needed to check both.

Companion to Research Square preprint [10.21203/rs.3.rs-9842829](https://doi.org/10.21203/rs.3.rs-9842829), version 2. Version 1 of that preprint reported a prioritised pocket and ligand set which is withdrawn. The repository for version 1 is [syngap-ras-ligand-prioritization](https://github.com/polyvet/syngap-ras-ligand-prioritization) and is retained unaltered as the record of what was done.

---

## Read this before using the coordinates

The models here were produced by AlphaFold Server. Google DeepMind's output terms apply to them and to anything derived from them, which includes every receptor, table and figure in this repository. Two consequences matter in practice:

**Non-commercial use only.** This repository is not CC BY. See `LICENSE.md`.

**The terms forbid using this output "in connection with any automated system that predicts the binding or interaction of the protein with ligands or peptides, including, but not limited to, Glide or AutoDock."** Do not dock into these coordinates.

That restriction and this repository's own conclusion happen to agree. The analysis here says this interface is not a small-molecule target; the terms say do not use these files to look for one. Whether pocket detection as performed here falls under that restriction is a question the author raised rather than resolved, and users should form their own view. The full terms are in `ALPHAFOLD_SERVER_TERMS_OF_USE.md`.

---

## What is here

```
models/      5 AlphaFold 3 models of SynGAP 398-730 + H-Ras 1-166 + GTP + Mg,
             with the job request and per-model confidence metrics
receptors/   15 receptors cut from those coordinates: complex, SynGAP alone,
             Ras alone, for each of the 5 models. SynGAP renumbered to human
             alpha-1 numbering
pockets/     every pocket found by fpocket on all 15 receptors, 198 in total,
             with lining residues, druggability, volume and nucleotide overlap;
             plus the version 1 pocket linings and the reproduction analysis
p2rank/      P2Rank predictions for all 15 receptors
reference/   the Ras nucleotide site definition used throughout
scripts/     the analysis and figure code
figures/     the four figures of the preprint version 2
```

## The models

One AlphaFold Server job, `SynGAP_GAP_HRas_GTP_Mg`, dialect alphafoldserver, version 3. Sequences and settings in `models/fold_syngap_gap_hras_gtp_mg_job_request.json`. Chain A is SynGAP, chain B is H-Ras, chain C is GTP, chain D is Mg. Structure templates were enabled for both protein chains.

| Model | pTM | ipTM | Ranking score | SynGAP-Ras ipTM | Clash |
|---|---:|---:|---:|---:|---:|
| 0 | 0.85 | 0.79 | 0.82 | 0.78 | 0 |
| 1 | 0.85 | 0.77 | 0.80 | 0.76 | 0 |
| 2 | 0.84 | 0.77 | 0.80 | 0.76 | 0 |
| 3 | 0.84 | 0.75 | 0.78 | 0.73 | 0 |
| 4 | 0.83 | 0.72 | 0.76 | 0.71 | 0 |

**One seed.** The job used a single model seed, so the five models come from one seed and one multiple sequence alignment and are correlated. Their agreement is weaker evidence than five independent seeds would be. This is stated because the original specification called for five seeds and that is not what was run. Anyone rerunning this should use five.

**What the models get right and wrong.** Superposing the predicted Ras onto the Ras of PDB 1WQ1 gives 0.44 Å over 166 Cα, and the GAP domain lands in approximately the position p120RasGAP occupies in that structure. The binding geometry is therefore reasonable. The catalytic geometry is not: the arginine finger R485 sits a median of 7.4 Å from the γ-phosphate (range 7.0 to 7.9 across the five models) against 2.60 Å in 1WQ1. That is expected. A GAP transition state is a high-energy arrangement stabilised by a metal and, in the crystal, by an AlF₃ analogue, and a predictor trained on ground states has no reason to produce one.

**Use these coordinates to ask where cavities are. Do not use them to ask about catalysis.**

## Numbering

All SynGAP numbering in this repository is human SYNGAP1 α1 (UniProt B7ZCA0, 1292 residues). The AlphaFold construct 1-333 has been renumbered to 398-730.

Offsets measured by sequence, never assumed:

| Pair | Offset | Verification |
|---|---|---|
| PDB 3BXJ (rat) to human SYNGAP1 | +15 | exact sequence match, and 54 of 54 pocket residues keep their amino acid identity after shifting, against 5 of 54 unshifted |
| PDB 1WQ1 chain R (H-Ras) to this work | 0 | 37 of 37 identical |

The first offset matters to anyone comparing against version 1, whose receptor derives from 3BXJ. The first attempt at this reanalysis omitted it and reached a wrong conclusion. It is recorded here so that nobody re-derives it, and applied in `scripts/rasv2_03_jaccard_corrected.py` so that nobody forgets to.

One entry in the version 1 pocket lists, `R 167`, is not an amino acid: chain R of that receptor runs 1 to 166. It is excluded from all comparisons. What it refers to is not established.

## Method

Pocket detection with fpocket, built from source, and with P2Rank 2.5. Nothing carried over from version 1; everything rerun from the coordinates here.

A pocket counts as a composite interface site only if it lines residues of both chains and does not reproduce on either partner alone. This is why the repository ships SynGAP alone and Ras alone alongside each complex: a pocket that appears identically on one partner in isolation is that partner's pocket, not an interface site, however many residues of the other chain brush its rim.

The Ras nucleotide site is defined as the 26 Ras residues within 4.5 Å of GDP, AlF₃ or Mg in PDB 1WQ1, measured by parsing the deposited coordinates. The list is in `reference/ras_nucleotide_site_1wq1.txt`. Every pocket is scored for overlap with it.

Comparisons between pockets use the Jaccard overlap of lining residue sets. Results are reported as the median across the five models with the range, never as a single number from a single model.

## Results

### There is no druggable pocket at the interface

Of 198 pockets across the five complexes, 58 span both chains. Of those, 38 have less than 30 per cent overlap with the nucleotide site. Among those 38, the best fpocket druggability is **0.036** and the median of the top five is **0.024**. A druggable protein shows 0.5 to 0.9. The best reproducible site on the SynGAP GAP domain alone is 0.160.

P2Rank agrees, on different principles. Ras alone has exactly one strong site, probability 0.713 to 0.769, and nothing else above 0.034. SynGAP alone tops out at 0.143 to 0.182. The complex reaches 0.790 to 0.949 and it is the same site: Ras's nucleotide pocket, deepened by burial at the interface.

### The only thing that scores is the nucleotide pocket of the partner

Present in all five models and top-scoring in four.

| Model | Druggability | Volume | SynGAP residues | Nucleotide overlap | Jaccard vs Ras alone |
|---|---:|---:|---|---:|---:|
| 2 | 0.956 | 717 Å³ | 481, 482, 642 | 96% | 0.79 |
| 3 | 0.914 | 709 Å³ | 642 | 91% | 0.92 |
| 4 | 0.868 | 700 Å³ | 642 | 96% | 0.88 |
| 1 | 0.777 | 842 Å³ | 481, 482, 642 | 96% | 0.82 |
| 0 | 0.452 | 1197 Å³ | 479, 482, 486, 642 | 78% | 0.65 |

A Jaccard of 0.79 to 0.92 against Ras alone says this is not an interface pocket. It is Ras's own nucleotide site, classified as an interface pocket only because one to four SynGAP residues reach its rim. It scores well because it is a real, deep, evolved binding site, and it is empty in these files only because the detection was run on protein coordinates with GTP removed.

**This is the finding worth carrying elsewhere.** Strip a bound cofactor before cavity detection and the detector reports the hole where the cofactor was, as a large, well-enclosed, high-scoring pocket. It does this on a correct structure. Any apo nucleotide-binding protein, metalloenzyme, haem protein or cofactor-dependent enzyme will present its own cofactor site as the best pocket in the file, and no cavity detector will tell you. Before treating a high-scoring cavity as a target, check what used to be in it.

### How much of version 1 survives

| Version 1 pocket | At interface | Jaccard, median (range) | Reproduced, J ≥ 0.4 | Druggability, median (range) |
|---|---|---|---|---|
| 28 | no | 0.89 (0.70 to 1.00) | 5 of 5 | 0.012 (0.002 to 0.563) |
| 4 | yes | 0.48 (0.39 to 0.50) | 4 of 5 | 0.009 (0.001 to 0.036) |
| 27 | yes | 0.39 (0.39 to 0.44) | 2 of 5 | 0.001 (0.000 to 0.001) |
| 34 | no | 0.12 (0.08 to 0.83) | 2 of 5 | 0.006 (0.001 to 0.052) |
| 2, the primary site | yes | 0.35 (0.31 to 0.39) | 0 of 5 | 0.000 (0.000 to 0.452) |
| 13 | yes | 0.33 (0.26 to 0.38) | 0 of 5 | 0.002 (0.000 to 0.044) |
| 3 | no | 0.04 (0.03 to 0.06) | 0 of 5 | 0.017 (0.004 to 0.107) |

Three of seven reproduce as geometry, one of them residue for residue in two models. So the surface version 1 sampled was not invented. None of the three is druggable: medians 0.001 to 0.012. The primary review site, pocket 2, does not reproduce in any model, and 7 of its 11 Ras-side residues contact the nucleotide.

Pocket 28 is worth one note on method. Its druggability across the five models is 0.002, 0.010, 0.012, 0.062 and 0.563. Quoted from model 3 alone, 0.563 reads as a hit. The median is 0.012. This is what an ensemble is for, and it is why nothing here is reported from a single structure.

## What this does not establish

That SynGAP has no ligandable site anywhere. This covers residues 398 to 730 in complex with Ras. It says nothing about the rest of the protein, for which no experimental structure exists at all, and nothing about covalent approaches to the two solvent-accessible cysteines of the GAP domain, Cys552 and Cys559.

That these coordinates are correct. They are predictions, with the catalytic limitation described above.

Nothing here is a validated binder, stabiliser or activator. No binding assay, no GAP-activity assay and no cellular experiment has been performed.

## Reproducing

`scripts/rasv2_03_jaccard_corrected.py` recomputes the reproduction table from `pockets/all_pockets.json` and `pockets/v1_pocket_linings.json`. `scripts/rasv2_02_figures.py` redraws the four figures; it needs the model coordinates, PDB 1WQ1 and the version 1 receptor, and its paths are set for the author's working layout rather than for this repository.

Rebuilding the receptors from the models requires parsing the mmCIF, splitting by chain and renumbering SynGAP by +397. Rerunning pocket detection requires fpocket built from source; its bundled plugin binaries are x86-64 only.

## AI use

Claude (Anthropic) was used to rebuild the receptors, run the pocket detection,
compute the comparisons, draw the figures and draft the documentation. See
`AI_USE.md`, which also records an error made and corrected during that work.

## Citing

See `CITATION.cff`. Cite the preprint for the analysis and this repository for the coordinates and tables.

## Related

- Preprint version 2, the write-up of this analysis: [10.21203/rs.3.rs-9842829](https://doi.org/10.21203/rs.3.rs-9842829)
- Version 1 repository, retained unaltered: [syngap-ras-ligand-prioritization](https://github.com/polyvet/syngap-ras-ligand-prioritization)
- Version 1 technical report: [10.5281/zenodo.20180064](https://doi.org/10.5281/zenodo.20180064)
