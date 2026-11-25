# The SynGAP-Ras interface, re-examined on a valid receptor

23 Nov 2026. Scripts: `scripts/rasv2_01_build.py`, `scripts/ras_01_job2_geometry.py`,
`scripts/ras_02_orientation.py`. Data: `rasv2/original_pockets.json`,
`rasv2_pockets.json`.

## What was done

Fifteen receptors, built from the five AlphaFold 3 job-2 models (SynGAP 398-730 +
HRas 1-166 + GTP + Mg), each cut three ways from the same coordinates: the
complex, SynGAP alone, Ras alone. SynGAP renumbered to human alpha-1 numbering so
it is directly comparable with the preprint receptor. Pocket detection run fresh
with **fpocket and P2Rank**, nothing carried over.

A pocket counts as a composite interface site only if it lines residues of both
chains and does not reproduce on either partner alone. Every pocket was also
scored for overlap with the Ras nucleotide site, defined as the 26 Ras residues
within 4.5 Å of GDP, AlF3 or Mg in 1WQ1.

**Caveat on sampling.** The job-2 request used a single seed, so the five models
come from one seed and one MSA and are correlated. Their agreement is weaker
evidence than five independent seeds would be. This is stated because the
specification asked for five seeds and that is not what was run.

## 1. Three of the preprint's seven pockets reproduce, and none of them is druggable

**Correction, 25 Nov 2026.** The first version of this section compared the two
receptors in two different numbering systems and reported that none of the seven
pockets reproduced. That was wrong. The preprint receptor's SynGAP chain is
numbered 15 lower than human alpha-1. The offset was verified two ways: preprint
residues 387-662 are an exact sequence match to human 402-677, and after shifting,
54 of 54 preprint pocket residues keep their amino acid identity in the new
receptors, against 5 of 54 without the shift. Chain R needs no shift (37 of 37
identical). The entry `R 167` in the preprint pocket lists is not an amino acid
(chain R runs 1 to 166) and is excluded; what it refers to has not been
established from the files held here.

Best-matching pocket in each of the five AF3 complex models, after correction.
Both Jaccard and druggability are given as the median across the five models with
the range, because a single model is not evidence.

| preprint pocket | lining | at interface | Jaccard, median (range) | reproduced, J >= 0.4 | druggability, median (range) | what the match is |
|---|---:|---|---|---|---|---|
| pocket_02 (primary review site) | 16 | yes | 0.35 (0.31-0.39) | **0 of 5** | 0.000 (0.000-0.452) | interface |
| pocket_03 | 11 | no | 0.04 (0.03-0.06) | **0 of 5** | 0.017 (0.004-0.107) | interface |
| pocket_04 | 22 | yes | 0.48 (0.39-0.50) | 4 of 5 | 0.009 (0.001-0.036) | interface |
| pocket_13 | 14 | yes | 0.33 (0.26-0.38) | **0 of 5** | 0.002 (0.000-0.044) | nucleotide site |
| pocket_27 | 15 | yes | 0.39 (0.39-0.44) | 2 of 5 | 0.001 (0.000-0.001) | interface |
| pocket_28 | 8 | no | 0.89 (0.70-1.00) | 5 of 5 | 0.012 (0.002-0.563) | one chain only |
| pocket_34 | 5 | no | 0.12 (0.08-0.83) | 2 of 5 | 0.006 (0.001-0.052) | one chain only |

Three pockets reproduce. Pocket 28 reproduces in all five models and in two of
them residue for residue, pocket 04 in four, pocket 27 in two. So the geometry was
not invented: parts of the surface the preprint sampled are present on a correctly
built receptor.

What does not survive is the druggability. Every pocket that reproduces scores a
median between 0.001 and 0.012, against 0.5 to 0.9 for a druggable protein.
Pocket 28, the one that reproduces best, is not at the interface at all: it lines
SynGAP residues 513-549 only. Its single high score, 0.563 in model 3, is the
single-structure false positive discussed in section 3, and the ensemble is what
exposes it.

The preprint's own primary site, pocket 02, is the one that fails outright. It
does not reproduce in any model at any permissive threshold, and 7 of its 11 Ras
residues are nucleotide-contacting.

The corrected statement is therefore not that the pockets were imaginary. It is
that some of them are real geometry, none of them is druggable, the primary site
does not reproduce, and the only thing in the system that scores is the
nucleotide pocket of the partner protein.

## 2. The highest-scoring site in the system is the Ras nucleotide pocket

Present in all five models, and it is the top-scoring pocket in four of them.

| model | druggability | volume | SynGAP residues | Ras residues | nucleotide overlap | Jaccard vs Ras alone |
|---|---:|---:|---|---|---:|---:|
| 2 | **0.956** | 717 Å³ | 481, 482, 642 | 12,13,15-18,28-35 | 96% | 0.79 |
| 3 | 0.914 | 709 | 642 | 12,13,15-18,21,28-34 | 91% | 0.92 |
| 4 | 0.868 | 700 | 642 | 12,13,15-18,28-35 | 96% | 0.88 |
| 1 | 0.777 | 842 | 481, 482, 642 | 12,13,15-18,28-35 | 96% | 0.82 |
| 0 | 0.452 | 1197 | 479,482,486,642 | 12,13,15-18,28-35 | 78% | 0.65 |

Those Ras residues are the P-loop and switch I. The Jaccard of 0.79 to 0.92
against Ras alone says it is not an interface pocket: it is Ras's own nucleotide
site, classified as an interface pocket only because one to four SynGAP residues
brush its rim.

**This is the finding that matters most, and it is independent of the
superposition error.** The preprint's pocket 2 is 64% the nucleotide site and
pocket 13 is 62%, measured against 1WQ1 (Ras residues only, excluding the
non-residue entry R 167). Both were found on the broken
superposed receptor. The same artefact reproduces here on a correctly built
receptor, at even higher scores. So the cause is not the bad receptor. The cause
is **detecting pockets on coordinates with the nucleotide stripped out**. The
preprint's receptor file is named `protein_only`.

Strip GTP from Ras and fpocket finds a large, well-enclosed, high-scoring cavity
where the nucleotide was. It scores well because it is a real, deep, evolved
binding site. It is also occupied in every living cell by GTP at high micromolar
concentration with picomolar affinity, which is why Ras was called undruggable
for three decades.

## 3. With the nucleotide site excluded, there is nothing

Of 198 complex pockets across the five models, 58 span both chains, and 38 of
those have less than 30% nucleotide overlap.

```
best druggability among genuine interface pockets : 0.036
median of the top five                            : 0.024
```

For comparison: the best reproducible site on the SynGAP GAP domain alone in
Track 1 was 0.160, and a druggable protein shows 0.5 to 0.9.

Consensus clustering across the five models, excluding the nucleotide site, gives
nothing above a median of 0.021.

One apparent exception was checked and fails. It is the same region as preprint
pocket 28. Model 3 pocket 5 scores 0.563, but
it is **SynGAP-only** with a Jaccard of 1.00 against SynGAP alone, so it is not an
interface site at all; and the same region scores 0.062 in model 1. A ninefold
swing between models of the same complex is the instability documented in Track 1,
not a site.

## 4. P2Rank agrees, on different principles

| receptor | sites | best probability |
|---|---:|---:|
| Ras alone | 1 to 3 | **0.713 to 0.769**, then nothing above 0.034 |
| SynGAP alone | 5 to 9 | **0.143 to 0.182** |
| complex | 10 to 18 | 0.790 to 0.949 (the same nucleotide site) |

Ras has exactly one strong site and it is the nucleotide pocket. SynGAP alone
tops out at 0.182 against a druggable benchmark of 0.5 to 0.9. The complex scores
higher than Ras alone only because burial at the interface deepens that same
nucleotide cavity.

## Verdict

**There is no druggable pocket at the SynGAP-Ras interface.** The question is now
answered on a valid model, with two detectors built on different principles,
across five models, and with the nucleotide site identified and excluded rather
than mistaken for a hit.

The preprint's Tier 1 and Tier 2 ligand sets were prioritised against pockets
that are not druggable on a correctly constructed receptor. Its primary review
site, pocket 02, does not reproduce there at all, and was substantially the Ras
nucleotide pocket with the nucleotide deleted.

## The methodological point worth publishing

Two independent errors produced the original result, and only one of them was the
receptor.

1. **A rigid superposition was used to build a complex.** It optimises a global
   fit while an interface is made of local contacts, so the catalytic arginine
   landed 12.4 Å out of position, with 29 clashes below 2.2 Å and a glutamate
   0.89 Å inside GDP. The voids created by forcing the two surfaces together
   became the pockets that were then studied.
2. **Pocket detection was run with the nucleotide stripped.** This alone produces
   a high-scoring artefact at the Ras active site, and it does so even on a
   correct receptor, as demonstrated above.

The second is the more general lesson, because it survives having the structure
right.
