# Licence

This repository has a split licence, and one part of it is **not** open in the
usual sense. Read this before reusing anything.

## Everything derived from AlphaFold Server output

This covers `models/`, `receptors/`, `pockets/`, `p2rank/`, `figures/`, and every
table and number in `README.md` that was computed from the models.

These are Output and Derivatives under the AlphaFold Server Output Terms of Use.
They are provided under and subject to those Terms, reproduced in full in
`ALPHAFOLD_SERVER_TERMS_OF_USE.md`. The use restrictions in those Terms apply to
you as an enforceable condition of using these files. In summary, and without
replacing the full text:

1. Non-commercial use only. Not on behalf of a commercial organisation, and not
   in connection with commercial activity, other than indirectly via a
   scientific publication, open source release, or to support journalism.
2. **Not in connection with any automated system that predicts the binding or
   interaction of the protein with ligands or peptides, including but not
   limited to Glide or AutoDock.**
3. Not to train machine learning models for biomolecular structure prediction.
4. Not without conspicuous notice that the output is subject to those Terms, and
   notice of any modifications made to it.
5. Not to misinform, misrepresent or mislead.
6. Not to perform or facilitate dangerous, illegal or malicious activities.

**Modifications made here, declared under clause 4.** The deposited AlphaFold
Server model files in `models/` are unmodified. The files in `receptors/` are
derived from them: split by chain, ligands removed, and the SynGAP chain
renumbered from 1-333 to 398-730 to match human SYNGAP1 alpha-1. The contents of
`pockets/`, `p2rank/` and `figures/` are computed from those coordinates.

## Code

`scripts/` is licensed under the Apache License 2.0, see `LICENSE-CODE`.

Running that code on the files in this repository does not relieve you of the
restrictions above, because its inputs and outputs are Derivatives.

## Text

`README.md`, `NUMBERING.md` and `DISCLAIMER.md` are licensed CC BY 4.0, except
for the figures and the tables of computed values they contain, which are
Derivatives and fall under the first section.

## A note on the companion repository

The repository for version 1 of the preprint,
`polyvet/syngap-ras-ligand-prioritization`, is licensed Apache 2.0 for code and
CC BY 4.0 for data. That is correct for its contents, which derive from
crystallographic structures rather than from AlphaFold Server. The two
repositories are deliberately licensed differently, and material from this one
must not be folded into that one under CC BY 4.0.
