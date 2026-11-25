# AI Use Statement

Claude (Anthropic) was used throughout the preparation of this repository. The
involvement was larger than in the version 1 repository, where AI assistance was
confined to drafting, documentation and code support, and this statement is
correspondingly more specific.

## What AI was used for here

- Rebuilding the receptors from the AlphaFold Server models: parsing the mmCIF
  output, splitting by chain, and renumbering SynGAP to human alpha-1 numbering.
- Running fpocket and P2Rank on all fifteen receptors, and assembling the pocket
  tables in `pockets/`.
- Measuring the numbering offsets in `NUMBERING.md`, the Ras nucleotide site
  definition in `reference/`, the arginine finger geometry, and the pocket
  comparisons against version 1.
- Writing the analysis and figure scripts in `scripts/`, and drawing the figures.
- Drafting this repository's documentation, and the text of version 2 of the
  associated preprint.
- Supporting non-native English scientific writing.

Both of the errors that version 2 reports in version 1, the rigid superposition
and the stripped nucleotide, were identified during this work.

## An error made and corrected during this work

The first pass of the pocket comparison omitted a 15-residue numbering offset
between the version 1 receptor and the receptors here, and wrongly concluded
that none of the version 1 pockets reproduced. The offset was already recorded
in the author's own project notes at the time. The error was caught before
publication, the corrected result is what this repository carries, and
`NUMBERING.md` records both the offset and the mistake.

It is stated here because a repository whose purpose is to correct an earlier
analysis should be plain about the reliability of the correction.

## Verification

All numerical results in this repository were produced by the scripts in
`scripts/`, operating on the data files included here, and can be rerun. No
figure, table or number was written by hand or taken from a model's assertion
without being computed. Claims drawn from the literature are limited to sources
read in full, and the only such source cited is given in full in version 2 of
the preprint.

## Responsibility

All scientific decisions, the interpretation of results, the decision to
withdraw the version 1 prioritisation, and final responsibility for the contents
of this repository remain with the author. AI-generated analysis and text were
reviewed and accepted only after human assessment.

The use of AI does not imply experimental validation of any pocket, structure,
measurement or mechanism in this repository. Nothing here has been validated
experimentally.
