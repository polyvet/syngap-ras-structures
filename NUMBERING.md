# Numbering

All SynGAP numbering in this repository is human SYNGAP1 alpha-1,
UniProt B7ZCA0, 1292 residues. Ras numbering is standard H-Ras 1-166.

The AlphaFold construct is submitted as residues 1-333 and corresponds to human
alpha-1 398-730. Receptors in `receptors/` carry the 398-730 numbering.

## Measured offsets

Measured by sequence, never assumed. Recorded here so that nobody re-derives
them, and applied in `scripts/rasv2_03_jaccard_corrected.py` so that nobody
forgets to apply them.

| Pair | Offset | How it was verified |
|---|---|---|
| PDB 3BXJ (rat SynGAP C2-GAP) to human SYNGAP1 | +15 | Residues 387-662 of the version 1 receptor are an exact sequence match to human alpha-1 402-677. Independently, 54 of 54 version 1 pocket residues keep their amino acid identity after the shift, against 5 of 54 unshifted. |
| PDB 1WQ1 chain R (H-Ras) to this work | 0 | 37 of 37 pocket residues identical, no shift. |

## Why this has its own file

The first attempt at this reanalysis compared pockets between the version 1
receptor and the receptors here without applying the +15 offset, and concluded
that none of the version 1 pockets reproduced. That was wrong; three of seven do.
The offset was already recorded elsewhere in the author's own project notes at
the time.

Measuring an offset and writing it down is not sufficient. It has to be applied
at the point of comparison, in code, where it cannot be skipped.

## Residue R 167

The version 1 pocket lining lists contain an entry `R 167`. Chain R of that
receptor runs 1 to 166, so this is not an amino acid. It is excluded from every
comparison in this repository. What it refers to has not been established.
