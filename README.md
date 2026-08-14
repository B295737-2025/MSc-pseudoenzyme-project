# MSc-pseudoenzyme-project
Code and core commands supporting an MSc Bioinformatics dissertation on the evolution of CPSF3-like active nuclease and CPSF2-like pseudoenzyme branches.
## Analysis overview

The principal workflow comprised:

1. homologue collection and candidate expansion;
2. candidate validation against active, pseudo and related MBL–β-CASP paralogues;
3. multiple-sequence alignment with MAFFT L-INS-i;
4. alignment trimming with ClipKIT;
5. maximum-likelihood phylogenetic inference with IQ-TREE2;
6. catalytic- and PIM-equivalent residue analysis.

## Repository contents

- `commands/` — core commands used for the final phylogenetic analyses.
- `scripts/` — scripts used for sequence processing, metadata handling and residue analysis.

Machine-readable sequence data, final alignments, phylogenetic trees and residue-scoring outputs are archived separately as supplementary dissertation data.

## Software

- MAFFT v7
- ClipKIT
- IQ-TREE2 v2.2.0
- BLAST+
- Python
