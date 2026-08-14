# MSc pseudoenzyme project

Code and core analysis commands supporting an MSc Bioinformatics dissertation on the evolutionary divergence of the CPSF3/CPSF73/Ysh1-like active nuclease branch and the CPSF2/CPSF100/Cft2-like pseudoenzyme branch across eukaryotes.

## Project overview

This project investigated the evolutionary relationship between the catalytically active CPSF3-like branch and the related CPSF2-like pseudoenzyme branch involved in eukaryotic pre-mRNA 3′-end processing.

The principal analyses were designed to:

1. assemble a taxonomically broad set of active and pseudo homologues;
2. expand and validate uncertain candidates against related MBL–β-CASP paralogues;
3. infer the phylogenetic relationship between the active and pseudo branches;
4. compare conservation of CPSF73 catalytic-equivalent residues;
5. examine conservation of PIM-equivalent sequence features within the pseudo branch.

The final curated dataset contained 80 sequences from 42 species.

## Analysis workflow

The principal computational workflow comprised:

1. initial homologue collection from PANTHER and OrthoDB;
2. targeted candidate searches using BLAST and public proteome resources;
3. candidate validation using reference-guided phylogenetic analyses and sequence-quality checks;
4. multiple-sequence alignment using MAFFT L-INS-i;
5. alignment trimming using ClipKIT as a sensitivity and quality-control step;
6. maximum-likelihood phylogenetic inference using IQ-TREE2 with ModelFinder, SH-aLRT and ultrafast bootstrap support;
7. reference-guided analysis of catalytic- and PIM-equivalent residues.

The final phylogenetic analyses were performed on both the untrimmed and ClipKIT alignments. The untrimmed tree was used as the main phylogeny in the dissertation.

## Repository contents

### `commands/`

Contains the principal command-line instructions used for the final phylogenetic analyses.

- `core_phylogeny_commands.sh` — core commands for MAFFT alignment, ClipKIT trimming and IQ-TREE2 phylogenetic inference.

### `scripts/`

Contains custom Python scripts used for derived sequence analyses.

- `score_final_pseudo_catalytic_network_v2.py` — maps the nine CPSF73 catalytic-equivalent positions through the final alignment and scores catalytic-network conservation across the pseudo branch.

## Software

The principal software used in the project included:

- BLAST+
- MAFFT
- ClipKIT
- IQ-TREE2
- ModelFinder
- Jalview
- PyMOL

Exact analysis parameters are documented in the dissertation and, where applicable, in `commands/core_phylogeny_commands.sh`.

## Data availability

Large source proteomes and intermediate candidate-search files are not stored in this repository.

Machine-readable supplementary data associated with the dissertation, including final curated sequences, sequence metadata, alignments, phylogenetic tree files and residue-scoring outputs, are archived separately through the dissertation Supplementary Data submission where applicable.

The dissertation PDF contains the complete uncollapsed untrimmed and ClipKIT phylogenies as Supplementary Figures S1 and S2.

## Reproducibility

The repository is intended to document the core computational steps needed to reproduce the principal phylogenetic analyses reported in the dissertation.

The main reproducibility materials consist of:

- the final curated sequence dataset;
- the untrimmed and ClipKIT alignments;
- the corresponding phylogenetic tree files;
- the core analysis commands;
- residue-scoring outputs and associated metadata.

Historical exploratory analyses, superseded dataset versions, failed candidate searches and internal diagnostic trees are not included because they were not used as the final evidence reported in the dissertation.
