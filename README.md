# Primate_gamma_delta_TCR_Evolution
Code for the comparative genomic and molecular evolutionary analyses of primate γδ T cell receptor (TCR) genes presented in the manuscript: *The rate of primate γδ T cell receptor evolution reflects biological function*.


## Repository overview

This repository contains code associated with the following analyses:

- Identification and processing of γδ TCR V gene sequences from NHP reference genomes.
- Extraction and processing of coding sequences.

## Input data and preparation

### Reference genome sequences

NHP reference genome assemblies were used to identify homologues of γδ TCR V gene segments. The genome assemblies and associated accession numbers used in this study are provided in the supplementary information accompanying the manuscript.

### BLASTn searches

BLASTn searches must be performed prior to running the sequence-processing scripts included in this repository.

The resulting BLAST output files should be saved using the file naming conventions described below. The processing scripts require consistent file names and directory structures to correctly identify and process the corresponding gene segments.

### File naming conventions

BLAST output files should be saved with the suffix `_test.out`.

Separate naming conventions are used for Old World (OW) and New World (NW) primate sequences.

**Old World primates:**

- `TRDV1-1_test.out`
- `TRDV1-2_test.out`
- `TRDV2-1_test.out`
- `TRDV2-2_test.out`

**New World primates:**

- `TRDV1_1_test.out`
- `TRDV1_2_test.out`
- `TRDV2_1_test.out`
- `TRDV2_2_test.out`


### Directory structure

BLAST output files should be separated into directories according to their primate group (OW or NW) prior to processing.

The paths to these directories must be specified within the relevant R scripts using the `input_dir_OW` and `input_dir_NW` variables. Users will need to add input and output directory paths to reflect their local file structure before running the scripts.
