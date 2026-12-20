# Primate_gamma_delta_TCR_Evolution
Code for the comparative genomic and molecular evolutionary analyses of primate γδ T cell receptor (TCR) genes presented in the manuscript: *The rate of primate γδ T cell receptor evolution reflects biological function*.


## Repository overview

This repository contains code associated with the following analyses:

- Identification and processing of γδ TCR V gene sequences from NHP reference genomes.
- Extraction and processing of coding sequences.

## Software requirements

The script is provided as an R Markdown (`.Rmd`) file and can be run using RStudio.

The following R packages are required:

- `dplyr` (version 1.1.1 or later)
- `tidyr`
- `stringr`
- `ggplot2`
- `readr`
- `rmarkdown`

These packages can be installed using:

```r
install.packages(c("dplyr", "tidyr", "stringr",
                   "ggplot2", "readr", "rmarkdown"))
```


## Input data and preparation

### Reference genome sequences

NHP reference genome assemblies were used to identify homologues of γδ TCR V gene segments. The genome assemblies and associated accession numbers used in this study are provided in the supplementary information accompanying the manuscript.

### BLASTn searches

BLASTn searches must be performed prior to running the sequence-processing scripts included in this repository.

The resulting BLAST output files should be saved using the file naming conventions described below. The processing scripts require consistent file names and directory structures to correctly identify and process the corresponding gene segments.

BLASTn searches must be performed prior to running the script. Separate searches are required for exon 1 and exon 2 of each TRGV gene against the relevant primate genome assemblies.

BLASTn output files must be tab-delimited, without column headers, and contain the following columns in the specified order:

| Column | Description |
| --- | --- |
| 1 | Scaffold identifier and species information |
| 2 | Percentage identity |
| 3 | Number of gaps |
| 4 | Number of mismatches |
| 5 | E-value |
| 6 | Alignment length |
| 7 | Subject start position |
| 8 | Subject end position |
| 9 | Aligned subject nucleotide sequence |

Scaffold identifiers must follow the format:

`ScaffoldCode_Genus_Species_OtherInformation`

This allows species names and scaffold identifiers to be extracted automatically during processing.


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

## Running the script

1. Download or clone this repository.
2. Install the required R packages.
3. Generate the required BLASTn output files.
4. Organise the input files into OW and NW directories.
5. Open `blastn_output_TRGV.Rmd` in RStudio.
6. Modify the input and output directory paths within the script to correspond to your local directories.
7. Execute the code chunks sequentially.

## Output files

The workflow generates the following output files:

| Output file | Description |
| --- | --- |
| `*_full_ranked.csv` | Ranked candidate exon pairs for each gene |
| `*_exon1.fasta` | Selected exon 1 sequences |
| `*_exon2.fasta` | Selected exon 2 sequences |
| `*_concatenated.fasta` | Concatenated exon sequences |
| `species_gene_positions.csv` | Top-ranked exon coordinates for each primate group |
| `species_gene_positions_combined.csv` | Combined OW and NW gene coordinates |
| `species_gene_positions_cleaned_combined.csv` | Combined gene coordinates following duplicate removal |
| `extra_genes_positions_combined.csv` | Genomic coordinates of additional candidate genes |
| `extra_genes_*.fasta` | Exon and concatenated sequences of additional candidate genes |
