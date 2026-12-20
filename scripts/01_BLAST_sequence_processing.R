### Required Packages 
library(dplyr)
library(tidyr)
library(stringr)

### Setting up Directories and Paths

gene_family <- "TRGV" #Specify: "TRGV" or "TRDV"

# Specify the directories containing BLASTn output files
input_dir_OW <- "" #Add path
input_dir_NW <- "" #Add path

# Specify the parent output directory
output_base_dir <- "" # Add path

# Create a gene-family-specific output directory
output_dir <- file.path(output_base_dir, gene_family)

# File-name separators between gene name and exon number
separator_OW <- "-"
separator_NW <- if (gene_family == "TRDV") "_" else "-"

## Gene Minimum Lengths (90% of Hosa sequence length)
if (gene_family == "TRGV") {

  min_lengths <- list(
    "TRGV1"  = list(exon1 = 36, exon2 = 277),
    "TRGV2"  = list(exon1 = 38, exon2 = 280),
    "TRGV3"  = list(exon1 = 38, exon2 = 280),
    "TRGV4"  = list(exon1 = 38, exon2 = 280),
    "TRGV5"  = list(exon1 = 38, exon2 = 280),
    "TRGV5P" = list(exon1 = 38, exon2 = 218),
    "TRGV6"  = list(exon1 = 38, exon2 = 280),
    "TRGV7"  = list(exon1 = 38, exon2 = 280),
    "TRGV8"  = list(exon1 = 38, exon2 = 280),
    "TRGV9"  = list(exon1 = 41, exon2 = 288),
    "TRGV10" = list(exon1 = 34, exon2 = 288),
    "TRGV11" = list(exon1 = 39, exon2 = 282),
    "TRGVB"  = list(exon1 = 39, exon2 = 285),
    "TRGVA"  = list(exon1 = 34, exon2 = 266)
  )
} else if (gene_family == "TRDV") {

min_lengths <- list(
  "TRDV1" = list(exon1 = 46, exon2 = 265),
  "TRDV2" = list(exon1 = 44, exon2 = 266),
  "TRDV3" = list(exon1 = 33, exon2 = 271),
  "TRDV4" = list(exon1 = 44, exon2 = 234),
  "TRDV5" = list(exon1 = 46, exon2 = 176),
  "TRDV6" = list(exon1 = 47, exon2 = 278),
  "TRDV7" = list(exon1 = 47, exon2 = 258),
  "TRDV8" = list(exon1 = 44, exon2 = 271)
)
}

# Extract gene names for the selected gene family
gene_names <- names(min_lengths)


### Processing functions

# Function to process BLASTn output
process_blastn_output <- function(file_path) {
  if (file.info(file_path)$size == 0) {
    df <- as.data.frame(matrix(nrow = 0, ncol = 9))
    df[[1]] <- character(0)
    df[[9]] <- character(0)
  } else {
    df <- read.table(file_path, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  }
  if (ncol(df) != 9) stop("Expected nine BLAST columns: ", file_path) 
  colnames(df) <- c("Scaffold_Info", "Percentage_Similarity", "Gaps", "Mismatches", "Evalue", 
                     "Length", "Start_Position", "End_Position", "Nucleotide_Sequence") 
  
  df <- df %>% 
    separate(Scaffold_Info, into = c("Scaffold_Code", "Genus", "Species", "Other_Info"), 
             sep = "_", extra = "merge", fill = "right") %>% 
    mutate(Species_Name = paste(Genus, Species, sep = "_")) %>% 
    select(Scaffold_Code, Species_Name, Percentage_Similarity, Gaps, Mismatches, Evalue, Length, Start_Position, End_Position, Nucleotide_Sequence)
  return(df)
}


# Function to check if a sequence is trusted
is_trusted <- function(df, min_length) {
  df <- df %>%
    mutate(Trusted = (Percentage_Similarity > 75 & Gaps <= 0.1 * Length & Mismatches <= 0.25 * Length & Length >= min_length))
  return(df)
}

# Keep the best candidate per exon 1 start position
pair_exons <- function(exon1_df, exon2_df) {
  paired_exons <- exon1_df %>%
inner_join(exon2_df,by = c("Scaffold_Code", "Species_Name"),suffix = c("_Exon1", "_Exon2"),relationship = "many-to-many") %>%
    # Pairing exons within 1000 bp
    filter(abs(Start_Position_Exon1 - Start_Position_Exon2) <= 1000 |abs(End_Position_Exon1 - End_Position_Exon2) <= 1000) %>%

    # Keeping individual exon coordinates
    mutate(Start_Position = pmin(Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2),

      End_Position = pmax(Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2),

      Trusted_Pair = Trusted_Exon1 & Trusted_Exon2) %>%
    filter(Trusted_Pair) %>% # Remove untrusted pairs

    arrange(Species_Name,Scaffold_Code,desc(Percentage_Similarity_Exon1 + Percentage_Similarity_Exon2),Gaps_Exon1 + Gaps_Exon2,Mismatches_Exon1 + Mismatches_Exon2) %>%

    group_by(Species_Name, Scaffold_Code, Start_Position_Exon1) %>%
    slice(1) %>%
    ungroup() %>%

    # keep both individual and exon positions
    select(Scaffold_Code,Species_Name,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2,Nucleotide_Sequence_Exon1,
      Nucleotide_Sequence_Exon2,Trusted_Pair,Percentage_Similarity_Exon1,Percentage_Similarity_Exon2,Gaps_Exon1,Gaps_Exon2,Mismatches_Exon1,Mismatches_Exon2)

  # Ranking sequences for each species
  paired_exons <- paired_exons %>%
    arrange(Species_Name,desc(Percentage_Similarity_Exon1 + Percentage_Similarity_Exon2),Gaps_Exon1 + Gaps_Exon2,Mismatches_Exon1 + Mismatches_Exon2) %>%
    group_by(Species_Name) %>%
    mutate(Rank = row_number()) %>%
    ungroup()

  return(paired_exons)
}

# Function for generating species codes
generate_species_code <- function(species_name) {
  if (species_name == "Saguinus_oedipus") {
    return("Sagoe") # Avoid collision with Saimiri oerstedii.
  } else {
    parts <- unlist(strsplit(species_name, "_"))
    return(toupper(substr(parts[1], 1, 2)) %>% paste0(toupper(substr(parts[2], 1, 2))))
  }
}

# Function to write FASTA files.
write_fasta <- function(df, gene_name, file_suffix,
                        sequence_column, output_dir) {

  fasta_lines <- df %>%
    mutate(
      Species_Code = vapply(Species_Name, generate_species_code, character(1)),Header = paste0(">", Species_Code, "_", gene_name)) %>%
    select(Header, all_of(sequence_column)) %>%
    pivot_longer(cols = c(Header, all_of(sequence_column)),values_to = "Content") %>%
    pull(Content)

  file_name <- file.path(
    output_dir,
    paste0(gene_name, "_", file_suffix, ".fasta")
  )

  writeLines(fasta_lines, file_name)
}

# Function to calculate genomic boundaries of paired exons
add_gene_boundaries <- function(df) {
  df %>%
    mutate(
      Gene_Start = pmin(
        Start_Position_Exon1,
        End_Position_Exon1,
        Start_Position_Exon2,
        End_Position_Exon2
      ),
      Gene_End = pmax(
        Start_Position_Exon1,
        End_Position_Exon1,
        Start_Position_Exon2,
        End_Position_Exon2
      )
    )
}



### Batch processing all genes in a family

# Function to batch process genes
process_multiple_genes <- function(gene_files,min_lengths,output_dir) {

  results_list <- list()

  # Create output directories
  dir.create(output_dir,recursive = TRUE,showWarnings = FALSE)
  full_ranked_output_folder <- file.path(output_dir,"outputs","full_ranked_results")
  fasta_output_folder <- file.path(output_dir,"FASTA")

  dir.create(full_ranked_output_folder,recursive = TRUE,showWarnings = FALSE)
  dir.create(fasta_output_folder,recursive = TRUE,showWarnings = FALSE)

  # Process each gene
  for (gene_name in names(gene_files)) {

    message("Processing ", gene_name)

    # Extract input file paths
    file_path_exon1 <- gene_files[[gene_name]][["exon1"]]
    file_path_exon2 <- gene_files[[gene_name]][["exon2"]]

    if (is.null(file_path_exon1) || is.null(file_path_exon2)) {
      stop(paste("File path missing for", gene_name))
    }

    # Extract minimum lengths
    min_length_exon1 <- min_lengths[[gene_name]][["exon1"]]
    min_length_exon2 <- min_lengths[[gene_name]][["exon2"]]

    # Process BLASTn results
    blastn_exon1 <- process_blastn_output(file_path_exon1) %>%
      is_trusted(min_length_exon1)

    blastn_exon2 <- process_blastn_output(file_path_exon2) %>%
      is_trusted(min_length_exon2)

    # Pair exons
    paired_exons_df <- pair_exons(blastn_exon1,blastn_exon2)

    # Select top-ranked exon pairs
    rank1_df <- paired_exons_df %>%
      filter(Rank == 1)

    # Store individual exon coordinates
    results_list[[gene_name]] <- rank1_df %>%
      select(Species_Name,Scaffold_Code,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2) %>%
      mutate(Gene_Name = gene_name)

    # Save full-ranked results
    full_ranked_results_path <- file.path(full_ranked_output_folder,paste0(gene_name, "_full_ranked.csv"))

    write.csv(paired_exons_df,full_ranked_results_path,row.names = FALSE)

    # Write exon 1 and 2 FASTA
    write_fasta(rank1_df,gene_name,"exon1","Nucleotide_Sequence_Exon1",fasta_output_folder)
    write_fasta(rank1_df,gene_name,"exon2","Nucleotide_Sequence_Exon2",fasta_output_folder)

    # Concatenate exon sequences
    rank1_df <- rank1_df %>%
      mutate(Concatenated_Sequence = paste0(Nucleotide_Sequence_Exon1,Nucleotide_Sequence_Exon2))

    # Write concatenated FASTA
    write_fasta(rank1_df,gene_name,"concatenated","Concatenated_Sequence",fasta_output_folder)
  }

  # Combine gene results
  combined_results <- bind_rows(results_list) %>%
    select(Species_Name,Scaffold_Code,Gene_Name,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2) %>%
    arrange(Species_Name,Gene_Name)

  return(combined_results)
}

### Processing NW and OW files 

# Function to generate input file paths
generate_gene_files <- function(input_dir, gene_names, separator) {

  setNames(
    lapply(gene_names, function(gene) {

      list(
        exon1 = file.path(input_dir, paste0(gene, separator, "1_test.out")),
        exon2 = file.path(input_dir,paste0(gene, separator, "2_test.out")))}),
    gene_names )
}

# Generate OW and NW input file lists
gene_files_OW <- generate_gene_files(input_dir_OW,gene_names, separator_OW)
gene_files_NW <- generate_gene_files(input_dir_NW,gene_names, separator_NW)


# Create separate OW and NW output folders
output_dir_OW <- file.path(output_dir, "OW")
output_dir_NW <- file.path(output_dir, "NW")

dir.create(output_dir_OW,recursive = TRUE,showWarnings = FALSE)
dir.create(output_dir_NW,recursive = TRUE,showWarnings = FALSE)

## Processing OW NHPs

species_gene_positions_OW <- process_multiple_genes(gene_files_OW,min_lengths,output_dir_OW)
write.csv(species_gene_positions_OW,file.path(output_dir_OW, "species_gene_positions.csv"),row.names = FALSE) # Saving positions

## Processing NW NHPs

species_gene_positions_NW <- process_multiple_genes(gene_files_NW, min_lengths,output_dir_NW)
write.csv(species_gene_positions_NW, file.path(output_dir_NW, "species_gene_positions.csv"), row.names = FALSE) # Saving Positions

## Combining NW and OW

species_gene_positions <- bind_rows(species_gene_positions_OW %>% mutate(Group = "OW"),species_gene_positions_NW %>% mutate(Group = "NW")) %>%
  select(Group,Species_Name,Scaffold_Code,Gene_Name,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2) %>%
  arrange(Group,Species_Name,Gene_Name)

# Saving combined results
write.csv(species_gene_positions,file.path(output_dir,"species_gene_positions_combined.csv"),row.names = FALSE)


### Deduplicate Results

# Function to remove duplicates
remove_duplicates <- function(df, threshold = 15) {

  df <- df %>%
    add_gene_boundaries() %>%
    arrange(Species_Name,Scaffold_Code,Gene_Start) %>%
    group_by(Species_Name,Scaffold_Code) %>%
    mutate(Diff = Gene_Start - lag(Gene_Start),Duplicate_Group = cumsum(is.na(Diff) | Diff > threshold)) %>%
    ungroup()

  # Collect gene names for each group
  gene_names <- df %>%
    group_by(Species_Name,Scaffold_Code,Duplicate_Group) %>%
    summarise(Gene_Name = paste(sort(unique(Gene_Name)),collapse = "_"),.groups = "drop")

  # Select one complete exon pair per group
  cleaned_data <- df %>%
    group_by(Species_Name,Scaffold_Code,Duplicate_Group) %>%
    slice(1) %>%
    ungroup() %>%
    select(-Gene_Name) %>%
    left_join(gene_names,by = c("Species_Name","Scaffold_Code","Duplicate_Group")) %>%
    select(any_of("Group"),Species_Name,Scaffold_Code,Gene_Name,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2)

  return(cleaned_data)
}

# Remove duplicates from combined results
cleaned_data <- species_gene_positions %>%
  group_by(Group) %>%
  group_modify(~ remove_duplicates(.x)) %>%
  ungroup()

# Save cleaned combined results
write.csv(cleaned_data,file.path(output_dir,"species_gene_positions_cleaned_combined.csv"),
  row.names = FALSE)


### Finding and Defining "Extra genes"

full_ranked_folder_OW <- file.path(
  output_dir, "OW", "outputs", "full_ranked_results")

full_ranked_folder_NW <- file.path(
  output_dir, "NW", "outputs", "full_ranked_results")

# Combined top-ranked gene positions
top_ranked_file <- file.path(
  output_dir, "species_gene_positions_combined.csv")


#Loading in top ranked positions
top_ranked_positions <- read.csv(top_ranked_file,stringsAsFactors = FALSE)

# Add temporary genomic boundaries
top_ranked_positions <- top_ranked_positions %>%
  add_gene_boundaries()

# Function to load full-ranked files from one group.
load_full_ranked <- function(folder, group_label) {

  file_list <- list.files(folder,pattern = "_full_ranked\\.csv$",full.names = TRUE)
  file_list <- file_list[basename(file_list) %in% paste0(gene_names, "_full_ranked.csv")]

  if (length(file_list) == 0) {
    stop("No full-ranked files found in: ", folder)
  }

  results <- lapply(file_list, function(file) {

    # Extract gene name
    gene_name <- sub( "_full_ranked\\.csv$","",basename(file))

    # Read CSV
    df <- read.csv(file,stringsAsFactors = FALSE)

    # Add gene and group information
    df <- df %>%
      mutate(Gene_Name = gene_name,Group = group_label)

    return(df)
  })

  # Combine all non-empty results
  combined_results <- dplyr::bind_rows(results)

  return(combined_results)
}

# Load OW results
full_ranked_OW <- load_full_ranked(full_ranked_folder_OW,"OW")

# Load NW results
full_ranked_NW <- load_full_ranked(full_ranked_folder_NW,"NW")

# Combine OW and NW
full_ranked_data <- bind_rows(full_ranked_OW,full_ranked_NW) %>%
  add_gene_boundaries()

# Check data
cat("Total full-ranked exon pairs:", nrow(full_ranked_data), "\n")

### IDENTIFY EXTRA GENES ###

# Extract lower-ranked candidates
extra_genes <- full_ranked_data %>%
  filter(Rank > 1)

cat("Initial extra gene candidates:", nrow(extra_genes), "\n")

### REMOVE HITS MATCHING TOP-RANKED GENES ###

### REMOVE HITS MATCHING TOP-RANKED GENES ###

# Extract top-ranked genomic locations
# Calculate 15 bp tolerance boundaries
top_loci <- top_ranked_positions %>%
  mutate(Top_Start_Min = Gene_Start - 15,Top_Start_Max = Gene_Start + 15) %>%
  select(Group,Species_Name,Scaffold_Code,Top_Start_Min,Top_Start_Max)

# Remove extra gene candidates matching top-ranked loci
extra_genes <- extra_genes %>%
  anti_join(top_loci,by = join_by(Group,Species_Name, Scaffold_Code,
    between(Gene_Start,Top_Start_Min,Top_Start_Max)
    )
  )


### Remove duplicate "Extra" Genes

# Sort by genomic position
extra_genes <- extra_genes %>%
  arrange(Group,Species_Name,Scaffold_Code,Gene_Start,Rank,desc(Percentage_Similarity_Exon1)) %>%

  # Group hits within 100 bp
  group_by(Group,Species_Name,Scaffold_Code) %>%
  mutate(Duplicate_Group = cumsum(is.na(lag(Gene_Start)) |
      Gene_Start - lag(Gene_Start) > 100
    )
  ) %>%
  ungroup()

# Retain best-ranked exon pair per genomic group
extra_genes <- extra_genes %>%
  group_by(Group,Species_Name,Scaffold_Code,Duplicate_Group) %>%
  arrange(Rank,desc(Percentage_Similarity_Exon1),.by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

cat(
  "Extra genes after duplicate removal:",nrow(extra_genes),"\n"
)

### GENERATE EXTRA GENE NAMES ###

extra_genes <- extra_genes %>%
  separate(Species_Name,into = c("Genus", "Species"),sep = "_",remove = FALSE) %>%
  mutate(Genus_Abbrev = str_sub(Genus, 1, 3),
    Species_Abbrev = str_sub(Species, 1, 3),
    Base_Name = paste0(Genus_Abbrev,Species_Abbrev)) %>%
  group_by(Group,Species_Name) %>%
  arrange(Scaffold_Code,Gene_Start,.by_group = TRUE) %>%
  mutate(Extra_Index = row_number(),Extra_Name = paste0(Base_Name,"_",LETTERS[Extra_Index])) %>%
  ungroup()

# Check number of extra genes per species
if (any(extra_genes$Extra_Index > length(LETTERS))) {
  stop("More than 26 extra genes detected for a species.")
}

### SAVE EXTRA GENE POSITIONS ###

# Keep individual exon coordinates
extra_genes_positions <- extra_genes %>%
  select(Group,Extra_Name,Species_Name,Scaffold_Code,Gene_Name,Rank,Start_Position_Exon1,End_Position_Exon1,Start_Position_Exon2,End_Position_Exon2)

# Save combined extra gene positions
write.csv(extra_genes_positions,
file.path(output_dir,"extra_genes_positions_combined.csv"),
  row.names = FALSE
)

### GENERATE EXTRA GENE FASTAS ###

# Create combined FASTA output folder
fasta_output_folder <- file.path(output_dir,"FASTA_extra_genes")
dir.create(fasta_output_folder,recursive = TRUE,showWarnings = FALSE)

# Extract extra gene sequences
extra_gene_sequences <- extra_genes %>%
  select(Group,Extra_Name,Nucleotide_Sequence_Exon1,Nucleotide_Sequence_Exon2) %>%
  distinct(Group,Extra_Name,.keep_all = TRUE)

# Function to write named FASTA sequences
write_extra_fasta <- function(sequences, file_name) {

  if (!length(sequences)) {
    writeLines(character(0), file_name)
    return(invisible(NULL))
  }
  if (length(sequences) == 0L) {
    writeLines(character(0), file_name)
    return(invisible(NULL))
  }
  fasta_entries <- paste0(">",names(sequences),"\n",sequences,collapse = "\n")

  writeLines(fasta_entries,file_name)
}

# Create unique FASTA headers
extra_gene_sequences <- extra_gene_sequences %>%
  mutate(FASTA_Name = paste0(Group,"_",Extra_Name)
  )

# Generate exon 1 sequences
exon1_seqs <- setNames(extra_gene_sequences$Nucleotide_Sequence_Exon1,extra_gene_sequences$FASTA_Name)

# Generate exon 2 sequences
exon2_seqs <- setNames(extra_gene_sequences$Nucleotide_Sequence_Exon2,extra_gene_sequences$FASTA_Name)

# Generate concatenated sequences
concat_seqs <- setNames(
  paste0(extra_gene_sequences$Nucleotide_Sequence_Exon1,extra_gene_sequences$Nucleotide_Sequence_Exon2),extra_gene_sequences$FASTA_Name)

# Write exon 1 FASTA
write_extra_fasta(exon1_seqs,file.path(fasta_output_folder,"extra_genes_exon1.fasta"))

# Write exon 2 FASTA
write_extra_fasta(exon2_seqs,file.path(fasta_output_folder,"extra_genes_exon2.fasta"))

# Write concatenated FASTA
write_extra_fasta(concat_seqs,file.path(fasta_output_folder,"extra_genes_concatenated.fasta"))

### Final Check

cat("\nExtra gene identification complete!\n")
cat("Total extra genes identified:",nrow(extra_genes_positions),"\n")

# Summary by OW and NW
extra_genes_positions %>%
  count(Group, name = "Number_Extra_Genes")
