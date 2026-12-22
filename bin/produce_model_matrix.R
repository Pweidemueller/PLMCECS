#!/usr/bin/env Rscript

# Author: Paula Weidemueller
# Date Created: 2024-06-20
# Description: This script prepares and processes cell line data for creating a model matrix containing tissue and tissue:cancer driver interaction terms for a linear model, with  emptry interactions removed, duplicated columns merged and linearly dependent columns replaced by orthogonal vectors that span the space of the original columns.
#
# Inputs:
#   - basic_variables_path: Path to the R script containing basic variables and functions.
#   - celllines_meta_file: Path to the CSV file containing cell line metadata.
#   - cancer_driver_mutation_file: Path to the CSV file containing mutation data for cancer driver genes.
#   - outputfolder: Directory where the output CSV file will be saved.
#
# Outputs:
#   - model_matrix_raw.csv: A CSV file containing the raw model matrix with cell line IDs, tissue and tissue:cancer driver interaction terms.
#   - model_matrix.csv: A CSV file containing the model matrix with cell line IDs and linearly independent columns of different contexts.


suppressMessages(library(tidyverse))
suppressMessages(library(fullRankMatrix))

theme_set(theme_classic())
options(dplyr.summarise.inform = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Please provide four input arguments: <basic_variables_path> <celllines_meta_file> <cancer_driver_mutation_file> <outputfolder>", call. = FALSE)
}

basic_variables_path <- args[1]
celllines_meta_file <- args[2]
cancer_driver_mutation_file <- args[3]
outputfolder <- args[4]

source(basic_variables_path)

###########################
#### Data Preparation #####
###########################

# load annotation data for the cell lines (meta data)
celllines_meta = read_csv(celllines_meta_file,
                          col_types = cols(.default = col_character())) 

selected_mut <- read_csv(cancer_driver_mutation_file)

cancer_driver_genes <- unique(selected_mut$Gene)

###############################
#### Produce Model Matrix #####
###############################

## merge relevant data into one table for easy use with the linear model formulation
# some cell lines have more than one relevant mutation in the same gene -> I will deduplicate these entries as I'm not interested in the specific mutations
# remove duplicated rows for the specific combination of columns since I'm only interested in whether a cell line contains any mutation that is considered relevant for a given cancer driver.
# spread the cancer driver genes to columns and indicate whether a cell line has a relevant mutation in that gene (TRUE) or not (FALSE)
# make sure to include cell lines that do not have any mutations in a cancer driver (i.e. are not present in the selected_mut table)
# only keep tissues with mutated cell lines
tissues_relevant <- unique(selected_mut$Tissue)

print(sprintf("There are %i tissues with mutated cell lines. All cell lines of following tissues have no mutations in the cancer drivers: %s", length(tissues_relevant), paste(setdiff(unique(celllines_meta$Tissue), tissues_relevant), collapse = ", ")))

tmp <- celllines_meta %>%
  filter(Tissue %in% tissues_relevant) %>%
  select(dummyID, Tissue) 

selected_mut_wide <- selected_mut %>%
  select(dummyID, Gene, Tissue) %>%
  distinct() %>%
  mutate(mutated = TRUE) %>% 
  right_join(tmp, by=c('dummyID', 'Tissue')) %>% 
  spread(Gene, mutated, fill=FALSE)

model_matrix_raw <- model.matrix(as.formula(paste0("~ Tissue + ", paste0("Tissue:", cancer_driver_genes, collapse = "+"), "-1")), data=selected_mut_wide)
# add a column with the cell line IDs
model_matrix_raw <- as_tibble(model_matrix_raw) %>% 
  mutate(dummyID = selected_mut_wide$dummyID)

write_csv(model_matrix_raw, paste0(outputfolder, "model_matrix_raw.csv"))

mat <- as.matrix(select(model_matrix_raw, -dummyID))
results <- make_full_rank_matrix(mat, verbose = TRUE)
mat_red <- results$matrix
space_map <- results$space_list

print(sprintf("%i spaces of linearly dependent columns were created", length(space_map)))

# remove all tissue columns if the tissue itself is a linearly dependent with other cancer driver columns of the same tissue
tissues_keep <- grep("(:|AND|SPACE)", colnames(mat_red), value = TRUE, invert = TRUE)

# filter all columns that correspond to the tissues
# also figure out which spaces are part of these tissues

pattern_tissues <- paste(tissues_keep, collapse = "|")

spaces_keep <- character(0)
# check if any columns belonging to the selected tissues are in the space
for (space_name in names(space_map)) {
  hit <- grep(pattern_tissues, space_map[[space_name]], value = TRUE)
  if (length(hit) > 0) {
    spaces_keep <- union(spaces_keep, space_name)
  }
}
# check if any of the spaces belonging to the selected tissues are in the space
pattern_spaces <- paste(spaces_keep, collapse = "|")
for (space_name in names(space_map)) {
  hit <- grep(pattern_spaces, space_map[[space_name]], value = TRUE)
  if (length(hit) > 0) {
    spaces_keep <- union(spaces_keep, space_name)
  }
}

pattern <- paste(c(spaces_keep, tissues_keep), collapse = "|")

selected_entries <- grep(pattern, colnames(mat_red), value = TRUE)

model_matrix <- as_tibble(mat_red) %>% 
  select(any_of(selected_entries)) %>% 
  mutate(dummyID = model_matrix_raw$dummyID)

# remove cell lines that do not have any positive entries in the model matrix
model_matrix <- model_matrix %>% 
  filter(rowSums(select(., -dummyID)) > 0)

tissues_relevant <- paste0("Tissue", tissues_relevant)

print(sprintf("Out of %i tissues with mutated cell lines, %i were removed because they were indistinguishable from tissue:cancer driver contexts (linear dependencies or duplicated). All cell lines of these tissues were removed", length(unique(selected_mut$Tissue)), length(unique(selected_mut$Tissue)) - length(unique(tissues_keep))))
print(sprintf("Following tissues were removed: %s", paste(setdiff(unique(tissues_relevant), unique(tissues_keep)), collapse = ", ")))
print(sprintf("The final model matrix has %i cell lines and %i contexts", nrow(model_matrix), ncol(model_matrix) - 1))

write_csv(model_matrix, paste0(outputfolder, "model_matrix.csv"))

if (!dir.exists("SPACES")) {
  dir.create("SPACES")
}

for (name in names(space_map)) {
  space_file <- paste0("SPACES/", name, ".txt")
  writeLines(space_map[[name]], con = space_file)
}



