#!/usr/bin/env Rscript

# Author: Paula Weidemueller
# Date Created: 2024-06-17
# Description: This script prepares cell line data by creating a common cell line ID (`dummyID`) and integrates tissue information between the Sanger and Broad Institute annotations. The tissue annotation of Sanger, but mutational annotation of Broad will be used. The script also converts the essentiality data from wide to long format.
# Inputs:
#   - cln_meta_DepMap: Path to Broad's DepMap cell line metadata CSV file.
#   - cln_meta_CMP: Path to Sanger's Cell Model Passports cell line metadata CSV file.
#   - integrated_lfc_file: Path to the integrated CRISPR LFC file (tab-delimited).
#   - mutations_file: Path to Broad's mutations CSV file.
#   - output_dir: Directory where output files will be saved.
# Outputs:
#   - cell_lines.txt: A text file listing the dummy IDs of the cell lines.
#   - cell_line_metadata.csv: A CSV file with the combined cell line metadata.
#   - cell_line_metadata.csv: A CSV file with the essentiality data in long format.
#   - cell_line_mutations.csv: A CSV file with the cell line mutations.

suppressPackageStartupMessages(library(tidyverse))

###########################
#### Data Preparation #####
###########################
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("Five arguments must be provided: <cln_meta_DepMap> <cln_meta_CMP> <integrated_lfc_file> <mutations_file> <output_dir>")
}

cln_meta_DepMap_file <- args[1]
cln_meta_CMP_file <- args[2]
integrated_lfc_file <- args[3]
mutations_file <- args[4]
outputfolder <- args[5]

# Load cell line metadata, integrated dataset and mutational annotation
cln_meta_DepMap <- suppressMessages(read_csv(cln_meta_DepMap_file,
  col_select = c("ModelID", "CellLineName", "StrippedCellLineName", "SampleCollectionSite", "PatientMolecularSubtype", "PrimaryOrMetastasis", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "LegacyMolecularSubtype", "LegacySubSubtype", "CCLEName", "SangerModelID", "COSMICID")
))

cln_meta_CMP <- suppressMessages(read_csv(cln_meta_CMP_file,
  col_select = c("model_id", "model_name", "tissue", "cancer_type", "sample_site", "tissue_status", "COSMIC_ID", "BROAD_ID", "CCLE_ID")
))

integrated_lfc_qn <- suppressMessages(read_delim(integrated_lfc_file, delim = "\t") %>%
  rename(Gene = names(.)[1]))

cls_mut <- suppressMessages(read_csv(mutations_file))

# Extract cell lines of the two projects
celllines <- colnames(integrated_lfc_qn)[2:dim(integrated_lfc_qn)[2]]
broad_cls <- celllines[grepl("ACH", celllines)]
sanger_cls <- celllines[grepl("SIDM", celllines)]

# Filter metadata for broad and sanger cell lines
broad_meta <- cln_meta_DepMap %>%
  filter((SangerModelID %in% sanger_cls) | (ModelID %in% broad_cls)) %>%
  select(ModelID, SangerModelID, COSMICID, CellLineName, StrippedCellLineName, OncotreeLineage) %>%
  rename_with(~ paste0("DepMap_", .))

sanger_meta <- cln_meta_CMP %>%
  filter((model_id %in% sanger_cls) | (BROAD_ID %in% broad_cls)) %>%
  select(BROAD_ID, model_id, model_name, COSMIC_ID, tissue, cancer_type) %>%
  rename_with(~ paste0("CMP_", .)) %>%
  rename(tissue = CMP_tissue)

# Check for discrepancies between the two metadata files
# # three ModelID cell lines are only in the broad metadata: "ACH-000467" "ACH-000833" "ACH-001227"
# # 283 model_id cell lines are only in the sanger metadata
# # 5 BROAD_ID cell lines are only in the sanger metadata: "ACH-001173" "ACH-001957" "ACH-001956" "ACH-002315" "ACH-001955"
# # one cell line has different DepMap IDs annotated: SIDM00399 -> "ACH-002315" (in sanger) and "ACH-001227" (in broad, "ACH-002315" doesn't exist in broad_meta)
# # will go with the broad annotation
only_broad_cls <- setdiff(broad_meta$DepMap_ModelID, sanger_meta$CMP_BROAD_ID)
only_sanger_cls <- setdiff(sanger_meta$CMP_model_id, broad_meta$DepMap_SangerModelID)
only_broad_cls_CMP <- setdiff(sanger_meta$CMP_BROAD_ID, broad_meta$DepMap_ModelID)

cls_meta_tissue <- broad_meta %>% left_join(sanger_meta %>% filter(!(is.na(CMP_BROAD_ID))), by = c("DepMap_ModelID" = "CMP_BROAD_ID"))
# tmp = cls_meta_tissue %>% filter(!(is.na(SangerModelID)), !(is.na(model_id)))
# print(all(tmp$SangerModelID==tmp$model_id))
#
# cls_meta_tissue_sangerid <- broad_meta %>% filter(!(is.na(SangerModelID))) %>% left_join(sanger_meta, by=c('SangerModelID'='model_id'))
# tmp = cls_meta_tissue_sangerid %>% filter(!(is.na(BROAD_ID)), !(is.na(ModelID)))
# print(all(tmp$ModelID==tmp$BROAD_ID))
# tmp %>% filter(ModelID!=tmp$BROAD_ID)
#
# only_broad_cls_lin <- broad_meta %>% filter(ModelID  %in% only_broad_cls) %>% pull(OncotreeLineage)
# # check what's the best mapping of the Broad lineage to the Sanger tissue
# cls_meta_tissue %>%
#   filter(OncotreeLineage %in% only_broad_cls_lin) %>%
#   unite('tissue_dict', c('OncotreeLineage', 'tissue')) %>%
#   pull(tissue_dict) %>%
#   unique() %>%
#   sort()
#
# # annotations between broad and sanger mostly agree with some disagreements:
# cls_meta_tissue %>%
#   unite('tissue_dict', c('OncotreeLineage', 'tissue')) %>%
#   pull(tissue_dict) %>%
#   table

####################################
#### HARMONISE CELL LINE NAMES #####
####################################

# I will use the Sanger tissue annotation

# for the three cell lines in broad I will manually fill the tissue annotation
# check what the Broad annotation is and match the Sanger dictionary of tissues
# cls_meta_tissue %>% filter(ModelID %in% only_broad_cls)
cls_meta_tissue <- cls_meta_tissue %>%
  mutate(tissue = replace(tissue, DepMap_ModelID == "ACH-000467", "Large Intestine")) %>%
  mutate(tissue = replace(tissue, DepMap_ModelID == "ACH-000833", "Soft Tissue")) %>%
  mutate(tissue = replace(tissue, DepMap_ModelID == "ACH-001227", "Head and Neck"))

print(sprintf("Number of cell lines in cell line metadata that intersect with essentiality data: %d", nrow(cls_meta_tissue)))
print(sprintf("Number of tissues in cell line metadata: %d", length(unique(cls_meta_tissue$tissue))))

# Replace whitespaces in tissue annotations and create dummy IDs
cls_meta_tissue <- cls_meta_tissue %>%
  mutate(Tissue = gsub(" ", "_", tissue)) %>%
  unite("dummyID",DepMap_ModelID, CMP_model_id, sep = "_", na.rm = TRUE, remove = FALSE)

cell_line_DepMap2dummy <- cls_meta_tissue %>% pull(dummyID, name = DepMap_ModelID)
cell_line_Sanger2dummy <- cls_meta_tissue %>% pull(dummyID, name = CMP_model_id)

# Set cell line names in the CRISPR file to dummy IDs
tmp <- colnames(integrated_lfc_qn)
colnames(integrated_lfc_qn) <- ifelse(tmp %in% names(cell_line_DepMap2dummy), cell_line_DepMap2dummy[tmp],
  ifelse(tmp %in% names(cell_line_Sanger2dummy), cell_line_Sanger2dummy[tmp], tmp)
)

# Convert essentiality table from wide format to long format
essentiality_qn <- integrated_lfc_qn %>%
  gather(dummyID, essentiality_score, colnames(integrated_lfc_qn)[-grep("Gene", colnames(integrated_lfc_qn))])

# Set cell line names in the mutation file to dummy IDs and filter for cell lines with CRISPR data
cls_mut <- cls_mut %>%
  select(HugoSymbol, ModelID, Chrom, Pos, Ref, Alt, ProteinChange, VariantType, VariantInfo, Hotspot, VepImpact, OncogeneHighImpact, TumorSuppressorHighImpact, VepClinSig) %>%
  rename(Gene = HugoSymbol) %>%
  filter(ModelID %in% cls_meta_tissue$DepMap_ModelID) %>%
  mutate(dummyID = cell_line_DepMap2dummy[ModelID])

print(sprintf("Number of cell lines in mutation data that are in metadata: %d", length(unique(cls_mut$dummyID))))

# Only use cell lines that have essentiality, meta and mutational information
intersect_cell_lines <- intersect(intersect(cls_meta_tissue$dummyID, essentiality_qn$dummyID), cls_mut$dummyID)
print(sprintf("Number of cell lines for which there is mutation, meta and essentiality data: %d", length(intersect_cell_lines)))

cls_meta_tissue <- filter(cls_meta_tissue, dummyID %in% intersect_cell_lines)
essentiality_qn <- filter(essentiality_qn, dummyID %in% intersect_cell_lines)
cls_mut <- filter(cls_mut, dummyID %in% intersect_cell_lines)

write_lines(sort(cls_meta_tissue$dummyID), paste0(outputfolder, "cell_lines.txt"))
write_csv(essentiality_qn, paste0(outputfolder, "cell_line_essentiality.csv"))
write_csv(cls_meta_tissue, paste0(outputfolder, "cell_line_metadata.csv"))
write_csv(cls_mut, paste0(outputfolder, "cell_line_mutations.csv"))
