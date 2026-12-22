#!/usr/bin/env Rscript
#
# cancerdrivers_genieLOF.R
#
# Clinical validation: LOF mutation burden across gene essentiality categories
# using AACR GENIE v19 + COSMIC CMC hotspot annotations.
#
# Originally extracted from lof_analysis_genie.Rmd (Benjamin D. Maier).
# Refactored to accept command-line arguments for Nextflow integration.

# ---------------------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------------------
library(data.table)
library(tidyverse)
library(rstatix)
library(ggpubr)
library(ggsignif)
library(scales)
library(readxl)

# ---------------------------------------------------------------------------
# CLI arguments
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 16) {
  stop(paste(
    "Usage: cancerdrivers_genieLOF.R",
    "<CDincrease> <Tincrease> <CDdecrease> <Tdecrease>",
    "<gene_annot_core_never> <mutations> <cna> <clinical_sample>",
    "<gene_matrix> <gene_panel_dir> <cosmic_cmc> <gofcards_xlsx>",
    "<tissue_mapping> <tsg_genes> <not_context_essential> <output_dir>"
  ))
}

cd_increase.file     <- args[1]
t_increase.file      <- args[2]
cd_decrease.file     <- args[3]
t_decrease.file      <- args[4]
gene_annot.file      <- args[5]
mutation.file        <- args[6]
cna.file             <- args[7]
sample.file          <- args[8]
gene_matrix.file     <- args[9]
gene_panel_dir       <- args[10]
cosmic_mutations.file <- args[11]
GoF_cards.file       <- args[12]
tissue_mapping.file  <- args[13]
tsg.file             <- args[14]
not_context_essential.file <- args[15]
output_dir           <- args[16]


# ---------------------------------------------------------------------------
# Output directories
# ---------------------------------------------------------------------------
context_class_increase_dir  <- file.path(output_dir, "context_classification_increase")
context_class_decrease_dir  <- file.path(output_dir, "context_classification_decrease")
context_class_combined_dir  <- file.path(output_dir, "context_classification_combined")
patient_driver_dir          <- file.path(output_dir, "patient_cancer_driver")
gene_matrix_dir             <- file.path(output_dir, "gene_matrix")
tmb_dir                     <- file.path(output_dir, "tmb")
tmb_decrease_dir            <- file.path(output_dir, "tmb_decrease")
tmb_combined_dir            <- file.path(output_dir, "tmb_combined")
tissue_mutation_dir         <- file.path(output_dir, "tissue_mutation")
tissue_cna_dir              <- file.path(output_dir, "tissue_cna")
tissue_lof_dir              <- file.path(output_dir, "tissue_lof")
tissue_patient_dir          <- file.path(output_dir, "tissue_patient")
plots_dir                   <- file.path(output_dir, "plots")

for (d in c(context_class_increase_dir, context_class_decrease_dir,
            context_class_combined_dir,
            patient_driver_dir, gene_matrix_dir, tmb_dir, tmb_decrease_dir,
            tmb_combined_dir,
            tissue_mutation_dir, tissue_cna_dir,
            tissue_lof_dir, tissue_patient_dir,
            plots_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ---------------------------------------------------------------------------
# Capture all console output (print/cat/message) to a log file
# ---------------------------------------------------------------------------
log_file <- file.path(output_dir, "output_cancerdrivers_genieLOF.txt")
sink(log_file, split = TRUE)
msg_con <- file(log_file, open = "at")
sink(msg_con, type = "message")
on.exit({
  sink(type = "message")
  close(msg_con)
  sink()
}, add = TRUE)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
LOF_types <- c(
  "Nonsense_Mutation",
  "Frame_Shift_Del",
  "Frame_Shift_Ins",
  "Splice_Site",
  "Translation_Start_Site",
  "Nonstop_Mutation"
)

context_association_categories <- c("significant")

# Drop potential (and any other non-significant) rows from a sign-or-potential
# association table. Called once per table, before any gene set is derived.
filter_significant_associations <- function(associations, label) {
  n_before <- nrow(associations)
  filtered <- associations %>%
    dplyr::filter(association_classification %in% context_association_categories)
  message(
    "Retaining ", nrow(filtered), " ", label,
    " rows with association_classification in {",
    paste(context_association_categories, collapse = ", "),
    "}; excluded ", n_before - nrow(filtered), " rows."
  )
  filtered
}

# ---------------------------------------------------------------------------
# 1. Load GENIE mutation and clinical data
# ---------------------------------------------------------------------------
message("Loading GENIE mutation and clinical data...")

mutations <- fread(mutation.file) %>%
  dplyr::select(
    Hugo_Symbol, Entrez_Gene_Id, NCBI_Build,
    Chromosome, Start_Position, End_Position, Strand,
    Variant_Classification, Variant_Type,
    Tumor_Sample_Barcode, Tumor_Seq_Allele2
  )

cna     <- fread(cna.file)
sample  <- fread(sample.file, skip = 4, header = TRUE)

# ---------------------------------------------------------------------------
# 2. Annotate COSMIC hotspot mutations
# ---------------------------------------------------------------------------
message("Annotating COSMIC hotspot mutations...")

cosmic_mutations <- fread(cosmic_mutations.file) %>%
  dplyr::filter(COSMIC_SAMPLE_MUTATED >= 10) %>%
  dplyr::select(
    GENE_NAME,
    `Mutation genome position GRCh37`,
    GENOMIC_MUT_ALLELE_SEQ
  ) %>%
  dplyr::mutate(GENOMIC_MUT_ALLELE_SEQ = ifelse(
    GENOMIC_MUT_ALLELE_SEQ == "", "-", GENOMIC_MUT_ALLELE_SEQ
  )) %>%
  tidyr::separate(`Mutation genome position GRCh37`,
           into = c("Chromosome", "Position"), sep = ":") %>%
  tidyr::separate(Position,
           into = c("Start_Position", "End_Position"), sep = "-") %>%
  dplyr::mutate(Start_Position = as.integer(Start_Position)) %>%
  distinct()

hotspot_patient_mutations <- mutations %>%
  dplyr::select(Tumor_Sample_Barcode, Hugo_Symbol,
                Chromosome, Start_Position, Tumor_Seq_Allele2) %>%
  distinct() %>%
  dplyr::mutate(Chromosome = gsub("^chr", "", Chromosome)) %>%
  inner_join(
    cosmic_mutations %>%
      dplyr::mutate(Chromosome = gsub("^chr", "", Chromosome)),
    by = c("Start_Position",
           "Chromosome",
           "Tumor_Seq_Allele2" = "GENOMIC_MUT_ALLELE_SEQ")
  ) %>%
  group_by(Hugo_Symbol, Tumor_Sample_Barcode) %>%
  summarise(.groups = "drop")

rm(cosmic_mutations)

# ---------------------------------------------------------------------------
# 3. Filter GOF mutations (GoFCards)
# ---------------------------------------------------------------------------
message("Filtering GOF mutations...")

GOF_cards <- read_xlsx(GoF_cards.file) %>%
  dplyr::select(genesymbol, chr, hg19start, hg19end, alt) %>%
  mutate(GOF = TRUE) %>%
  distinct()

gof_mutations <- mutations %>% left_join(
  GOF_cards,
  by = c(
    "Hugo_Symbol" = "genesymbol",
    "Chromosome" = "chr",
    "Start_Position" = "hg19start",
    "End_Position" = "hg19end",
    "Tumor_Seq_Allele2" = "alt"
  )
) %>%
  dplyr::filter(GOF) %>%
  group_by(Hugo_Symbol, Tumor_Sample_Barcode) %>%
  summarise(.groups = "drop")

fwrite(x = gof_mutations,
       file = file.path(output_dir, "gof_mutations_long.csv"))

# ---------------------------------------------------------------------------
# 4. Filter LOF mutations
# ---------------------------------------------------------------------------
message("Filtering LOF mutations...")

lof_mutations <- mutations %>%
  dplyr::filter(Variant_Classification %in% LOF_types) %>%
  dplyr::select(Hugo_Symbol, Entrez_Gene_Id, Tumor_Sample_Barcode) %>%
  distinct()
fwrite(x = lof_mutations,
       file = file.path(output_dir, "lof_mutations_long.csv"))

rm(mutations)
gc()

# ---------------------------------------------------------------------------
# 5. LOF/GOF distribution plot
# ---------------------------------------------------------------------------
lof_gof_counts <- bind_rows(
  lof_mutations %>% mutate(LOF = 1, GOF = 0),
  gof_mutations %>% mutate(LOF = 0, GOF = 1)
) %>%
  group_by(Tumor_Sample_Barcode) %>%
  summarise(
    LOF = sum(LOF, na.rm = TRUE),
    GOF = sum(GOF, na.rm = TRUE),
    .groups = "drop"
  )

lof_gof_long <- lof_gof_counts %>%
  pivot_longer(cols = c(LOF, GOF),
               names_to = "Mutation_Type",
               values_to = "Count")

lof_gof_hist <- ggplot(lof_gof_long, aes(x = Count, fill = Mutation_Type)) +
  geom_histogram(binwidth = 10, position = "dodge", boundary = 0) +
  scale_y_log10(labels = comma) +
  scale_fill_manual(values = c("LOF" = "steelblue", "GOF" = "darkorange")) +
  labs(
    title = "Distribution of LOF and GOF Events per Patient",
    subtitle = "Log-scaled patient counts",
    x = "Number of Mutation Events",
    y = "Number of Patients",
    fill = "Mutation Type"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "grey40"),
    axis.text = element_text(color = "black"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(plots_dir, "LOF_GOF_distribution.pdf"),
       plot = lof_gof_hist, width = 7, height = 5)

# ---------------------------------------------------------------------------
# 6. Tissue annotation and age filtering
# ---------------------------------------------------------------------------
message("Annotating samples with tissue labels and filtering by age...")

tissue_mapping <- fread(tissue_mapping.file, sep = ",")

sample_annotated_raw <- sample %>%
  left_join(tissue_mapping, by = c("CANCER_TYPE", "CANCER_TYPE_DETAILED")) %>%
  mutate(
    AGE_AT_SEQ_REPORT = gsub(">", "", AGE_AT_SEQ_REPORT),
    AGE_AT_SEQ_REPORT = as.character(AGE_AT_SEQ_REPORT),
    age_category = case_when(
      is.na(AGE_AT_SEQ_REPORT) ~ "Missing",
      tolower(trimws(AGE_AT_SEQ_REPORT)) %in% c("unknown", "not reported") ~ "Unknown",
      tolower(trimws(AGE_AT_SEQ_REPORT)) %in% c("withheld") ~ "Withheld",
      grepl("^<", trimws(AGE_AT_SEQ_REPORT)) ~ "Censored (< age)",
      suppressWarnings(is.na(as.numeric(AGE_AT_SEQ_REPORT))) ~ "Non-numeric",
      TRUE ~ "Valid"
    ),
    age_num = suppressWarnings(as.numeric(gsub(">", "", AGE_AT_SEQ_REPORT)))
  )

excluded_summary <- sample_annotated_raw %>%
  filter(age_category != "Valid" | age_num < 18) %>%
  mutate(
    exclusion_reason = case_when(
      age_category != "Valid" ~ age_category,
      age_num < 18 ~ "Under 18"
    )
  ) %>%
  count(exclusion_reason, name = "n") %>%
  arrange(desc(n))

total_excluded <- sum(excluded_summary$n)
message("Number of patients excluded based on age criteria: ", total_excluded)

if (nrow(excluded_summary) > 0) {
  message("Breakdown of excluded patients:")
  apply(excluded_summary, 1, function(row) {
    message("  - ", row[["exclusion_reason"]], ": ", row[["n"]])
  })
}

sample_annotated <- sample_annotated_raw %>%
  filter(age_category == "Valid", age_num >= 18)

ggsave(file.path(plots_dir, "age_distribution.pdf"),
       plot = ggplot(sample_annotated, aes(x = age_num)) +
         geom_histogram(binwidth = 5, fill = "steelblue", color = "white") +
         labs(title = "Age Distribution of Adult Cancer Patients",
              x = "Age at Sequencing", y = "Number of Patients") +
         theme_minimal(),
       width = 7, height = 5)

tissues <- unique(tissue_mapping$Tissue)
rm(tissue_mapping, sample, sample_annotated_raw)

# ---------------------------------------------------------------------------
# 7. CNA long-format conversion
# ---------------------------------------------------------------------------
cna_long_file <- file.path(output_dir, "cna_long.csv")

if (!file.exists(cna_long_file)) {
  message("Pivoting CNA matrix to long format (first run only)...")
  cna_long <- melt(
    cna,
    id.vars = "Hugo_Symbol",
    variable.name = "Sample",
    value.name = "value",
    na.rm = TRUE
  )[value != 0]
  rm(cna)
  gc()
  fwrite(cna_long, cna_long_file)
} else {
  rm(cna)
}

cna_long <- fread(cna_long_file)

# ---------------------------------------------------------------------------
# 8. Gene panel parsing
# ---------------------------------------------------------------------------
message("Parsing gene panel definitions...")

gene_panel_files <- list.files(gene_panel_dir, full.names = TRUE)

read_panel <- function(file) {
  lines     <- readLines(file, warn = FALSE)
  stable_id <- str_remove(lines[1], "stable_id:\\s*")
  n_genes   <- str_extract(lines[2], "Number of Genes -\\s*\\d+") %>%
    str_extract("\\d+") %>%
    as.integer()
  genes     <- str_remove(lines[3], "gene_list:\\s*") %>%
    str_split("\\t") %>%
    unlist()
  tibble(stable_id, number_of_genes = n_genes, gene = genes)
}

all_gene_panels <- map_dfr(gene_panel_files, read_panel)
fwrite(all_gene_panels, file.path(output_dir, "all_gene_panels_long.csv"))

# ---------------------------------------------------------------------------
# 9. Filter patients to those with panel coverage
# ---------------------------------------------------------------------------
gene_matrix_filtered <- fread(gene_matrix.file) %>%
  dplyr::filter(mutations %in% all_gene_panels$stable_id & cna %in% all_gene_panels$stable_id)

patient_number <- length(unique(sample_annotated$SAMPLE_ID))
sample_annotated <- sample_annotated %>% dplyr::filter(
  SAMPLE_ID %in% gene_matrix_filtered$SAMPLE_ID
)
patient_number_filtered <- length(unique(sample_annotated$SAMPLE_ID))
message(paste("Filtered:", patient_number - patient_number_filtered,
              "patients due to lack of matching mutation or cna data.",
              "Retaining", patient_number_filtered, "patients."))

# ---------------------------------------------------------------------------
# 10. Load essentiality annotations
# ---------------------------------------------------------------------------
all_genes <- unique(all_gene_panels$gene)

message("Loading essentiality annotations...")

CD_increase <- filter_significant_associations(
  fread(cd_increase.file), "CD-increase"
)
T_increase <- filter_significant_associations(
  fread(t_increase.file), "tissue-increase"
)
CD_decrease <- filter_significant_associations(
  fread(cd_decrease.file), "CD-decrease"
)
T_decrease <- filter_significant_associations(
  fread(t_decrease.file), "tissue-decrease"
)
not_context_essential <- fread(not_context_essential.file)

essential_genes_increase <- unique(c(
  CD_increase %>% dplyr::pull(Gene),
  T_increase  %>% dplyr::pull(Gene)
))

essential_genes_decrease <- unique(c(
  CD_decrease %>% dplyr::pull(Gene),
  T_decrease  %>% dplyr::pull(Gene)
))

# Core-essential and never-essential from gene_annotation_core_never_context.csv
# Core genes: CoRe_FiPer_AUC (FiPer pan-core set used across PLMCECS).
gene_annot <- fread(gene_annot.file)

all_genes_PLMCECS <- gene_annot$Gene

core_essential_genes <- gene_annot %>%
  dplyr::filter(CoRe_FiPer_AUC == TRUE) %>%
  dplyr::pull(Gene)

never_essential_genes <- gene_annot %>%
  dplyr::filter(
    CoRe_BAGEL_never == TRUE,
    CoRe_FiPer_AUC == FALSE
  ) %>%
  dplyr::pull(Gene)

tsg       <- fread(tsg.file)
tsg_genes <- unique(tsg$GeneSymbol)

# ---------------------------------------------------------------------------
# 11. Subset tissues to those annotated in PLMCECS
# ---------------------------------------------------------------------------
plmcecs_tissues <- unique(c(CD_increase$Tissues, CD_decrease$Tissues,
                            T_increase$Tissues, T_decrease$Tissues))
removed <- setdiff(tissues, plmcecs_tissues)
tissues <- intersect(tissues, plmcecs_tissues)

cat(paste0("Removed (", length(removed), "):"), paste(removed, collapse = ", "), "\n")
cat(paste0("Remaining (", length(tissues), "):"), paste(tissues, collapse = ", "), "\n")

# ---------------------------------------------------------------------------
# 12. Per-tissue stratification and gene classification
# ---------------------------------------------------------------------------
message("Stratifying data by tissue and classifying genes...")

for (tissue in tissues) {

  message("  Processing tissue: ", tissue)

  tissue_patients <- sample_annotated %>%
    dplyr::filter(Tissue == tissue)

  tissue_mutations <- lof_mutations %>%
    dplyr::filter(Tumor_Sample_Barcode %in% tissue_patients$SAMPLE_ID)

  tissue_hotspot_mutations <- hotspot_patient_mutations %>%
    dplyr::filter(Tumor_Sample_Barcode %in% tissue_patients$SAMPLE_ID)

  tissue_cna <- cna_long %>%
    dplyr::filter(Sample %in% tissue_patients$SAMPLE_ID)

  fwrite(tissue_patients,
         file.path(tissue_patient_dir, paste0(tissue, "_patient.csv")))
  fwrite(tissue_mutations,
         file.path(tissue_mutation_dir, paste0(tissue, "_mutations.csv")))
  fwrite(tissue_cna,
         file.path(tissue_cna_dir, paste0(tissue, "_cna.csv")))

  tissue_CDincrease <- CD_increase %>%
    dplyr::filter(
      Tissues == tissue,
    ) %>%
    dplyr::select(Gene, Cancer_Driver, gene_classification)


  tissue_CDdecrease <- CD_decrease %>%
    dplyr::filter(
      Tissues == tissue,
    ) %>%
    dplyr::select(Gene, Cancer_Driver, gene_classification)

  tissue_drivers <- union(
    unique(tissue_CDincrease$Cancer_Driver),
    unique(tissue_CDdecrease$Cancer_Driver)
  )

  tissue_Tincrease <- T_increase %>%
    dplyr::filter(
      Tissues == tissue,
    ) %>%
    dplyr::pull(Gene)

  tissue_Tdecrease <- T_decrease %>%
    dplyr::filter(
      Tissues == tissue,
    ) %>%
    dplyr::pull(Gene)

  for (driver in tissue_drivers) {

    context <- tissue_CDincrease %>%
      dplyr::filter(Cancer_Driver == driver) %>%
      dplyr::pull(Gene)

    context_decrease <- tissue_CDdecrease %>%
      dplyr::filter(Cancer_Driver == driver) %>%
      dplyr::pull(Gene)

    not_context_essential_context <- not_context_essential %>%
      dplyr::filter(context == tissue | context == paste0(context, ":", driver)) %>%
      dplyr::pull(Gene)

    gene_classification <- data.frame(Gene = all_genes, Status = NA) %>%
      mutate(
        is_cancer_driver = Gene == driver,
        Status = case_when(
          Gene %in% core_essential_genes       ~ "core",
          Gene %in% c(context, tissue_Tincrease) ~ "context", 
          Gene %in% essential_genes_increase ~ "non",
          Gene %in% never_essential_genes      ~ "never",
          TRUE                                 ~ "NA"
        ),
        is_tsg = Gene %in% tsg_genes
      )

    fwrite(
      gene_classification,
      file.path(context_class_increase_dir,
                paste0(tissue, "_", driver, "_gene_classification.csv"))
    )

    gene_classification_decrease <- data.frame(Gene = all_genes, Status = NA) %>%
      mutate(
        is_cancer_driver = Gene == driver,
        Status = case_when(
          Gene %in% core_essential_genes       ~ "core",
          Gene %in% c(context_decrease, tissue_Tdecrease) ~ "context", 
          Gene %in% essential_genes_decrease ~ "non",
          Gene %in% never_essential_genes      ~ "never",
          TRUE                                 ~ "NA"
        ),
        is_tsg = Gene %in% tsg_genes
      )

    fwrite(
      gene_classification_decrease,
      file.path(context_class_decrease_dir,
                paste0(tissue, "_", driver, "_gene_classification.csv"))
    )

    gene_classification_combined <- data.frame(Gene = all_genes, Status = NA) %>%
      mutate(
        is_cancer_driver = Gene == driver,
        Status = case_when(
          Gene %in% core_essential_genes ~ "core",
          Gene %in% c(context, tissue_Tincrease) ~ "context",
          Gene %in% c(context_decrease, tissue_Tdecrease) ~ "context_decrease",
          Gene %in% all_genes_PLMCECS ~ "no_called_context",
          TRUE ~ "NA"
        ),
        is_tsg = Gene %in% tsg_genes
      )

    fwrite(
      gene_classification_combined,
      file.path(context_class_combined_dir,
                paste0(tissue, "_", driver, "_gene_classification.csv"))
    )
  }

  tissue_mutations_cna <- rbind(
    tissue_mutations %>%
      dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode),
    tissue_cna %>%
      dplyr::filter(value <= -1) %>%
      dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode = Sample)
  ) %>%
    distinct()

  fwrite(tissue_mutations_cna,
         file.path(tissue_lof_dir, paste0(tissue, "_mutations_cna.csv")))

  driver_wide <- tissue_hotspot_mutations %>%
    mutate(present = TRUE) %>%
    filter(Hugo_Symbol %in% tissue_drivers) %>%
    distinct(Tumor_Sample_Barcode, Hugo_Symbol, .keep_all = TRUE) %>%
    pivot_wider(
      names_from  = Hugo_Symbol,
      values_from = present,
      values_fill = FALSE
    )

  missing_genes <- setdiff(tissue_drivers, names(driver_wide))
  if (length(missing_genes) > 0) {
    driver_wide[missing_genes] <- FALSE
  }

  patient_cancer_driver <- tissue_patients %>%
    dplyr::select(Tumor_Sample_Barcode = SAMPLE_ID) %>%
    left_join(driver_wide, by = "Tumor_Sample_Barcode") %>%
    mutate(across(all_of(tissue_drivers), ~ replace_na(.x, FALSE)))

  patient_cancer_driver <- patient_cancer_driver %>%
    mutate(driver_count = rowSums(across(all_of(tissue_drivers))))

  fwrite(patient_cancer_driver,
         file.path(patient_driver_dir, paste0(tissue, ".csv")))
}

rm(tissue_cna, tissue_mutations, tissue_mutations_cna, tissue_patients)
gc()

# ---------------------------------------------------------------------------
# 13. Wide binary gene alteration matrices
# ---------------------------------------------------------------------------
# Include every assayed tissue sample, including those with no LOF/CNA event.
# Unaltered panel genes are FALSE and contribute to the prevalence denominator.
message("Building wide gene alteration matrices...")

mutation_cna_files <- list.files(
  path       = tissue_lof_dir,
  pattern    = "_mutations_cna.csv",
  full.names = TRUE
)

all_gene_panels  <- fread(file.path(output_dir, "all_gene_panels_long.csv"))
data_gene_matrix <- fread(gene_matrix.file)

for (file in mutation_cna_files) {

  tissue_name <- sub("_mutations_cna\\.csv$", "", basename(file))
  tissue_patients <- fread(
    file.path(tissue_patient_dir, paste0(tissue_name, "_patient.csv"))
  )
  tissue_events <- fread(file) %>%
    distinct(Hugo_Symbol, Tumor_Sample_Barcode)

  tissue_sample_panels <- tissue_patients %>%
    dplyr::transmute(Tumor_Sample_Barcode = SAMPLE_ID) %>%
    left_join(
      data_gene_matrix %>% dplyr::select(SAMPLE_ID, mutations, cna),
      by = c("Tumor_Sample_Barcode" = "SAMPLE_ID")
    ) %>%
    distinct()

  all_samples <- unique(tissue_sample_panels$Tumor_Sample_Barcode)
  all_panels  <- unique(tissue_sample_panels$mutations)
  all_genes   <- unique(all_gene_panels %>%
    dplyr::filter(stable_id %in% all_panels) %>%
    dplyr::pull(gene))

  n_altered <- length(intersect(
    all_samples,
    unique(tissue_events$Tumor_Sample_Barcode)
  ))
  message(
    "  ", tissue_name, ": ", length(all_samples), " samples (",
    n_altered, " with LOF/CNA, ",
    length(all_samples) - n_altered, " without)"
  )

  tested <- tissue_sample_panels %>%
    distinct(Tumor_Sample_Barcode, mutations) %>%
    inner_join(
      all_gene_panels %>% select(stable_id, Hugo_Symbol = gene),
      by = c("mutations" = "stable_id"),
      relationship = "many-to-many"
    ) %>%
    distinct(Tumor_Sample_Barcode, Hugo_Symbol) %>%
    mutate(present = FALSE)

  mutated <- tissue_events %>%
    distinct(Tumor_Sample_Barcode, Hugo_Symbol) %>%
    mutate(present = TRUE)

  combined <- bind_rows(tested, mutated) %>%
    group_by(Tumor_Sample_Barcode, Hugo_Symbol) %>%
    summarise(present = any(present), .groups = "drop")

  tissue_mutation_cna_wide <- expand_grid(
    Tumor_Sample_Barcode = all_samples,
    Hugo_Symbol          = all_genes
  ) %>%
    left_join(combined, by = c("Tumor_Sample_Barcode", "Hugo_Symbol")) %>%
    pivot_wider(
      names_from  = Hugo_Symbol,
      values_from = present
    )

  fwrite(tissue_mutation_cna_wide, file.path(gene_matrix_dir, basename(file)))
}

rm(
  tissue_patients, tissue_events, tissue_sample_panels,
  tissue_mutation_cna_wide, combined, tested, mutated
)
gc()

# ---------------------------------------------------------------------------
# 14. Panel-aware mutation burden quantification (all genes)
# ---------------------------------------------------------------------------
message("Quantifying panel-corrected mutation burden per tissue/driver...")

data_gene_matrix <- fread(gene_matrix.file)

for (tissue in tissues) {

  message("  Analysing: ", tissue)

  tissue_matrix <- fread(
    file.path(gene_matrix_dir, paste0(tissue, "_mutations_cna.csv"))
  )

  patient_ids <- tissue_matrix$Tumor_Sample_Barcode
  mut_mat     <- as.matrix(tissue_matrix[, !"Tumor_Sample_Barcode"])

  patient_cancer_driver <- fread(
    file.path(patient_driver_dir, paste0(tissue, ".csv"))
  )

  context_files <- list.files(
    context_class_increase_dir,
    pattern    = tissue,
    full.names = TRUE
  )

  for (context_file in context_files) {

    message("    Driver context: ",
            sub("\\_gene_classification.csv$", "", basename(context_file)))

    parts          <- str_match(
      context_file,
      ".*/([A-Za-z_]+)_([A-Za-z0-9]+)_gene_classification\\.csv$"
    )[, 2:3]
    context_tissue <- parts[1]
    driver         <- parts[2]

    context_gene_classification <- fread(context_file)
    genes_by_status <- split(
      context_gene_classification$Gene,
      context_gene_classification$Status
    )

    patient_counts <- data.table(Tumor_Sample_Barcode = patient_ids)

    for (status in names(genes_by_status)) {
      genes_to_count <- intersect(genes_by_status[[status]], colnames(mut_mat))
      if (length(genes_to_count) == 0) {
        patient_counts[[status]]                   <- 0L
        patient_counts[[paste0(status, "_total")]] <- 0L
        next
      }
      sub_mat <- mut_mat[, genes_to_count, drop = FALSE]
      patient_counts[[status]]                   <- as.integer(rowSums(sub_mat,  na.rm = TRUE))
      patient_counts[[paste0(status, "_total")]] <- as.integer(rowSums(!is.na(sub_mat)))
    }

    for (status in names(genes_by_status)) {
      total_col <- paste0(status, "_total")
      prop_col  <- paste0(status, "_prop")
      patient_counts[[prop_col]] <- ifelse(
        patient_counts[[total_col]] == 0, 0,
        patient_counts[[status]] / patient_counts[[total_col]]
      )
    }

    if (!(driver %in% names(patient_cancer_driver))) {
      patient_cancer_driver[[driver]] <- FALSE
    }

    driver_info <- patient_cancer_driver[
      , .(Tumor_Sample_Barcode, driver_present = get(driver))
    ]

    patient_counts <- merge(patient_counts, driver_info,
                            by = "Tumor_Sample_Barcode", all.x = TRUE)
    patient_counts[is.na(driver_present), driver_present := FALSE]
    patient_counts[, Driver := driver]
    patient_counts[, Tissue := context_tissue]

    fwrite(patient_counts,
           file.path(tmb_dir, paste0(context_tissue, "_", driver, ".csv")))
  }

  context_files_decrease <- list.files(
    context_class_decrease_dir,
    pattern    = tissue,
    full.names = TRUE
  )

  for (context_file in context_files_decrease) {

    message("    Driver context: ",
            sub("\\_gene_classification.csv$", "", basename(context_file)))

    parts          <- str_match(
      context_file,
      ".*/([A-Za-z_]+)_([A-Za-z0-9]+)_gene_classification\\.csv$"
    )[, 2:3]
    context_tissue <- parts[1]
    driver         <- parts[2]

    context_gene_classification_decrease <- fread(context_file)
    genes_by_status <- split(
      context_gene_classification_decrease$Gene,
      context_gene_classification_decrease$Status
    )

    patient_counts <- data.table(Tumor_Sample_Barcode = patient_ids)

    for (status in names(genes_by_status)) {
      genes_to_count <- intersect(genes_by_status[[status]], colnames(mut_mat))
      if (length(genes_to_count) == 0) {
        patient_counts[[status]]                   <- 0L
        patient_counts[[paste0(status, "_total")]] <- 0L
        next
      }
      sub_mat <- mut_mat[, genes_to_count, drop = FALSE]
      patient_counts[[status]]                   <- as.integer(rowSums(sub_mat,  na.rm = TRUE))
      patient_counts[[paste0(status, "_total")]] <- as.integer(rowSums(!is.na(sub_mat)))
    }

    for (status in names(genes_by_status)) {
      total_col <- paste0(status, "_total")
      prop_col  <- paste0(status, "_prop")
      patient_counts[[prop_col]] <- ifelse(
        patient_counts[[total_col]] == 0, 0,
        patient_counts[[status]] / patient_counts[[total_col]]
      )
    }

    if (!(driver %in% names(patient_cancer_driver))) {
      patient_cancer_driver[[driver]] <- FALSE
    }

    driver_info <- patient_cancer_driver[
      , .(Tumor_Sample_Barcode, driver_present = get(driver))
    ]

    patient_counts <- merge(patient_counts, driver_info,
                            by = "Tumor_Sample_Barcode", all.x = TRUE)
    patient_counts[is.na(driver_present), driver_present := FALSE]
    patient_counts[, Driver := driver]
    patient_counts[, Tissue := context_tissue]

    fwrite(patient_counts,
           file.path(tmb_decrease_dir, paste0(context_tissue, "_", driver, ".csv")))
  }

  context_files_combined <- list.files(
    context_class_combined_dir,
    pattern    = tissue,
    full.names = TRUE
  )

  for (context_file in context_files_combined) {

    message("    Driver context (combined): ",
            sub("\\_gene_classification.csv$", "", basename(context_file)))

    parts          <- str_match(
      context_file,
      ".*/([A-Za-z_]+)_([A-Za-z0-9]+)_gene_classification\\.csv$"
    )[, 2:3]
    context_tissue <- parts[1]
    driver         <- parts[2]

    context_gene_classification_combined <- fread(context_file)
    genes_by_status <- split(
      context_gene_classification_combined$Gene,
      context_gene_classification_combined$Status
    )

    patient_counts <- data.table(Tumor_Sample_Barcode = patient_ids)

    for (status in names(genes_by_status)) {
      genes_to_count <- intersect(genes_by_status[[status]], colnames(mut_mat))
      if (length(genes_to_count) == 0) {
        patient_counts[[status]]                   <- 0L
        patient_counts[[paste0(status, "_total")]] <- 0L
        next
      }
      sub_mat <- mut_mat[, genes_to_count, drop = FALSE]
      patient_counts[[status]]                   <- as.integer(rowSums(sub_mat,  na.rm = TRUE))
      patient_counts[[paste0(status, "_total")]] <- as.integer(rowSums(!is.na(sub_mat)))
    }

    for (status in names(genes_by_status)) {
      total_col <- paste0(status, "_total")
      prop_col  <- paste0(status, "_prop")
      patient_counts[[prop_col]] <- ifelse(
        patient_counts[[total_col]] == 0, 0,
        patient_counts[[status]] / patient_counts[[total_col]]
      )
    }

    if (!(driver %in% names(patient_cancer_driver))) {
      patient_cancer_driver[[driver]] <- FALSE
    }

    driver_info <- patient_cancer_driver[
      , .(Tumor_Sample_Barcode, driver_present = get(driver))
    ]

    patient_counts <- merge(patient_counts, driver_info,
                            by = "Tumor_Sample_Barcode", all.x = TRUE)
    patient_counts[is.na(driver_present), driver_present := FALSE]
    patient_counts[, Driver := driver]
    patient_counts[, Tissue := context_tissue]

    fwrite(patient_counts,
           file.path(tmb_combined_dir, paste0(context_tissue, "_", driver, ".csv")))
  }
}

# ---------------------------------------------------------------------------
# 15. Panel-aware mutation burden quantification (non-TSG genes only)
# ---------------------------------------------------------------------------
message("Quantifying panel-corrected mutation burden (non-TSG genes only) per tissue/driver...")

for (tissue in tissues) {

  message("  Analysing (non-TSG): ", tissue)

  tissue_matrix <- fread(
    file.path(gene_matrix_dir, paste0(tissue, "_mutations_cna.csv"))
  )

  patient_ids <- tissue_matrix$Tumor_Sample_Barcode
  mut_mat     <- as.matrix(tissue_matrix[, !"Tumor_Sample_Barcode"])

  patient_cancer_driver <- fread(
    file.path(patient_driver_dir, paste0(tissue, ".csv"))
  )

  context_files <- list.files(
    context_class_increase_dir,
    pattern    = tissue,
    full.names = TRUE
  )

  for (context_file in context_files) {

    message("    Driver context (non-TSG): ",
            sub("\\_gene_classification.csv$", "", basename(context_file)))

    parts          <- str_match(
      context_file,
      ".*/([A-Za-z_]+)_([A-Za-z0-9]+)_gene_classification\\.csv$"
    )[, 2:3]
    context_tissue <- parts[1]
    driver         <- parts[2]

    context_gene_classification <- fread(context_file)
    context_gene_classification_notsg <- context_gene_classification %>%
      dplyr::filter(!is_tsg)

    genes_by_status <- split(
      context_gene_classification_notsg$Gene,
      context_gene_classification_notsg$Status
    )

    patient_counts <- data.table(Tumor_Sample_Barcode = patient_ids)

    for (status in names(genes_by_status)) {
      genes_to_count <- intersect(genes_by_status[[status]], colnames(mut_mat))
      if (length(genes_to_count) == 0) {
        patient_counts[[status]]                   <- 0L
        patient_counts[[paste0(status, "_total")]] <- 0L
        next
      }
      sub_mat <- mut_mat[, genes_to_count, drop = FALSE]
      patient_counts[[status]]                   <- as.integer(rowSums(sub_mat,  na.rm = TRUE))
      patient_counts[[paste0(status, "_total")]] <- as.integer(rowSums(!is.na(sub_mat)))
    }

    for (status in names(genes_by_status)) {
      total_col <- paste0(status, "_total")
      prop_col  <- paste0(status, "_prop")
      patient_counts[[prop_col]] <- ifelse(
        patient_counts[[total_col]] == 0, 0,
        patient_counts[[status]] / patient_counts[[total_col]]
      )
    }

    if (!(driver %in% names(patient_cancer_driver))) {
      patient_cancer_driver[[driver]] <- FALSE
    }

    driver_info <- patient_cancer_driver[
      , .(Tumor_Sample_Barcode, driver_present = get(driver))
    ]

    patient_counts <- merge(patient_counts, driver_info,
                            by = "Tumor_Sample_Barcode", all.x = TRUE)
    patient_counts[is.na(driver_present), driver_present := FALSE]
    patient_counts[, Driver := driver]
    patient_counts[, Tissue := context_tissue]

    fwrite(patient_counts,
           file.path(tmb_dir, paste0(context_tissue, "_", driver, "_notsg.csv")))
  }
}

# ---------------------------------------------------------------------------
# 16. Aggregation
# ---------------------------------------------------------------------------
message("Aggregating mutation burden data...")

tmb_sets <- list(
  all   = list.files(tmb_dir, pattern = "\\.csv$",        full.names = TRUE) %>%
    .[!str_detect(., "_notsg\\.csv$")],
  notsg = list.files(tmb_dir, pattern = "_notsg\\.csv$",  full.names = TRUE)
)

tmb_aggregated_sets <- list()
tmb_all_sets        <- list()

for (set_name in names(tmb_sets)) {

  message("  Aggregating set: ", set_name)
  files <- tmb_sets[[set_name]]

  if (length(files) == 0) {
    message("  No files found for set: ", set_name, " -- skipping.")
    next
  }

  tmb_all <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)

  statuses <- names(tmb_all) %>%
    setdiff(c("Tumor_Sample_Barcode", "Tissue", "Driver", "driver_present")) %>%
    .[!str_detect(., "_total$|_prop$")]

  tmb_all <- tmb_all %>%
    mutate(across(all_of(statuses), ~ replace_na(.x, 0)))

  tmb_all <- tmb_all %>%
    mutate(total_mutations = rowSums(across(all_of(statuses))))

  tmb_aggregated <- tmb_all %>%
    group_by(Tissue, Driver, driver_present) %>%
    summarise(
      across(all_of(statuses),                   ~ sum(.x, na.rm = TRUE)),
      across(all_of(paste0(statuses, "_total")), ~ sum(.x, na.rm = TRUE)),
      n = n(),
      .groups = "drop"
    )

  for (s in statuses) {
    tmb_aggregated[[paste0(s, "_prop")]] <-
      tmb_aggregated[[s]] / tmb_aggregated[[paste0(s, "_total")]]
  }

  tmb_aggregated$total <- rowSums(tmb_aggregated[, statuses], na.rm = TRUE)

  tmb_all_sets[[set_name]]        <- tmb_all
  tmb_aggregated_sets[[set_name]] <- tmb_aggregated
}

tmb_all        <- tmb_all_sets[["all"]]
tmb_aggregated <- tmb_aggregated_sets[["all"]]

tmb_all_notsg        <- tmb_all_sets[["notsg"]]
tmb_aggregated_notsg <- tmb_aggregated_sets[["notsg"]]

tmb_sets_decrease <- list(
  all   = list.files(tmb_decrease_dir, pattern = "\\.csv$", full.names = TRUE) %>%
    .[!str_detect(., "_notsg\\.csv$")]
  # notsg = list.files(tmb_decrease_dir, pattern = "_notsg\\.csv$",  full.names = TRUE)
)

tmb_aggregated_sets_decrease <- list()
tmb_all_sets_decrease        <- list()

for (set_name in names(tmb_sets_decrease)) {

  message("  Aggregating set: ", set_name)
  files <- tmb_sets_decrease[[set_name]]

  if (length(files) == 0) {
    message("  No files found for set: ", set_name, " -- skipping.")
    next
  }

  tmb_all_decrease <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)

  statuses <- names(tmb_all_decrease) %>%
    setdiff(c("Tumor_Sample_Barcode", "Tissue", "Driver", "driver_present")) %>%
    .[!str_detect(., "_total$|_prop$")]

  tmb_all_decrease <- tmb_all_decrease %>%
    mutate(across(all_of(statuses), ~ replace_na(.x, 0)))

  tmb_all_decrease <- tmb_all_decrease %>%
    mutate(total_mutations = rowSums(across(all_of(statuses))))

  tmb_aggregated_decrease <- tmb_all_decrease %>%
    group_by(Tissue, Driver, driver_present) %>%
    summarise(
      across(all_of(statuses),                   ~ sum(.x, na.rm = TRUE)),
      across(all_of(paste0(statuses, "_total")), ~ sum(.x, na.rm = TRUE)),
      n = n(),
      .groups = "drop"
    )

  for (s in statuses) {
    tmb_aggregated_decrease[[paste0(s, "_prop")]] <-
      tmb_aggregated_decrease[[s]] / tmb_aggregated_decrease[[paste0(s, "_total")]]
  }

  tmb_aggregated_decrease$total <- rowSums(tmb_aggregated_decrease[, statuses], na.rm = TRUE)

  tmb_all_sets_decrease[[set_name]]        <- tmb_all_decrease
  tmb_aggregated_sets_decrease[[set_name]] <- tmb_aggregated_decrease
}

tmb_all_decrease        <- tmb_all_sets_decrease[["all"]]
tmb_aggregated_decrease <- tmb_aggregated_sets_decrease[["all"]]

tmb_sets_combined <- list(
  all = list.files(tmb_combined_dir, pattern = "\\.csv$", full.names = TRUE) %>%
    .[!str_detect(., "_notsg\\.csv$")]
)

tmb_aggregated_sets_combined <- list()
tmb_all_sets_combined        <- list()

for (set_name in names(tmb_sets_combined)) {

  message("  Aggregating combined set: ", set_name)
  files <- tmb_sets_combined[[set_name]]

  if (length(files) == 0) {
    message("  No files found for combined set: ", set_name, " -- skipping.")
    next
  }

  tmb_all_combined <- rbindlist(lapply(files, fread), use.names = TRUE, fill = TRUE)

  statuses <- names(tmb_all_combined) %>%
    setdiff(c("Tumor_Sample_Barcode", "Tissue", "Driver", "driver_present")) %>%
    .[!str_detect(., "_total$|_prop$")]

  tmb_all_combined <- tmb_all_combined %>%
    mutate(across(all_of(statuses), ~ replace_na(.x, 0)))

  tmb_all_combined <- tmb_all_combined %>%
    mutate(total_mutations = rowSums(across(all_of(statuses))))

  tmb_aggregated_combined <- tmb_all_combined %>%
    group_by(Tissue, Driver, driver_present) %>%
    summarise(
      across(all_of(statuses),                   ~ sum(.x, na.rm = TRUE)),
      across(all_of(paste0(statuses, "_total")), ~ sum(.x, na.rm = TRUE)),
      n = n(),
      .groups = "drop"
    )

  for (s in statuses) {
    tmb_aggregated_combined[[paste0(s, "_prop")]] <-
      tmb_aggregated_combined[[s]] / tmb_aggregated_combined[[paste0(s, "_total")]]
  }

  tmb_aggregated_combined$total <- rowSums(tmb_aggregated_combined[, statuses], na.rm = TRUE)

  tmb_all_sets_combined[[set_name]]        <- tmb_all_combined
  tmb_aggregated_sets_combined[[set_name]] <- tmb_aggregated_combined
}

tmb_all_combined        <- tmb_all_sets_combined[["all"]]
tmb_aggregated_combined <- tmb_aggregated_sets_combined[["all"]]


# ---------------------------------------------------------------------------
# 17. Visualisation helpers
# ---------------------------------------------------------------------------
prepare_tmb_by_categories <- function(tmb_agg, driver_status, categories, labels) {
  available <- categories[categories %in% names(tmb_agg)]

  summary_rows <- tmb_agg %>%
    dplyr::filter(driver_present == driver_status) %>%
    dplyr::group_by(Tissue, Driver) %>%
    dplyr::group_modify(function(grp, ...) {
      out <- list()
      for (cat in available) {
        total_col <- paste0(cat, "_total")
        total_sum <- sum(grp[[total_col]], na.rm = TRUE)
        out[[paste0(cat, "_lof")]] <- sum(grp[[cat]], na.rm = TRUE)
        out[[paste0(cat, "_total")]] <- total_sum
        out[[paste0(cat, "_essential")]] <- if (total_sum == 0) {
          NA_real_
        } else {
          sum(grp[[cat]], na.rm = TRUE) / total_sum
        }
      }
      tibble::as_tibble(out)
    }) %>%
    dplyr::ungroup()

  summary_rows %>%
    tidyr::pivot_longer(
      cols = -c(Tissue, Driver),
      names_to = c("category", ".value"),
      names_pattern = "(.*)_(lof|total|essential)"
    ) %>%
    dplyr::mutate(
      pair_id = paste(Tissue, Driver, sep = "__"),
      category = factor(category, levels = categories, labels = labels)
    ) %>%
    dplyr::filter(!is.na(category), !is.na(essential))
}

prepare_tmb_contexts <- function(tmb_agg, driver_status) {
  prepare_tmb_by_categories(
    tmb_agg,
    driver_status,
    categories = c("core", "context", "non", "never"),
    labels = c("Core", "Context", "Not context", "Never")
  )
}

prepare_tmb_contexts_combined <- function(tmb_agg, driver_status) {
  prepare_tmb_by_categories(
    tmb_agg,
    driver_status,
    categories = c("core", "context", "context_decrease", "no_called_context"),
  labels = c("Core-\nessential genes", "Context-\nessential genes", "Proliferation suppressor\ngenes", "Other genes")
  )
}

# Matches gene_category_color_map in bin/modules/plotting_functions.py
tmb_category_fill <- c(
  "Core"        = "#0072b2",  # core_essential / colors_palette[2]
  "Context"     = "#e69d00",  # context / colors_palette[3]
  "Not context" = "#56b3e9",  # not_context / colors_palette[0]
  "Never"       = "#009e74"   # never_essential / colorblindfr additional[1]
)

tmb_category_fill_combined <- c(
  "Core-\nessential genes"              = "#0072b2",  # core_essential / colors_palette[2]
  "Context-\nessential genes" = "#e69d00",  # increased_essentiality / colors_palette[3]
  "Proliferation suppressor\ngenes" = "#e0d316",  # decreased_essentiality / colors_palette[1]
  "Never-\nessential genes"           = "#009e74",  # never_essential / colorblindfr additional[1]
  "Other genes" = "#009e74" # no_called_context / colorblindfr additional[1]
)

active_category_fill <- function(tmb_long, category_fill) {
  category_fill[names(category_fill) %in% levels(tmb_long$category)]
}

plot_tmb_contexts <- function(tmb_long, category_fill = tmb_category_fill) {
  stats_out <- compute_paired_tmb_stats(tmb_long)
  fill_values <- active_category_fill(tmb_long, category_fill)

  category_medians <- tmb_long %>%
    dplyr::group_by(category) %>%
    dplyr::summarise(
      median_lof = stats::median(100 * essential, na.rm = TRUE),
      .groups = "drop"
    )

  ggplot(tmb_long, aes(x = category, y = 100 * essential, fill = category)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.15, alpha = 0.2, size = 1) +
    geom_line(
      data = category_medians,
      aes(x = category, y = median_lof, group = 1),
      inherit.aes = FALSE,
      color = "red",
      linewidth = 0.9
    ) +
    ggpubr::stat_pvalue_manual(
      stats_out$pairwise_stats,
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      label = "p.adj.signif",
      tip.length = 0.01,
      size = 3,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = fill_values) +
    labs(
      x = NULL,
      y = "LOF [%]",
      subtitle = stats_out$friedman_label
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
    )
}

compute_paired_tmb_stats <- function(tmb_long) {
  comparisons <- combn(levels(tmb_long$category), 2, simplify = FALSE)

  paired_values <- tmb_long %>%
    dplyr::select(pair_id, category, essential) %>%
    tidyr::pivot_wider(names_from = category, values_from = essential)

  pairwise_stats <- purrr::map_dfr(comparisons, function(comp) {
    paired_subset <- paired_values %>%
      dplyr::select(pair_id, dplyr::all_of(comp)) %>%
      tidyr::drop_na()

    wilcoxon_test <- wilcox.test(
      paired_subset[[comp[1]]],
      paired_subset[[comp[2]]],
      paired = TRUE,
      exact = FALSE
    )

    tibble::tibble(
      group1 = comp[1],
      group2 = comp[2],
      n_pairs = nrow(paired_subset),
      V = unname(wilcoxon_test$statistic),
      p = wilcoxon_test$p.value
    )
  }) %>%
    rstatix::adjust_pvalue(method = "BH") %>%
    rstatix::add_significance(p.col = "p.adj")

  complete_wide <- paired_values %>%
    tidyr::drop_na()

  friedman_data <- complete_wide %>%
    tidyr::pivot_longer(
      cols = -pair_id,
      names_to = "category",
      values_to = "essential"
    ) %>%
    dplyr::mutate(
      category = factor(category, levels = levels(tmb_long$category))
    )

  friedman_p <- if (nrow(complete_wide) > 1) {
    stats::friedman.test(essential ~ category | pair_id, data = friedman_data)$p.value
  } else {
    NA_real_
  }

  max_y <- max(100 * tmb_long$essential, na.rm = TRUE)
  y_step <- max(1, max_y * 0.06)
  pairwise_stats <- pairwise_stats %>%
    dplyr::mutate(y.position = max_y + dplyr::row_number() * y_step)

  friedman_label <- if (is.na(friedman_p)) {
    "Friedman p = NA (insufficient complete pairs)"
  } else {
    paste0("Friedman p = ", format(friedman_p, scientific = TRUE, digits = 3))
  }

  list(
    paired_values = paired_values,
    pairwise_stats = pairwise_stats,
    friedman_label = friedman_label,
    n_complete_pairs = nrow(complete_wide)
  )
}

# Printed for the Figure 4 combined comparison. Stars on the plot are
# p.adj.signif from these BH-adjusted Wilcoxon p-values.
report_tmb_category_stats <- function(tmb_long, title) {
  stats_out <- compute_paired_tmb_stats(tmb_long)
  category_medians <- tmb_long %>%
    dplyr::group_by(category) %>%
    dplyr::summarise(
      n_contexts = dplyr::n(),
      median_lof_pct = stats::median(100 * essential, na.rm = TRUE),
      .groups = "drop"
    )
  wilcoxon_table <- stats_out$pairwise_stats %>%
    dplyr::select(group1, group2, n_pairs, V, p, p.adj, p.adj.signif)

  cat(title, "\n", sep = "")
  cat(
    stats_out$friedman_label,
    " (n complete contexts = ", stats_out$n_complete_pairs, ")\n",
    sep = ""
  )
  cat("Median LOF [%] by category:\n")
  print(as.data.frame(category_medians))
  cat("Paired Wilcoxon signed-rank tests (V), raw p and BH-adjusted p:\n")
  print(as.data.frame(wilcoxon_table), digits = 4)
}

plot_tmb_contexts_paired_clean <- function(tmb_long, category_fill = tmb_category_fill) {
  stats_out <- compute_paired_tmb_stats(tmb_long)
  fill_values <- active_category_fill(tmb_long, category_fill)

  ggplot(tmb_long, aes(x = category, y = 100 * essential, fill = category)) +
    geom_line(
      aes(group = pair_id),
      color = "grey45",
      alpha = 0.12,
      linewidth = 0.25
    ) +
    geom_point(
      aes(color = category),
      size = 1.2,
      alpha = 0.45,
      position = position_nudge(x = 0)
    ) +
    stat_summary(
      fun = median,
      geom = "crossbar",
      width = 0.55,
      fatten = 0,
      linewidth = 0.4,
      color = "black"
    ) +
    ggpubr::stat_pvalue_manual(
      stats_out$pairwise_stats,
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      label = "p.adj.signif",
      tip.length = 0.01,
      size = 3,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = fill_values) +
    scale_color_manual(values = fill_values) +
    labs(
      x = NULL,
      y = "LOF [%]",
      subtitle = stats_out$friedman_label
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none")
}

save_plot <- function(plot, filename, width = 6.5, height = 4) {
  ggsave(filename, plot = plot, width = width, height = height)
  message("  Saved: ", filename)
}

sanitize_category_for_csv <- function(x) {
  x <- as.character(x)
  # Collapse newlines / whitespace, then strip remaining non-alphanumeric chars
  x <- gsub("[[:space:]]+", "_", x)
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

save_tmb_plot_data <- function(tmb_long, stem) {
  plot_data <- tmb_long %>%
    dplyr::mutate(
      category = sanitize_category_for_csv(category),
    ) %>%
    rename(lof_pct = essential) %>%
    dplyr::select(Tissue, Driver, category, lof, total, lof_pct)
  out <- file.path(plots_dir, paste0(stem, "_data.csv"))
  fwrite(plot_data, out)
  message("  Saved: ", out)
}

# ---------------------------------------------------------------------------
# 18. Final plots
# ---------------------------------------------------------------------------
message("Plotting aggregated LOF boxplots...")

tmb_all <- prepare_tmb_contexts(tmb_aggregated, TRUE)
p_all   <- plot_tmb_contexts(tmb_all)
save_plot(p_all, file.path(plots_dir, "LOF_analysis_genie19.pdf"))
p_all_paired_clean <- plot_tmb_contexts_paired_clean(tmb_all)
save_plot(p_all_paired_clean, file.path(plots_dir, "LOF_analysis_genie19_paired_clean.pdf"))
save_tmb_plot_data(tmb_all, "LOF_analysis_genie19")

tmb_notsg <- prepare_tmb_contexts(tmb_aggregated_notsg, TRUE)
p_notsg   <- plot_tmb_contexts(tmb_notsg)
save_plot(p_notsg, file.path(plots_dir, "LOF_analysis_genie19_nontsg.pdf"))
p_notsg_paired_clean <- plot_tmb_contexts_paired_clean(tmb_notsg)
save_plot(p_notsg_paired_clean, file.path(plots_dir, "LOF_analysis_genie19_nontsg_paired_clean.pdf"))
save_tmb_plot_data(tmb_notsg, "LOF_analysis_genie19_nontsg")


message("Plotting aggregated LOF boxplots for decreased essentiality...")
tmb_all_decrease <- prepare_tmb_contexts(tmb_aggregated_decrease, TRUE)
p_all_decrease   <- plot_tmb_contexts(tmb_all_decrease)
save_plot(p_all_decrease, file.path(plots_dir, "LOF_analysis_genie19_decrease.pdf"))
p_all_paired_clean_decrease <- plot_tmb_contexts_paired_clean(tmb_all_decrease)
save_plot(p_all_paired_clean_decrease, file.path(plots_dir, "LOF_analysis_genie19_decrease_paired_clean.pdf"))
save_tmb_plot_data(tmb_all_decrease, "LOF_analysis_genie19_decrease")

message("Plotting aggregated LOF boxplots for combined essentiality categories...")
if (!is.null(tmb_aggregated_combined)) {
  tmb_all_combined <- prepare_tmb_contexts_combined(tmb_aggregated_combined, TRUE)
  report_tmb_category_stats(
    tmb_all_combined,
    "Figure 4 combined LOF comparison (driver-positive tissue-driver contexts):"
  )
  p_all_combined <- plot_tmb_contexts(tmb_all_combined, tmb_category_fill_combined)
  save_plot(p_all_combined, file.path(plots_dir, "Figure4_LOF_analysis_genie19_combined.pdf"))
  p_all_combined_paired_clean <- plot_tmb_contexts_paired_clean(
    tmb_all_combined,
    tmb_category_fill_combined
  )
  save_plot(
    p_all_combined_paired_clean,
    file.path(plots_dir, "Figure4_LOF_analysis_genie19_combined_paired_clean.pdf")
  )
  save_tmb_plot_data(tmb_all_combined, "Figure4_LOF_analysis_genie19_combined")
} else {
  message("  Skipping combined plots: no combined TMB files found.")
}

message("GENIE LOF analysis complete.")
