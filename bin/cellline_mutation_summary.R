#!/usr/bin/env Rscript

# Author: Paula Weidemueller
# Date Created: 2024-06-18
# Description: This script selects the genes that will be considered cancer drivers for downstream analys.
#              It selects genes which have hot spot mutations in a sufficient number of cell lines and generates various plots related to the distribution of these mutations.
# Inputs:
#   - basic_variables_path: Path to the R script containing basic variables.
#   - celllines_meta_file: Path to the CSV file containing cell line metadata.
#   - celllines_mutation_file: Path to the CSV file containing cell line mutation data.
#   - cancerdriver_definition: either 'hotspot' or 'clinpathogenic', decides if cancer drivers are selected based on hotspot mutations or variants of likely clinical significance
#   - thr_ncln: Minimum number of cell lines in which a gene has to have a hotspot mutation to be considered a cancer driver.
#   - outputfolder: Directory where output files and plots will be saved.
# Outputs:
#   - cancerdriver_genes_min_<thr_ncln>_celllines.txt: List of cancer driver genes selected based on the classification of their mutations and which show mutations in at least X number of cell lines.
#   - plot_clns_nmuts_df.csv: Dataframe for plotting number of mutations per cell line per tissue.
#   - plot_clns_nmuts.png and .pdf: Plot of number of hotspot cancer drivers mutated in cell lines per tissue.
#   - df_nclns_pergene_pertissue.csv: Dataframe of distribution of mutations over tissues.
#   - plot_nclns_pertisspercd_df.csv: Dataframe for plotting number of cell lines per tissue per cancer driver.
#   - plot_clns_overview_co_mutated_cancerdrivers_numbers.png and .pdf: Overview plot of co-mutated cancer drivers.
#   - plot_comutated_cd_nclns_df.csv: Dataframe of co-mutated cancer drivers.
#   - plot_comutated_cd_nclns.png and .pdf: Plot of co-mutated genes in cell lines per tissue.
#   - plot_comutated_cd_ratio.png and .pdf: Plot of ratio of co-mutated genes in cell lines per tissue.
#   - plot_nclns_percdpertissue.png and .pdf: Plot of cell lines of different tissues with mutation in cancer drivers.
#   - plot_clns_overview_co_mutated_cancerdrivers.png and .pdf: Plot of cancer drivers vs cancer drivers showing in how many cell lines they are co-mutated.

suppressMessages(library(tidyverse))
suppressMessages(library(gtools))
suppressMessages(library(scales))
suppressMessages(library(ggnewscale))

theme_set(theme_classic())
options(dplyr.summarise.inform = FALSE)

check_cancerdriver_definition <- function(value) {
  if (!(value %in% c("hotspot", "clinpathogenic"))) {
    stop("Error: cancerdriver_definition must be either 'hotspot' or 'clinpathogenic'")
  }
}

###########################
#### Data Preparation #####
###########################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("Please provide four input arguments: <basic_variables_path> <celllines_meta_file> <celllines_mutation_file> <cancerdriver_definition> <thr_ncln> <outputfolder>", call. = FALSE)
}

basic_variables_path <- args[1]
celllines_meta_file <- args[2]
celllines_mutation_file <- args[3]
cancerdriver_definition <- args[4]
thr_ncln <- args[5]
outputfolder <- args[6]

source(basic_variables_path)

check_cancerdriver_definition(cancerdriver_definition)
thr_ncln <- as.integer(thr_ncln)

# load annotation data for the cell lines (meta data)
celllines_meta <- suppressMessages(read_csv(celllines_meta_file))
celllines_essential <- celllines_meta$dummyID

# load mutational annotation file, containing the mutations in each cell lines along with annotation if a mutation is considered a hotspot mutation
mut_annot <- suppressMessages(read_csv(celllines_mutation_file,
  col_types = cols(
    .default = col_character(),
    Hotspot = col_logical()
  )
))

# add a tissue column to the mutation data table
mut_annot <- left_join(mut_annot, celllines_meta %>% select(c(dummyID, Tissue)), by = "dummyID")

##################################################
#### Select cancer driver genes and variants #####
##################################################

if (cancerdriver_definition == "hotspot") {
  # subset the data frame to only hot spot mutated genes
  selected_mut <- filter(mut_annot, Hotspot == TRUE)
} else {
  # subset mutations to only those that have indication of being pathogenic
  selected_mut <- filter(mut_annot, str_detect(VepClinSig, "pathogenic(?=&|$)") & !str_detect(VepClinSig, "benign"))
}

# genes with relevant mutations in minimum X cell lines
cancer_driver_genes <- selected_mut %>%
  distinct(dummyID, Gene, Tissue) %>%
  pull(Gene)
occur <- sort(table(cancer_driver_genes), decreasing = TRUE)

cancer_driver_genes <- sort(names(occur[occur >= thr_ncln]))

write_lines(sort(cancer_driver_genes), paste0(outputfolder, "cancerdriver_genes.txt"))

# only keep entries with the top cancer drivers
selected_mut <- selected_mut %>%
  filter(Gene %in% cancer_driver_genes)

write_csv(selected_mut, paste0(outputfolder, "cell_line_mutations_cancerdrivers.csv"))

print(sprintf("%i cell lines have relevant mutations in %i cancer driver genes (mutated in at least %i cell lines).", length(unique(selected_mut$dummyID)), length(cancer_driver_genes), thr_ncln))

#######################################################
#### Number of mutations per cell line per tissue #####
#######################################################

# count the number of cell lines per tissue for cell lines for which essentiality information is available
celllines_tiss <- celllines_meta %>%
  group_by(Tissue) %>%
  summarise(nTissueTotal = n()) %>%
  ungroup()

celllines_tiss_nmut <- selected_mut %>%
  distinct(dummyID, Gene, Tissue) %>%
  group_by(dummyID, Tissue) %>%
  summarise(nMut = n()) %>%
  ungroup() %>%
  left_join(celllines_tiss, by = "Tissue") %>%
  mutate(nMut = factor(nMut))

write_csv(celllines_tiss_nmut, paste0(outputfolder, "plot_clns_nmuts_df.csv"))

p <- ggplot(data = celllines_tiss_nmut, aes(x = nMut)) +
  facet_wrap(~Tissue, ncol = 3) +
  geom_bar() +
  labs(
    title = "Number of hotspot cancer drivers mutated in cell lines per tissue",
    x = "# Cancer drivers", y = "# Cell lines"
  )

ggsave(paste0(outputfolder, "plot_clns_nmuts.png"), p, height = 20, width = 15)

#################################################
#### Distribution of mutations over tissues #####
#################################################

# count the number of cell lines of a given tissue with a hotspot mutation in one of the hotspot genes
# some cell lines have more than one hotspot mutation in the same hotspot gene
# -> select unique combinations of dummyID, Gene, Tissue
celllines_tiss_cds <- selected_mut %>%
  distinct(dummyID, Gene, Tissue) %>%
  group_by(Gene, Tissue) %>%
  summarise(nGeneTissue = n()) %>%
  ungroup()

# get cell line ID that have a hotspot mutation in any of the hotspot genes
celllines_hotspot <- selected_mut %>%
  distinct(dummyID) %>%
  pull(dummyID)

# count number of cell lines of a given tissue that don't have a hotspot mutation in any of the hotspot genes
celllines_tiss_cds_not <- celllines_meta %>%
  filter(!(dummyID %in% celllines_hotspot)) %>%
  group_by(Tissue) %>%
  summarise(nTissueNoGene = n()) %>%
  ungroup()

# count number of cell lines with a hotspot mutation in a hotspot genes across all cell lines
celllines_cds <- selected_mut %>%
  distinct(dummyID, Gene, Tissue) %>%
  group_by(Gene) %>%
  summarise(nGeneTotal = n()) %>%
  ungroup()

# add a column with the total number of cell lines per tissue
# add a column with the number of cell lines per tissue with no hotspot mutation in any of the hotspot genes
# add a column with the total number of cell lines per cancer driver
# add a column with the ratio of cell lines with specified mutation / all cell lines in tissue
celllines_tiss_cds <- celllines_tiss_cds %>%
  full_join(celllines_tiss, by = "Tissue") %>%
  full_join(celllines_tiss_cds_not, by = "Tissue") %>%
  full_join(celllines_cds, by = "Gene") %>%
  mutate(ratioGeneTissueTotal = nGeneTissue / nTissueTotal) %>%
  replace_na(list(nTissueNoGene = 0))

# export this table
write_csv(celllines_tiss_cds, paste0(outputfolder, "df_nclns_pergene_pertissue.csv"))

# visualise the distribution of hotspot cancer drivers per tissue #
# include the total number of cell lines in a tissue as a gene name
tmp <- celllines_tiss %>%
  mutate(
    Gene = "total",
    Gene_n = "total",
    ratioGeneTissueTotal = 1,
    Tissue_n = sprintf("%s (n=%i)", Tissue, nTissueTotal)
  ) %>%
  rename(nGeneTissue = nTissueTotal)

# include the number of cell lines with no hotspot mutation in any of the hotspot genes as a gene name
tmp2 <- celllines_tiss_cds %>%
  distinct(Tissue, .keep_all = TRUE) %>%
  select(!nGeneTissue) %>%
  mutate(
    Gene = "no_CancerDriver",
    Gene_n = "no_CancerDriver",
    ratioGeneTissueTotal = nTissueNoGene / nTissueTotal,
    Tissue_n = sprintf("%s (n=%i)", Tissue, nTissueTotal)
  ) %>%
  rename(nGeneTissue = nTissueNoGene)

# add the rows that have the "fake" gene entries for total cell line numbers and cell lines w/o hotspot mutation
# rename the tissues by adding the total number of cell lines in each tissue behind the tissue name
plot_df <- celllines_tiss_cds %>%
  mutate(
    Tissue_n = sprintf("%s (n=%i)", Tissue, nTissueTotal),
    Gene_n = sprintf("%s (n=%i)", Gene, nGeneTotal)
  ) %>%
  select(Gene, Gene_n, Tissue, Tissue_n, nGeneTissue, ratioGeneTissueTotal) %>%
  bind_rows(tmp) %>%
  bind_rows(tmp2) %>%
  drop_na(Gene)

gene_levels <- unique(plot_df$Gene_n)
gene_levels <- sort(gene_levels[!(gene_levels %in% c("no_CancerDriver", "total"))])

plot_df <- plot_df %>%
  mutate(
    Gene = factor(Gene,
      ordered = TRUE,
      levels = c(cancer_driver_genes, "no_CancerDriver", "total")
    ),
    Gene_n = factor(Gene_n,
      ordered = TRUE,
      levels = c(gene_levels, "no_CancerDriver", "total")
    )
  )

write_csv(plot_df, paste0(outputfolder, "plot_nclns_pertisspercd_df.csv"))

clrs <- rep(colorblindfr$main[1], each = length(cancer_driver_genes))
clrs <- c(clrs, colorblindfr$main[4], colorblindfr$main[3])

p <- ggplot(data = plot_df, aes(x = Gene, y = nGeneTissue)) +
  geom_col(mapping = aes(fill = Gene)) +
  facet_wrap(~Tissue_n, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = clrs) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    title = "Cell lines with mutations in cancer drivers per tissue",
    x = "Cancer driver", y = "# Cell lines"
  )

ggsave(paste0(outputfolder, "plot_nclns_pertisspercd.png"), p, height = 15, width = 15)
ggsave(paste0(outputfolder, "plot_nclns_pertisspercd.pdf"), p, height = 15, width = 15)


# display the ratio rather than absolute numbers
clrs <- rep(colorblindfr$main[1], each = length(cancer_driver_genes))
clrs <- c(clrs, colorblindfr$main[4], colorblindfr$main[3])

p <- ggplot(data = plot_df, aes(x = Gene, y = ratioGeneTissueTotal)) +
  geom_col(mapping = aes(fill = Gene)) +
  facet_wrap(~Tissue_n, ncol = 4) +
  scale_fill_manual(values = clrs) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    title = "Ratio of cell lines with mutations in cancer drivers per tissue",
    x = "Cancer driver", y = "# Cell lines with mutation / Total # cell lines"
  )

ggsave(paste0(outputfolder, "plot_nclns_pertisspercd_ratio.png"), p, height = 15, width = 15)
ggsave(paste0(outputfolder, "plot_nclns_pertisspercd_ratio.pdf"), p, height = 15, width = 15)


# facet by Gene and not by Tissue
clrs <- rep(colorblindfr$main[1], each = length(cancer_driver_genes))
clrs <- c(clrs, colorblindfr$main[4], colorblindfr$main[3])

p <- ggplot(data = plot_df, aes(x = Tissue, y = nGeneTissue)) +
  geom_col(mapping = aes(fill = Gene_n)) +
  facet_wrap(~Gene_n, ncol = 3) +
  scale_fill_manual(values = clrs) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    title = "Cell lines of different tissues with mutation in cancer drivers",
    x = "Tissue", y = "# Cell lines with mutation"
  )

ggsave(paste0(outputfolder, "plot_nclns_percdpertissue.png"), p, height = 15, width = 13)
ggsave(paste0(outputfolder, "plot_nclns_percdpertissue.pdf"), p, height = 15, width = 13)


########################################
#### Co-mutation of cancer drivers #####
########################################

# for each hotspot cancer driver get the cell line IDs it occurs in, splitted by tissue
tissues <- celllines_meta %>%
  pull(Tissue) %>%
  unique() %>%
  sort()

tmp <- selected_mut %>% filter(Gene %in% cancer_driver_genes)
cancer_driver_genes_celllines <- sapply(cancer_driver_genes,
  function(x) {
    sapply(tissues,
      function(y) {
        tmp %>%
          filter(
            Gene == x,
            Tissue == y
          ) %>%
          pull(dummyID) %>%
          unique()
      },
      simplify = FALSE
    )
  },
  simplify = FALSE
)

# get all possible binary combinations of cancer drivers and tissues
cancerdriv_tiss_comut <- tibble(expand.grid(cancer_driver_genes, cancer_driver_genes, tissues, stringsAsFactors = FALSE))
colnames(cancerdriv_tiss_comut) <- c("Cancer_driver_1", "Cancer_driver_2", "Tissue")

# add column with number of intersecting cell lines between two cancer drivers in a given tissue
cells_intersect <- function(x) {
  cd1 <- x[1]
  cd2 <- x[2]
  tiss <- x[3]
  return(length(intersect(cancer_driver_genes_celllines[[cd1]][[tiss]], cancer_driver_genes_celllines[[cd2]][[tiss]])))
}

cancerdriv_tiss_comut <- cancerdriv_tiss_comut %>%
  rowwise() %>%
  mutate(nComut = cells_intersect(c(Cancer_driver_1, Cancer_driver_2, Tissue)))

# change the number of comutated cell lines for the combinations where cancer driver 2 is the same gene
# for those "combinations" use the number of cell lines that harbour a hotspot mutation in only this gene but no other cancer driver
cells_unique <- function(cd, tiss) {
  cls <- cancer_driver_genes_celllines[[cd]][[tiss]]
  cd_other <- cancer_driver_genes[cancer_driver_genes != cd]
  cls_other <- sapply(cd_other, function(x) {
    cancer_driver_genes_celllines[[x]][[tiss]]
  })
  cls_other <- Reduce(union, cls_other)
  return(length(setdiff(cls, cls_other)))
}

cancer_driver_genes_celllines_unique <- sapply(cancer_driver_genes,
  function(x) {
    sapply(tissues,
      function(y) {
        cells_unique(x, y)
      },
      simplify = FALSE
    )
  },
  simplify = FALSE
)

cancerdriv_tiss_comut <- cancerdriv_tiss_comut %>%
  rowwise() %>%
  mutate(nComut = ifelse(Cancer_driver_1 == Cancer_driver_2,
    cancer_driver_genes_celllines_unique[[Cancer_driver_1]][[Tissue]],
    nComut
  ))

# add a column that shows the ratio of comutated cell lines / total cell lines in that tissue
# add the number of total cell lines per tissue
cancerdriv_tiss_comut <- cancerdriv_tiss_comut %>%
  left_join(celllines_tiss, by = "Tissue") %>%
  mutate(
    ratio_ComutTissue = nComut / nTissueTotal,
    Tissue_n = sprintf("%s (n=%i)", Tissue, nTissueTotal)
  )

write_csv(cancerdriv_tiss_comut, paste0(outputfolder, "plot_comutated_cd_nclns_df.csv"))

p <- ggplot(data = cancerdriv_tiss_comut, aes(x = Cancer_driver_1, y = Cancer_driver_2)) +
  facet_wrap(~Tissue_n, ncol = 3) +
  geom_tile(aes(fill = nComut)) +
  scale_fill_gradientn(colours = c("white", colorblindfr$main[4]), values = c(0, 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Co-mutated genes in cell lines per tissue",
    x = "Cancer driver 1",
    y = "Cancer driver 2",
    fill = "# co-mutated cell lines"
  )

ggsave(paste0(outputfolder, "plot_comutated_cd_nclns.png"), p, height = 20, width = 15)
ggsave(paste0(outputfolder, "plot_comutated_cd_nclns.pdf"), p, height = 20, width = 15)


p <- ggplot(data = cancerdriv_tiss_comut, aes(x = Cancer_driver_1, y = Cancer_driver_2)) +
  facet_wrap(~Tissue_n, ncol = 3) +
  geom_tile(aes(fill = ratio_ComutTissue)) +
  scale_fill_gradientn(colours = c("white", colorblindfr$main[4]), values = c(0, 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Co-mutated genes in cell lines per tissue",
    x = "Cancer driver 1",
    y = "Cancer driver 2",
    fill = "# co-mutated cell lines / \n # cell lines in total"
  )

ggsave(paste0(outputfolder, "plot_comutated_cd_ratio.png"), p, height = 20, width = 15)
ggsave(paste0(outputfolder, "plot_comutated_cd_ratio.pdf"), p, height = 20, width = 15)


# make a heatmap with the number of cell lines where hotspot genes are comutated with each other or where a hotspot gene are the only mutated hotspot
cds_numbers <- celllines_tiss_cds %>% distinct(Gene, nGeneTotal)
total_nb_cls <- celllines_tiss_nmut %>%
  distinct(Tissue, nTissueTotal) %>%
  summarise(sum(nTissueTotal)) %>%
  pull(1)

p <- ggplot(data = celllines_tiss_nmut, aes(x = nMut)) +
  geom_bar(fill = "darkgrey") +
  labs(x = "# Cancer drivers with mutation", y = "# Cell lines") +
  scale_x_discrete(limits = factor(seq(1, max(as.numeric(celllines_tiss_nmut$nMut))))) +
  theme(text = element_text(size = 16)) +
  scale_y_continuous(expand = c(0, 0))
ggsave(filename = paste0(outputfolder, "plot_clns_overview_co_mutated_cancerdrivers_numbers.png"), plot = p, width = 4, height = 6)
ggsave(filename = paste0(outputfolder, "plot_clns_overview_co_mutated_cancerdrivers_numbers.pdf"), plot = p, width = 4, height = 6)

test <- cancerdriv_tiss_comut %>%
  group_by(Cancer_driver_1, Cancer_driver_2) %>%
  summarise(
    nComut = sum(nComut),
    nTotal = sum(nTissueTotal),
    nComut = sum(nComut)
  ) %>%
  mutate(ratio_Comut = nComut / nTotal)

test <- test %>%
  left_join(cds_numbers, by = c("Cancer_driver_1" = "Gene")) %>%
  rename(nGeneTotal_1 = nGeneTotal) %>%
  left_join(cds_numbers, by = c("Cancer_driver_2" = "Gene")) %>%
  rename(nGeneTotal_2 = nGeneTotal) %>%
  mutate(
    ratio_cComut_totmut = ifelse(Cancer_driver_1 == Cancer_driver_2, NA, nComut / nGeneTotal_1),
    ratio_onlymut_totmut = ifelse(Cancer_driver_1 == Cancer_driver_2, nComut / nGeneTotal_1, NA)
  )

p <- ggplot(data = test, aes(x = Cancer_driver_2, y = Cancer_driver_1)) +
  geom_tile(aes(fill = ratio_cComut_totmut)) +
  scale_fill_gradientn(colours = c("white", colorblindfr$main[4]), values = c(0, 1), na.value = "transparent") +
  labs(fill = "# co-mutated clns/\n# clns with mutation in gene 1") +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(fill = ratio_onlymut_totmut)) +
  scale_fill_gradientn(colours = c("white", colorblindfr$main[3]), values = c(0, 1), na.value = "transparent") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = NULL,
    x = "Cancer driver 2",
    y = "Cancer driver 1",
    fill = "# clns only mutated in gene /\n# clns with mutation in gene"
  ) +
  theme(text = element_text(size = 16))
p
height <- 0.3 * length(cancer_driver_genes)
width <- height + 4.8
ggsave(filename = paste0(outputfolder, "plot_clns_overview_co_mutated_cancerdrivers.png"), plot = p, width = width, height = height)
ggsave(filename = paste0(outputfolder, "plot_clns_overview_co_mutated_cancerdrivers.pdf"), plot = p, width = width, height = height)
