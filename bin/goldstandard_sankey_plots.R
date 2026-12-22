#!/usr/bin/env Rscript

# Load required libraries
library(tidyverse)
library(ggalluvial)

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript goldstandard_sankey_plots.R <tiss_assoc_table.csv> <tisscd_assoc_table.csv> <output_prefix> <project_root>")
}

tiss_file <- args[1]
tisscd_file <- args[2]
output_prefix <- args[3]
project_root <- args[4]

source(file.path(project_root, "bin", "modules", "basic_variables.R"))

# ggplot geom_text() uses size in mm; convert pt to mm (same convention as grid graphics)
mm_per_pt <- 25.4 / 72.27

# Figure size (in) aligned with goldstandard_generate_plots.py (e.g. width 6.5")
ggsave_width_in <- 3
ggsave_height_in <- 7

# Function to create alluvial data from table
create_alluvial_data <- function(data, target_name) {
  # Get columns starting with "in_" and convert to long format
  data_filtered <- data %>%
    select(starts_with("in_")) %>%
    select(-matches("lenient")) %>%
    select(-matches("CERES")) %>%
    select(-matches("literature")) %>%
    filter(if_any(everything(), ~ . == TRUE))

  alluvial_data <- data_filtered %>%
    summarise(across(everything(), ~sum(. == TRUE, na.rm = TRUE))) %>%
    pivot_longer(
      cols = everything(),
      names_to = "source",
      values_to = "value"
    ) %>%
    filter(value > 0) %>%
    mutate(
      source = str_remove(source, "^in_") %>%
        str_remove("_strict"),
      target = target_name
    )
  list(data_filtered = data_filtered, alluvial_data = alluvial_data)
}

# Function to create and save alluvial plot
create_alluvial_plot <- function(data, output_file) {
  # Prepare data for ggalluvial
  level_order = c("Tissue associations", "Tissue-cancer driver associations")
  plot_data <- data %>%
    mutate(
      source = factor(source),
      target = factor(target, levels = level_order),
      target_n = factor(target_n),
      value_sqrt = sqrt(value),
      value = value
    )
  
  # Create mapping between target_n and target for colors and labels
  target_mapping <- unique(plot_data[c("target", "target_n")])
  
  # Update plot_data with properly ordered target_n factor
  plot_data <- plot_data %>%
    mutate(
      source = factor(source, levels = c("Dvir", "Kim", "Behan", "Pacini", "CEN-tools", "PLMCECS", "Srivatsa")),
      target_n = factor(target_n, levels = target_mapping$target_n[match(levels(target), target_mapping$target)])
    )
  target_colors <- setNames(
    c(colorblindfr$main[3], colorblindfr$main[4]),
    levels(plot_data$target_n)
  )
  # Create label mapping from target_n to target
  target_labels <- setNames(
    as.character(target_mapping$target),
    as.character(target_mapping$target_n)
  )
  
  # Create the plot
  p <- ggplot(plot_data,
       aes(axis1 = source, axis2 = target_n, y = value_sqrt)) +
    geom_alluvium(aes(fill = target_n), alpha = 0.7, width = 1/3) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 1/3) +
    geom_text(
      stat = "stratum",
      aes(label=after_stat(stratum)),
      # aes(label = ifelse(after_stat(x) == 1,
      #                   levels(plot_data$source)[after_stat(stratum)],
      #                   NA)),
      # Match matplotlib tick fontsize fontsizes[3] (8 pt)
      size = fontsizes[3] * mm_per_pt
    ) +
    scale_x_discrete(limits = c("Source", "Target"),
                    expand = c(0.05, 0.05),
                    labels = NULL) +
    scale_fill_manual(
      values = c(target_colors, setNames(rep("white", length(unique(plot_data$source))), unique(plot_data$source))),
      breaks = names(target_colors),
      labels = target_labels[names(target_colors)],
      name = NULL
    ) +
    guides(fill = guide_legend(nrow = 2)) + 
    theme_minimal() + 
    theme(
      legend.position = "top",
      axis.title = element_blank(),
      axis.text = element_blank(),
      panel.grid = element_blank(),
      legend.text = element_text(size = fontsizes[3]),
      legend.title = element_text(size = fontsizes[2]),
      plot.title = element_text(size = fontsizes[1]),
      # Tighten legend–panel gap (ggplot has no tight_layout; margins do the job)
      legend.margin = margin(t = 2, r = 2, b = 0, l = 2),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.spacing.y = grid::unit(2, "pt"),
      plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5)
    )

  # Save the plot (inches; width matches Python stacked/sensitivity figures)
  ggsave(
    paste0(output_file, ".png"),
    p,
    width = ggsave_width_in,
    height = ggsave_height_in,
    dpi = 300
  )
  plot_data %>% write_csv(paste0(output_file, "_data.csv"))
}

# Read data
tiss_data <- read_csv(tiss_file, show_col_types = FALSE)
tisscd_data <- read_csv(tisscd_file, show_col_types = FALSE)

# count the number of unique associations found by at least one of the selected resources
# tiss_data <- tiss_data %>%
#     select(starts_with("in_")) %>%
#     select(-matches("lenient")) %>%
#     select(-matches("CERES")) %>%
#     select(-matches("literature")) %>% filter(if_any(everything(), ~ . == TRUE))
# tisscd_data <- tisscd_data %>%
#     select(starts_with("in_")) %>%
#     select(-matches("lenient")) %>%
#     select(-matches("CERES")) %>%
#     select(-matches("literature")) %>%
#     filter(if_any(everything(), ~ . == TRUE))

# Create and combine alluvial data
a <- create_alluvial_data(tiss_data, "Tissue associations")
tiss_data<- a$data_filtered
tiss_alluvial <- a$alluvial_data
b <- create_alluvial_data(tisscd_data, "Tissue-cancer driver associations")
tisscd_data<- b$data_filtered
tisscd_alluvial <- b$alluvial_data

combined_alluvial <- bind_rows(tiss_alluvial, tisscd_alluvial)
combined_alluvial <- combined_alluvial %>%
    mutate(target_n = ifelse(target == "Tissue associations", nrow(tiss_data), nrow(tisscd_data))) 


# Create and save plot
create_alluvial_plot(combined_alluvial, paste0(output_prefix, "combined_alluvial"))
