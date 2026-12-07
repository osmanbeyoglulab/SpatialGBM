# C21 — Supplementary patient-level figures for Fig. 3 associations.
# Run after: python C21_identify_regulation_by_patient.py
#
# Fig. 3 itself remains the original within-section plot from M05
# (plots_manuscript/mp_specific_tfs.pdf). These panels use patients as
# biological replicates: colour = patient-level effect (median of sections).
# Point size is |patient-level effect|, not within-section P.

setwd("~/Desktop/Pitt/Project_zhang_gbm_v2/")
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(RColorBrewer)
library(scales)

source("aux_correlation.R")
dir.create("plots_revision/mp_specific", recursive = TRUE, showWarnings = FALSE)

FONTSIZE <- 15
RELSIZE <- 0.8

# ---------- helpers ----------

cluster_features <- function(data, feat_col) {
  mat <- data %>%
    select(all_of(c(feat_col, "patient", "diff"))) %>%
    pivot_wider(names_from = patient, values_from = diff, values_fill = 0) %>%
    column_to_rownames(feat_col)
  if (nrow(mat) <= 1) return(rownames(mat))
  hc <- hclust(dist(mat))
  rownames(mat)[hc$order]
}

factor_features <- function(data, feat_col) {
  data <- data %>% mutate(feature = .data[[feat_col]])
  feat_order_list <- data %>%
    group_by(subtype) %>%
    group_map(~ cluster_features(.x, "feature"))
  subtype_names <- data %>%
    group_by(subtype) %>%
    group_keys() %>%
    pull(subtype)
  levels_x <- map2(feat_order_list, subtype_names, ~ paste(.x, .y, sep = "|")) %>%
    unlist()
  data %>%
    mutate(
      feat_subtype = paste(feature, subtype, sep = "|"),
      feat_subtype = factor(feat_subtype, levels = levels_x)
    )
}

plot_patient_dot <- function(data, feat_col, fill_colors, color_name,
                             x_lab, y_lab, width, height, outfile,
                             color_limits, color_breaks,
                             label_fun = function(x) sub("\\|.*", "", x)) {
  data <- factor_features(data, feat_col)
  p <- ggplot(data, aes(x = feat_subtype, y = patient)) +
    geom_point(aes(size = abs(diff), color = diff)) +
    scale_color_gradientn(
      color_name,
      colors = fill_colors,
      breaks = color_breaks,
      limits = color_limits,
      oob = scales::oob_squish
    ) +
    scale_size_continuous(
      range = c(1, 5),
      name = "Patient-level\ndifference"
    ) +
    scale_x_discrete(labels = label_fun) +
    facet_grid(. ~ subtype, scales = "free_x", space = "free_x") +
    theme_bw() +
    labs(x = x_lab, y = "Patients") +
    theme(
      panel.grid = element_blank(),
      strip.placement = "outside",
      strip.background = element_rect(colour = "grey", fill = "white"),
      strip.text.x = element_text(angle = 90),
      plot.title = element_text(hjust = 0.5),
      legend.title = element_text(size = rel(RELSIZE)),
      legend.text = element_text(size = rel(RELSIZE)),
      legend.key.height = unit(1, "cm"),
      axis.title.x = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      text = element_text(size = FONTSIZE)
    )
  pdf(outfile, width = width, height = height)
  print(p)
  dev.off()
  invisible(p)
}

plot_summary_forest <- function(summary_csv, outfile, title, width = 9, height = 8) {
  tab <- read.csv(summary_csv)
  tab <- tab %>%
    mutate(
      sig = factor(
        ifelse(significant_BH_0.05, "P_adj < 0.05", "P_adj >= 0.05"),
        levels = c("P_adj < 0.05", "P_adj >= 0.05")
      ),
      pair = paste(feature, subtype, sep = " | "),
      pair = factor(pair, levels = pair[order(median_effect)])
    )
  p <- ggplot(tab, aes(x = median_effect, y = pair, color = sig)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
    geom_errorbar(aes(xmin = q1, xmax = q3), width = 0.3, linewidth = 0.4, orientation = "y") +
    geom_point(aes(size = n_patients)) +
    scale_color_manual(
      values = c("P_adj < 0.05" = "#B2182B", "P_adj >= 0.05" = "grey55"),
      name = "Patient-level\nWilcoxon (BH)"
    ) +
    scale_size_continuous(name = "N patients", range = c(1.5, 4)) +
    labs(
      x = "Median patient-level effect (IQR)",
      y = NULL,
      title = title
    ) +
    theme_bw() +
    theme(
      text = element_text(size = 10),
      axis.text.y = element_text(size = 9)
    )
  pdf(outfile, width = width, height = height)
  print(p)
  dev.off()
}

# ---------- patient-level dotplots (Supplementary Fig.) ----------

tfs <- read.csv("plots_revision/dataframes/mp_specific_tfs.csv")
plot_patient_dot(
  tfs, "TF",
  fill_colors = rev(brewer.pal(11, "PiYG")),
  color_name = "Patient-level\neffect (median\nof sections)",
  x_lab = "Transcription Factors",
  y_lab = "Patients",
  width = 16, height = 6,
  outfile = "plots_revision/mp_specific/mp_specific_tfs_patient.pdf",
  color_limits = c(-1.75, 1.75),
  color_breaks = seq(-1.5, 1.5, 0.5)
)

pws <- read.csv("plots_revision/dataframes/mp_specific_pws.csv")
plot_patient_dot(
  pws, "PW",
  fill_colors = rev(brewer.pal(11, "PuOr")),
  color_name = "Patient-level\neffect (median\nof sections)",
  x_lab = "Pathways",
  y_lab = "Patients",
  width = 15, height = 8,
  outfile = "plots_revision/mp_specific/mp_specific_pws_patient.pdf",
  color_limits = c(-1.75, 1.75),
  color_breaks = seq(-1.5, 1.5, 0.5)
)

dcs <- read.csv("plots_revision/dataframes/mp_specific_dcs.csv")
plot_patient_dot(
  dcs, "DC",
  fill_colors = brewer.pal(9, "Oranges"),
  color_name = "Patient-level\neffect (median\nof sections)",
  x_lab = "Drugs",
  y_lab = "Patients",
  width = 9, height = 9,
  outfile = "plots_revision/mp_specific/mp_specific_drugs_patient.pdf",
  color_limits = c(-0.25, 3.25),
  color_breaks = seq(0, 3, 1),
  label_fun = function(x) sub("^[^|]*\\|([^|]*)\\|.*", "\\1", x)
)

# ---------- compact association-level forest plots ----------

plot_summary_forest(
  "plots_revision/dataframes/patient_level_tfs_summary.csv",
  "plots_revision/mp_specific/patient_level_tfs_forest.pdf",
  "TF associations\npatient-level Wilcoxon",
  width = 6, height = 12
)
plot_summary_forest(
  "plots_revision/dataframes/patient_level_pws_summary.csv",
  "plots_revision/mp_specific/patient_level_pws_forest.pdf",
  "Pathway associations\npatient-level Wilcoxon",
  width = 8, height = 12
)
plot_summary_forest(
  "plots_revision/dataframes/patient_level_dcs_summary.csv",
  "plots_revision/mp_specific/patient_level_dcs_forest.pdf",
  "Drug associations\npatient-level Wilcoxon",
  width = 9, height = 6
)
