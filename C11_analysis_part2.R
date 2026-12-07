setwd("~/Desktop/Pitt/Project_zhang_gbm_v2/")
library(circlize)
library(ComplexHeatmap)
library(dplyr)
library(ggplot2)
library(ggpubr) 
library(ggrepel)
library(matrixStats)
library(patchwork)
library(RColorBrewer)
library(stringr)
library(tidyverse)
library(viridis)
source('aux_correlation.R')

# ========== ========== ========== ========== ========== ========== ========== ==========
#           Part 1: results
# ========== ========== ========== ========== ========== ========== ========== ==========

# Load Ravi data
moran_mrna = read.csv('dataframes/morani_ravi/mrna_tf_per_sample.csv', row.names=1)
moran_tfa_stan = read.csv('dataframes/morani_ravi/tfa_per_sample.csv', row.names=1)
moran_tfa_ridge = read.csv('plots_revision/dataframes/morani/ridge_tfa_per_sample.csv', row.names=1)
moran_tfa_decou = read.csv('plots_revision/dataframes/morani/decoupler_tfa_per_sample.csv', row.names=1)
moran_tfa_viper= read.csv('plots_revision/dataframes/morani/viper_tfa_per_sample.csv', row.names=1)

# Find common TFs between mRNA and TFA
common_tfs <- intersect(rownames(moran_mrna), rownames(moran_tfa_stan))

# Filter to common TFs and replace NAs with 0
moran_tfa_ridge_fil = moran_tfa_ridge[common_tfs, ]
moran_tfa_ridge_fil[is.na(moran_tfa_ridge_fil)] <- 0

moran_tfa_decou_fil = moran_tfa_decou[common_tfs, ]
moran_tfa_decou_fil[is.na(moran_tfa_decou_fil)] <- 0

moran_tfa_viper_fil = moran_tfa_viper[common_tfs, ]
moran_tfa_viper_fil[is.na(moran_tfa_viper_fil)] <- 0

# ========== ========== ========== ========== ========== ========== ========== ==========
#           Part 2: scatter plot
# ========== ========== ========== ========== ========== ========== ========== ==========

row_medians_mrna <- rowMedians(as.matrix(moran_mrna[, sapply(moran_mrna, is.numeric)]), na.rm = TRUE)
row_medians_stan <- rowMedians(as.matrix(moran_tfa_stan[, sapply(moran_tfa_stan, is.numeric)]), na.rm = TRUE)
row_medians_ridge <- rowMedians(as.matrix(moran_tfa_ridge_fil[, sapply(moran_tfa_ridge_fil, is.numeric)]), na.rm = TRUE)
row_medians_decou <- rowMedians(as.matrix(moran_tfa_decou_fil[, sapply(moran_tfa_decou_fil, is.numeric)]), na.rm = TRUE)
row_medians_viper <- rowMedians(as.matrix(moran_tfa_viper_fil[, sapply(moran_tfa_viper_fil, is.numeric)]), na.rm = TRUE)

df_moran <- data.frame(
  row_name    = names(row_medians_mrna),
  mrna        = as.numeric(row_medians_mrna),
  stan        = as.numeric(row_medians_stan),
  ridge       = as.numeric(row_medians_ridge),
  decoupler   = as.numeric(row_medians_decou),
  viper       = as.numeric(row_medians_viper),
  stringsAsFactors = FALSE
)
colnames(df_moran) <- c("row_name", "mrna", "stan", "ridge", "decoupler", "viper")

make_dotplot = function(df_moran, method){
  p <- ggplot(df_moran, aes(x = mRNA_m, y = TFA_m)) +
    geom_abline(intercept = 0, slope = 1, color = "#F46D43", linetype = "dashed", size = 1) +
    annotate("text", x = 0.35, y = 0.3,
             label = expression(italic(y) == italic(x)),
             size = 4, color = "#F46D43", hjust = 0, vjust = 0.5) +
    geom_point(size = 2, color = "#313695", shape = 21, fill = "#4575B4") +
    geom_label_repel(
      aes(label = label),
      size = 4, max.overlaps = Inf, box.padding = 0.5,
      label.padding = 0.1, label.size = 0.2,
      segment.color = "#666666",
      segment.size = 0.5,
      min.segment.length = 0,
      force = 20, force_pull = 1,
      # direction = "both", nudge_x = 0.02, nudge_y = 0.02
    ) +
    coord_cartesian(xlim = c(-0.05, 0.4), ylim = c(0, 0.8)) +
    scale_y_continuous(
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0", "0.25", "0.5", "0.75", "1")) +
    labs(x = "mRNA median Moran's I", y = sprintf("TF median Moran's I (%s)", method)) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 12, hjust = 0.5),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      axis.text = element_text(size = 12),
      panel.grid = element_blank()
    )
  return(p)
}

# ========== ========== ========== ========== 
#           Ridge
# ========== ========== ========== ========== 

df_moran_ridge <- data.frame(
  mRNA_m = row_medians_mrna,
  TFA_m = row_medians_ridge,
  row_name = names(row_medians_mrna)
) %>%
  mutate(
    label = case_when(
      mRNA_m > 0.1 ~ row_name,
      TFA_m > 0.98 ~ row_name,
      TRUE ~ ""
    )
  )

p_ridge = make_dotplot(df_moran_ridge, method = 'Ridge') + coord_cartesian(xlim = c(-0.05, 0.4), ylim = c(0, 0.8))
print(p_ridge)
my_save_pdf(p_ridge, 'plots_revision/dot_moran_ridge.pdf', width = 5, height = 5)

# ========== ========== ========== ========== 
#           Decoupler
# ========== ========== ========== ========== 

df_moran_decou <- data.frame(
  mRNA_m = row_medians_mrna,
  TFA_m = row_medians_decou,
  row_name = names(row_medians_mrna)
) %>%
  mutate(
    label = case_when(
      mRNA_m > 0.1 ~ row_name,
      TFA_m > 0.98 ~ row_name,
      TRUE ~ ""
    )
  )

p_decou = make_dotplot(df_moran_decou, method = 'decoupleR')
print(p_decou)
my_save_pdf(p_decou, 'plots_revision/dot_moran_decoupler.pdf', width = 5, height = 5)

# ========== ========== ========== ========== 
#           pyViper
# ========== ========== ========== ========== 

df_moran_viper <- data.frame(
  mRNA_m = row_medians_mrna,
  TFA_m = row_medians_viper,
  row_name = names(row_medians_mrna)
) %>%
  mutate(
    label = case_when(
      mRNA_m > 0.1 ~ row_name,
      TFA_m > 0.98 ~ row_name,
      TRUE ~ ""
    )
  )

p_viper = make_dotplot(df_moran_viper, method = 'pyVIPER')
print(p_viper)
my_save_pdf(p_viper, 'plots_revision/dot_moran_viper.pdf', width = 5, height = 5)

# ========== ========== ========== ========== 
#           Part 3: table
# ========== ========== ========== ========== 

methods <- c("stan", "ridge", "decoupler", "viper")
# 
# results <- lapply(methods, function(m) {
#   diff <- df_moran[[m]] - df_moran$mrna
#   pct_above <- mean(diff > 0, na.rm = TRUE) * 100
#   mean_diff <- mean(diff, na.rm = TRUE)
#   med_tf    <- median(df_moran[[m]], na.rm = TRUE)
#   med_mrna  <- median(df_moran$mrna, na.rm = TRUE)
#   wt <- wilcox.test(df_moran[[m]], df_moran$mrna,
#                     paired = TRUE, na.rm = TRUE)
#   data.frame(
#     Method      = m,
#     Pct_above   = sprintf("%.2f%%", pct_above),
#     Mean_diff   = sprintf("%.4f", mean_diff),
#     Median_TF   = sprintf("%.4f", med_tf),
#     Median_mRNA = sprintf("%.4f", med_mrna),
#     Wilcoxon_P  = formatC(wt$p.value, format = "e", digits = 2)
#   )
# })
# 
# df_summary <- bind_rows(results)
# df_summary$Method <- c("STAN", "Ridge", "decoupleR", "pyVIPER")
# df_summary

results <- lapply(methods, function(m) {
  diff <- df_moran[[m]] - df_moran$mrna
  
  n_total   <- sum(!is.na(diff))
  n_above   <- sum(diff > 0, na.rm = TRUE)
  pct_above <- n_above / n_total * 100
  
  median_diff <- median(diff, na.rm = TRUE)
  med_tf      <- median(df_moran[[m]], na.rm = TRUE)
  med_mrna    <- median(df_moran$mrna, na.rm = TRUE)
  
  wt <- wilcox.test(df_moran[[m]], df_moran$mrna,
                    paired = TRUE, na.rm = TRUE)
  
  data.frame(
    Method        = m,
    Median_TF     = sprintf("%.4f", med_tf),
    Median_mRNA   = sprintf("%.4f", med_mrna),
    Median_paired_delta = sprintf("%.4f", median_diff),
    N_above       = sprintf("%d/%d (%.2f%%)", n_above, n_total, pct_above),
    Wilcoxon_P    = formatC(wt$p.value, format = "e", digits = 2)
  )
})

df_summary <- bind_rows(results)
df_summary$Method <- c("STAN", "Ridge", "decoupleR", "pyVIPER")
df_summary

