# Serum metabolomics HA-114 vs water - Figure 6C-D, Supplementary Fig. 22, Supplementary Table 7
# Samples S1-S8: HA-114-treated (week 28); S9-S16: water-treated (week 21)

## Load libraries
library(tidyverse)
library(rio)
library(ggsci)
library(vegan)
library(ComplexHeatmap)
library(circlize)

theme_Publication <- function(base_size=16, base_family="sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(0.8), hjust = 0.5),
            #family = 'Helvetica'
            text = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(0.8)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(), 
            axis.line.x = element_line(colour="black"),
            axis.line.y = element_line(colour="black"),
            axis.ticks.x = element_line(),
            axis.ticks.y = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "right",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.2, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(5,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold"),
            plot.caption = element_text(face = "italic", size=rel(0.6))
    ))
} 

# Replace non-detect zeros (post median-normalization) with a single dataset-wide floor:
# 1/20 of the smallest positive normalized value, matching MetaboAnalyst's missing value estimation
replace_zeros <- function(df) {
  m <- as.matrix(df)
  floor_val <- min(m[m > 0], na.rm = TRUE) / 20
  m[m == 0] <- floor_val
  out <- as.data.frame(m)
  colnames(out) <- colnames(df)
  rownames(out) <- rownames(df)
  out
}

dir.create("r_out_metabolites_serum", showWarnings = FALSE)

#----------------------------------------------------------------------------
# 1. Data
#----------------------------------------------------------------------------
# The processed data (median-normalized, zeros replaced, log10; Inosine,
# myo-inositol and folinate removed) are in data/metabolomics_serum/. If the raw
# CMRF exports are placed in that folder, they are processed again here instead.
raw_meta <- "data/metabolomics_serum/meta_metabolites_serum.xlsx"
raw_data <- "data/metabolomics_serum/data_metabolites_serum.xlsx"

if (file.exists(raw_meta) && file.exists(raw_data)) {
  df_ser <- rio::import(raw_meta) %>%
    dplyr::select(SampleID, Group) %>%
    mutate(Group = case_when(str_detect(Group, "HA-114") ~ "HA-114-treated",
                             str_detect(Group, "Control") ~ "Water-treated",
                             .default = NA))

  met_ser <- rio::import(raw_data) %>%
    mutate(compound = str_remove(compound, "-->.*"))
  IDs <- colnames(met_ser)[2:ncol(met_ser)]
  rownames(met_ser) <- met_ser$compound
  met_ser$compound <- NULL

  # Normalize each sample by its median, replace non-detects, log10-transform
  met_ser <- met_ser %>%
    mutate(across(everything(), ~ as.numeric(.x) / median(as.numeric(.x), na.rm = TRUE)))
  met_ser <- replace_zeros(met_ser)
  met_ser <- apply(t(met_ser), 2, function(x) log10(as.numeric(x)))
  met_ser <- met_ser %>%
    as.data.frame() %>%
    dplyr::select(-`Inosine`, -`MYO-INOSITOL-also-Cyclohexanehexol`, -`Folinate`)
  rownames(met_ser) <- IDs
} else {
  df_ser <- readRDS("data/metabolomics_serum/metadata.RDS")
  met_ser <- readRDS("data/metabolomics_serum/metabolomics_serum.RDS")
}
dim(met_ser) # 16 samples, 134 compounds
stopifnot(!anyNA(met_ser), setequal(rownames(met_ser), df_ser$SampleID))

# Saved for 3_3 and 3_4
saveRDS(df_ser, "r_out_metabolites_serum/metadata.RDS")
saveRDS(met_ser, "r_out_metabolites_serum/metabolomics_serum.RDS")

#----------------------------------------------------------------------------
# 2. PCA with PERMANOVA (Figure 6C)
#----------------------------------------------------------------------------
meta_ser <- df_ser %>%
  rename(ID = SampleID) %>%
  mutate(Group = fct_rev(Group))

set.seed(112)
pca_initial <- prcomp(as.matrix(met_ser), center = TRUE, scale = TRUE) # Initial PCA on ALL samples to detect statistical outliers
init_scores <- as.data.frame(pca_initial$x[, 1:2])

n <- nrow(init_scores)
k <- 2
conf_level <- 0.95

T2_scores <- (init_scores$PC1 / sd(init_scores$PC1))^2 + 
  (init_scores$PC2 / sd(init_scores$PC2))^2
T2_crit <- (k * (n - 1) / (n - k)) * qf(conf_level, df1 = k, df2 = n - k)

outliers_detected <- rownames(init_scores)[T2_scores > T2_crit]
message("Outliers detected (95% Hotelling's T2): ", 
        ifelse(length(outliers_detected) == 0, "None", paste(outliers_detected, collapse = ", ")))

met_ser_subset <- met_ser %>% # Subset data by removing detected outliers
  as.data.frame() %>%
  rownames_to_column(var = "ID") %>% 
  filter(!ID %in% outliers_detected) %>% 
  column_to_rownames(var = "ID")

dim(met_ser_subset)
met_ser_subset <- as.matrix(met_ser_subset)

set.seed(112)
pca_ser <- prcomp(met_ser_subset, center = TRUE, scale = TRUE)
write.csv(pca_ser$rotation[, 1:5], "r_out_metabolites_serum/pca_loadings.csv") # Supplementary Table 7

pca_scores_ser <- as.data.frame(pca_ser$x[, 1:5])
summary(pca_ser)
pc1_ev_ser <- round(summary(pca_ser)$importance[2,1] * 100, 2)
pc2_ev_ser <- round(summary(pca_ser)$importance[2,2] * 100, 2)

pca_scores_ser$ID <- rownames(pca_scores_ser)
pca_scores_ser$Group <- meta_ser$Group[match(pca_scores_ser$ID, meta_ser$ID)]
pca_scores_ser <- pca_scores_ser %>% arrange(Group)

# PERMANOVA (adonis2) tests
scaled_met_ser <- scale(met_ser_subset, center = TRUE, scale = TRUE)
dist_matrix_ser <- vegdist(scaled_met_ser, method = "euclidean")
metadata_ser <- meta_ser[match(rownames(met_ser_subset), meta_ser$ID), ]

set.seed(112)
adonis_group_ser <- adonis2(dist_matrix_ser ~ Group, 
                            data = metadata_ser, 
                            permutations = 999, 
                            by = "term")
print(adonis_group_ser)

# Plot the PCA with adonis2 results
pca_plot_ser <- ggplot(pca_scores_ser, aes(x = PC1, y = PC2, color = Group)) +
  stat_ellipse(geom = "polygon", aes(fill = Group, color = Group),
               alpha = 0.3) +
  geom_point(size = 5) +
  ggtitle('PCA serum metabolites') +
  scale_color_manual(values = c("Water-treated" = "#E5C494",
                                "HA-114-treated" = "#E78AC3")) +
  scale_fill_manual(values = c("Water-treated" = "#E5C494",
                               "HA-114-treated" = "#E78AC3"), guide = "none") +
  labs(x = str_c('PC1 ', pc1_ev_ser, '%'), y = str_c('PC2 ', pc2_ev_ser, '%')) +
  theme_Publication() +
  theme(legend.title = element_blank(),
        axis.text = element_text(size = 12),
        legend.text = element_text(size = 14),
        legend.position = "bottom") +
  geom_text(data = as.data.frame(adonis_group_ser)["Group", ],
            aes(x = -Inf, y = Inf,
                label = paste0("R\u00b2 = ", round(R2, 3),
                               ", p = ", round(`Pr(>F)`, 3))),
            hjust = -0.1, vjust = 1.1, size = 5, inherit.aes = FALSE)

print(pca_plot_ser)

ggsave("r_out_metabolites_serum/pca_serum_no_outlier.png", pca_plot_ser, 
       width = 6, height = 6, device = "png", bg = "white", dpi = 300, units = "in")

#----------------------------------------------------------------------------
# 3. Wilcoxon tests and heatmap (Figure 6D, Supplementary Table 7)
#----------------------------------------------------------------------------
# S5 and S14 is excluded as an outlier (outside the 95% Hotelling's T2 )
met_ser_sub <- met_ser %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID") %>%
  filter(!SampleID %in% c("S5", "S14")) %>%
  column_to_rownames(var = "SampleID")
meta_ser_sub <- readRDS("r_out_metabolites_serum/metadata.RDS") %>%
  rename(ID = SampleID) %>%
  dplyr::filter(!ID %in% c("S5", "S14"))

# Compute Wilcoxon on all metabolites (Water vs HA114)
met_with_meta_ser_sub <- met_ser_sub %>%
  rownames_to_column("ID") %>%
  left_join(meta_ser_sub %>% dplyr::select(ID, Group), by = "ID")

wilcox_results_ser_sub <- map_dfr(colnames(met_ser_sub), function(m) {
  df_ser_sub <- met_with_meta_ser_sub %>% dplyr::select(ID, Group, value = all_of(m))
  test <- wilcox.test(value ~ Group, data = df_ser_sub)
  tibble(metabolite = m, p_value = test$p.value)
}) %>%
  mutate(
    q_value = p.adjust(p_value, method = "BH"),
    sig = case_when(
      q_value < 0.001 ~ "***",
      q_value < 0.01  ~ "**",
      q_value < 0.05  ~ "*",
      TRUE ~ ""
    )
  )
write.csv(wilcox_results_ser_sub, "r_out_metabolites_serum/wilcoxon_metabolites_no_outlier.csv", row.names = FALSE)

# Filter: metabolites with significant p-vals (nominal p < 0.05)
sig_metabolites_ser_sub <- wilcox_results_ser_sub %>%
  filter(p_value < 0.05) %>%
  pull(metabolite)
sig_metabolites_ser_sub

# Prepare metabolite data matrix
met_matrix_ser_sub <- met_ser_sub %>%
  dplyr::select(all_of(sig_metabolites_ser_sub)) %>%
  mutate(across(everything(.), ~ scale(.x)))%>%
  as.matrix() %>% t()

# Get sample metadata
sample_info_ser_sub <- meta_ser_sub %>%
  dplyr::select(ID, Group) %>%
  filter(ID %in% colnames(met_matrix_ser_sub)) %>%
  mutate(Group = factor(Group, levels = c("Water-treated", "HA-114-treated"))) %>%
  arrange(Group)
met_matrix_ser_sub <- met_matrix_ser_sub[, sample_info_ser_sub$ID]
# Samples as rows, same order as sample_info_ser_sub, so annotations line up
met_matrix_transposed <- t(met_matrix_ser_sub)
pval_ser_sub <- wilcox_results_ser_sub[match(rownames(met_matrix_ser_sub), wilcox_results_ser_sub$metabolite), ]

# Define color functions for heatmap
col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("#8DA0CB", "#FAFAFA", "#FC8D62")) # color mapping for blocks heatmap
pvalue_col_fun = colorRamp2(c(0, 1, 3), c("lightgrey", "white", pal_nejm()(5)[5])) # color mapping for -log10(pvalue)

row_ha_samples <- rowAnnotation(
  Group = sample_info_ser_sub$Group,
  col = list(Group = c("Water-treated" = "#E5C494", "HA-114-treated" = "#E78AC3")), 
  show_annotation_name = FALSE
)


col_ha_qvals <- columnAnnotation(
  interaction = anno_simple(-log10(pval_ser_sub$q_value),
                            which = 'column',            # FLIPPED to column
                            col = pvalue_col_fun,
                            pch = pval_ser_sub$sig,
                            pt_gp = gpar(fontsize = 7)
  ),
  show_annotation_name = FALSE,
  height = unit(0.6, "cm")                             # Width becomes Height
)

(pl1_ser_sub <- Heatmap(met_matrix_transposed, 
                       name = "Z-score", 
                       col = col_fun, 
                       rect_gp = gpar(col = "white", lwd = 2),
                       column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
                       
                       # Samples are now rows
                       row_order = seq_len(nrow(met_matrix_transposed)),
                       left_annotation = row_ha_samples,
                       cluster_rows = FALSE,                 # keep group order; row_order would override clustering anyway
                       show_row_dend = FALSE,
                       
                       # Metabolites are now columns
                       bottom_annotation = col_ha_qvals,         # FLIPPED from left_annotation
                       clustering_method_columns = "ward.D",     # FLIPPED from rows
                       column_dend_side = "top",           # FLIPPED from row_dend_side = "right"
                       
                       column_names_side = "bottom",          # Puts metabolite names at bottom
                       column_names_gp = grid::gpar(fontsize = 12),
                       column_names_rot = 45, 
                       show_row_names = FALSE,                # FLIPPED from show_column_names
                       
                       row_gap = unit(2, "mm"),               # FLIPPED from column_gap
                       column_names_max_height = max_text_width(
                         colnames(met_matrix_transposed), 
                         gp = gpar(fontsize = 12))
))
                       
lgd_pvalue_sub = Legend(title = "q-value", col_fun = pvalue_col_fun, at = c(0, 1, 2, 3), 
                        labels = c("1", "0.1", "0.01", "0.001"))
lgd_sig_sub = Legend(pch = c("*","**","***"), type = "points",
                     labels = c("<0.05", "<0.01", "<0.001"),
                     legend_gp = gpar(fontsize = 10))
pl1_ser_anno_sub <- draw(pl1_ser_sub, annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub))

# Extra left padding avoids clipping the longest row (metabolite) label
# merge_legend stacks the heatmap and annotation legends into a single column
png("r_out_metabolites_serum/heatmap_no_outlier.png", width = 12, height = 8, units = "in", res = 300)

draw(
  pl1_ser_sub,
  annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub),
  merge_legend = TRUE,
  padding = unit(c(10, 35, 5, 5), "mm")
)

dev.off()

#----------------------------------------------------------------------------
# 4. Boxplots for significant metabolites (Supplementary Fig. 22)
#----------------------------------------------------------------------------

# Boxplots for all metabolites with a significant (BH-adjusted) q-value
sig_metabolites_qval_ser_sub <- wilcox_results_ser_sub %>%
  filter(q_value < 0.05) %>%
  pull(metabolite)

box_df_ser_sub <- met_ser_sub %>%
  as.data.frame() %>%
  rownames_to_column("ID") %>%
  pivot_longer(-ID, names_to = "metabolite", values_to = "value") %>%
  filter(metabolite %in% sig_metabolites_qval_ser_sub) %>%
  left_join(sample_info_ser_sub, by = "ID") %>%
  mutate(metabolite = factor(metabolite, levels = sig_metabolites_qval_ser_sub),
         Group = factor(Group, levels = c("Water-treated", "HA-114-treated")))

# One q-value label per facet, taken directly from wilcox_results_ser
qval_labels_ser_sub <- wilcox_results_ser_sub %>%
  filter(metabolite %in% sig_metabolites_qval_ser_sub) %>%
  mutate(metabolite = factor(metabolite, levels = sig_metabolites_qval_ser_sub),
         label = paste0("p (adj) = ", format.pval(q_value, digits = 2, eps = 0.001)))

(box_sig_ser_sub <- ggplot(box_df_ser_sub, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.4) +
    geom_jitter(width = 0.2, alpha = 0.5, height = 0) +
    geom_text(data = qval_labels_ser_sub, aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.5, vjust = 1.5, size = 3.5) +
    facet_wrap(~metabolite, scales = "free_y", ncol = 4 ,labeller = labeller(metabolite = label_wrap_gen(20))) +
    scale_fill_manual(values = c("Water-treated" = "#E5C494", "HA-114-treated" = "#E78AC3")) +
    labs(x = NULL, y = "log10(concentration)") +
    theme_Publication() +
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 11),
          legend.text = element_text(size = 11),
          legend.key.size = unit(0.6, "cm"), 
          strip.text = element_text(size=10),
          legend.title = element_blank(),
          legend.position = "bottom"))

ggsave("r_out_metabolites_serum/boxplots_sig_metabolites_no_outlier.png", box_sig_ser_sub, width = 12, height = 6, device = "png", bg = "white", dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
