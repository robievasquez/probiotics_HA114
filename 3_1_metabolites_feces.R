# Fecal metabolomics HA-114 vs water - Figure 6A-B, Supplementary Fig. 21, Supplementary Table 6
# Samples F1-F8: HA-114-treated (week 28); F9-F16: water-treated (week 21)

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

# Replace non-detect zeros (post median-normalization) per metabolite: 1/20 of the
# smallest positive normalized value of that metabolite. Rows are metabolites here.
replace_zeros <- function(df) {
  m <- as.matrix(df)
  for (i in seq_len(nrow(m))) {
    pos <- !is.na(m[i, ]) & m[i, ] > 0
    stopifnot(any(pos)) # every metabolite is detected in at least one sample
    m[i, !is.na(m[i, ]) & m[i, ] == 0] <- min(m[i, pos]) / 20
  }
  out <- as.data.frame(m)
  colnames(out) <- colnames(df)
  rownames(out) <- rownames(df)
  out
}

# The processed RDS files have their non-detects at one dataset-wide floor (1/20 of
# the smallest positive value in the whole dataset, then log10), so these cells
# are the dataset minimum. Move them to the per-metabolite floor of replace_zeros():
# 1/20 of the smallest detected value of that metabolite. Samples are rows here.
per_metabolite_floor <- function(met_log10) {
  m <- as.matrix(met_log10)
  nd <- abs(m - min(m)) < 1e-9
  for (j in which(colSums(nd) > 0)) {
    stopifnot(any(!nd[, j]))
    m[nd[, j], j] <- min(m[!nd[, j], j]) - log10(20)
  }
  as.data.frame(m)
}

dir.create("r_out_metabolites_feces", showWarnings = FALSE)

#----------------------------------------------------------------------------
# 1. Data
#----------------------------------------------------------------------------
# The processed data (median-normalized, zeros replaced by one dataset-wide floor, log10) are in
# data/metabolomics_feces/. If the raw CMRF exports are placed in that folder,
# they are processed again here instead.
raw_meta <- "data/metabolomics_feces/meta_metabolites_feces.xlsx"
raw_data <- "data/metabolomics_feces/data_metabolites_feces.xlsx"

if (file.exists(raw_meta) && file.exists(raw_data)) {
  df_fec <- rio::import(raw_meta) %>%
    dplyr::select(SampleID, Group) %>%
    mutate(Group = case_when(str_detect(Group, "HA-114") ~ "HA-114-treated",
                             str_detect(Group, "Control") ~ "Water-treated",
                             .default = NA))

  met_fec <- rio::import(raw_data) %>%
    mutate(compound = str_remove(compound, "-->.*"))
  IDs <- colnames(met_fec)[2:ncol(met_fec)]
  rownames(met_fec) <- met_fec$compound
  met_fec$compound <- NULL

  # Normalize each sample by its median, replace non-detects, log10-transform
  met_fec <- met_fec %>%
    mutate(across(everything(), ~ as.numeric(.x) / median(as.numeric(.x), na.rm = TRUE)))
  met_fec <- replace_zeros(met_fec)
  met_fec <- apply(t(met_fec), 2, function(x) log10(as.numeric(x)))
  met_fec <- as.data.frame(met_fec)
  rownames(met_fec) <- IDs
} else {
  df_fec <- readRDS("data/metabolomics_feces/metadata_feces.RDS")
  met_fec <- readRDS("data/metabolomics_feces/metabolomics_feces.RDS")
  met_fec <- per_metabolite_floor(met_fec)
}
dim(met_fec) # 16 samples, 137 compounds
stopifnot(!anyNA(met_fec), setequal(rownames(met_fec), df_fec$SampleID))

# Saved for 3_3 and 3_4
saveRDS(df_fec, "r_out_metabolites_feces/metadata.RDS")
saveRDS(met_fec, "r_out_metabolites_feces/metabolomics_feces.RDS")

#----------------------------------------------------------------------------
# 2. PCA with PERMANOVA (Figure 6A)
#----------------------------------------------------------------------------
meta_fec <- df_fec %>%
  rename(ID = SampleID) %>%
  mutate(Group = fct_rev(Group))

# PCA plot metabolites #
met_fec_subset <- met_fec %>% 
  as.data.frame() %>%
  rownames_to_column(var = "ID") %>% 
  filter(!ID == "F14") %>% # EXCLUDING F14, outlier
  column_to_rownames(var = "ID")
dim(met_fec_subset)
met_fec_subset <- as.matrix(met_fec_subset)
set.seed(112)
pca_fec <- prcomp(met_fec_subset, center = TRUE, scale = TRUE)
write.csv(pca_fec$rotation[, 1:5], "r_out_metabolites_feces/pca_loadings_noF14.csv") # Supplementary Table 6
df_fec <- as.data.frame(pca_fec$x[, 1:5])
summary(pca_fec)
pc1_ev_fec <- round(summary(pca_fec)$importance[2,1] * 100, 2)
pc2_ev_fec <- round(summary(pca_fec)$importance[2,2] * 100, 2)
head(df_fec)
df_fec$ID <- rownames(df_fec)
df_fec$Group <- meta_fec$Group[match(df_fec$ID, meta_fec$ID)]
df_fec$ID <- meta_fec$ID[match(df_fec$ID, meta_fec$ID)]
df_fec <- df_fec %>% arrange(Group)

# PERMANOVA (adonis) tests #
scaled_met_fec <- scale(met_fec_subset, center = TRUE, scale = TRUE)
dist_matrix_fec <- vegdist(scaled_met_fec, method = "euclidean")
metadata_fec <- meta_fec[match(rownames(met_fec_subset), meta_fec$ID), ]

# Test for Group
set.seed(112)
adonis_group_fec <- adonis2(dist_matrix_fec ~ Group, 
                            data = metadata_fec, 
                            permutations = 999, 
                            by = "term")
print(adonis_group_fec)

### Plot the PCA with adnois test
(pca_fec <- ggplot(df_fec, aes(x=PC1, y=PC2, color=Group)) +
    stat_ellipse(geom = "polygon", aes(fill = Group, color = Group),
                 alpha = 0.3) +
    geom_point(size = 5) +
    ggtitle('PCA fecal metabolites') +
    scale_color_manual(values = c("Water-treated" = "#E5C494",
                                  "HA-114-treated" = "#E78AC3")) +
    scale_fill_manual(values = c("Water-treated" = "#E5C494",
                                 "HA-114-treated" = "#E78AC3"), guide = "none") +
    labs(x=str_c('PC1 ', pc1_ev_fec, '%'), y=str_c('PC2 ', pc2_ev_fec, '%')) +
    theme_Publication() +
    theme(legend.title = element_blank(),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14),
          legend.position = "bottom") +
    geom_text(data = as.data.frame(adonis_group_fec)["Group", ],
              aes(x = -Inf, y = Inf,
                  label = paste0("R\u00b2 = ", round(R2, 3),
                                 ", p = ", round(`Pr(>F)`, 3))),
              hjust = -0.1, vjust = 1.1, size = 5, inherit.aes = FALSE))

ggsave("r_out_metabolites_feces/pca_feces_noF14.png", pca_fec, device = "png", bg = "white", width = 6, height = 6, dpi = 300)


#----------------------------------------------------------------------------
# 3. Wilcoxon tests and heatmap (Figure 6B, Supplementary Table 6)
#----------------------------------------------------------------------------
# F14 is excluded as an outlier (outside the 95% ellipse in the PCA)
met_fec_sub <- met_fec %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID") %>%
  filter(!SampleID == "F14") %>%
  column_to_rownames(var = "SampleID")
meta_fec_sub <- readRDS("r_out_metabolites_feces/metadata.RDS") %>%
  rename(ID = SampleID) %>%
  dplyr::filter(!ID == "F14")

# Compute Wilcoxon on all metabolites (Water vs HA114)
met_with_meta_fec_sub <- met_fec_sub %>%
  rownames_to_column("ID") %>%
  left_join(meta_fec_sub %>% dplyr::select(ID, Group), by = "ID")

wilcox_results_fec_sub <- map_dfr(colnames(met_fec_sub), function(m) {
  df_fec_sub <- met_with_meta_fec_sub %>% dplyr::select(ID, Group, value = all_of(m))
  test <- wilcox.test(value ~ Group, data = df_fec_sub)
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
write.csv(wilcox_results_fec_sub, "r_out_metabolites_feces/wilcoxon_metabolites_noF14.csv", row.names = FALSE)

# Filter: metabolites with significant p-vals (nominal p < 0.05)
sig_metabolites_fec_sub <- wilcox_results_fec_sub %>%
  filter(p_value < 0.05) %>%
  pull(metabolite)
sig_metabolites_fec_sub

# Prepare metabolite data matrix
met_matrix_fec_sub <- met_fec_sub %>%
  dplyr::select(all_of(sig_metabolites_fec_sub)) %>%
  mutate(across(everything(.), ~ scale(.x)))%>%
  as.matrix() %>% t()

# Get sample metadata
sample_info_fec_sub <- meta_fec_sub %>%
  dplyr::select(ID, Group) %>%
  filter(ID %in% colnames(met_matrix_fec_sub)) %>%
  mutate(Group = factor(Group, levels = c("Water-treated", "HA-114-treated"))) %>%
  arrange(Group)
met_matrix_fec_sub <- met_matrix_fec_sub[, sample_info_fec_sub$ID]
# Samples as rows, same order as sample_info_fec_sub, so annotations line up
met_matrix_transposed <- t(met_matrix_fec_sub)
pval_fec_sub <- wilcox_results_fec_sub[match(rownames(met_matrix_fec_sub), wilcox_results_fec_sub$metabolite), ]

# Define color functions for heatmap
col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("#8DA0CB", "#FAFAFA", "#FC8D62")) # color mapping for blocks heatmap
pvalue_col_fun = colorRamp2(c(0, 1, 3), c("lightgrey", "white", pal_nejm()(5)[5])) # color mapping for -log10(pvalue)

row_ha_samples <- rowAnnotation(
  Group = sample_info_fec_sub$Group,
  col = list(Group = c("Water-treated" = "#E5C494", "HA-114-treated" = "#E78AC3")), 
  show_annotation_name = FALSE
)


col_ha_qvals <- columnAnnotation(
  interaction = anno_simple(-log10(pval_fec_sub$q_value),
                            which = 'column',            # FLIPPED to column
                            col = pvalue_col_fun,
                            pch = pval_fec_sub$sig,
                            pt_gp = gpar(fontsize = 7)
  ),
  show_annotation_name = FALSE,
  height = unit(0.6, "cm")                             # Width becomes Height
)

(pl1_fec_sub <- Heatmap(met_matrix_transposed, 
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
                        
                        row_gap = unit(2, "mm")                # FLIPPED from column_gap
))


lgd_pvalue_sub = Legend(title = "q-value", col_fun = pvalue_col_fun, at = c(0, 1, 2, 3), 
                        labels = c("1", "0.1", "0.01", "0.001"))
lgd_sig_sub = Legend(pch = c("*","**","***"), type = "points",
                     labels = c("<0.05", "<0.01", "<0.001"),
                     legend_gp = gpar(fontsize = 8))
# padding = bottom, left, top, right. It is not stored in the drawn object,
# so draw() must be called with it on each device (screen and PDF).
# Extra right/bottom padding avoids clipping the rotated metabolite labels.
heatmap_padding <- unit(c(2, 17, 5, 5), "mm")

draw(pl1_fec_sub, annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub),
     padding = heatmap_padding, merge_legend = TRUE)

png("r_out_metabolites_feces/heatmap_noF14_new_col.png", width = 12, height = 6, units = "in", res = 300)
draw(pl1_fec_sub, annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub),
     padding = heatmap_padding, merge_legend = TRUE)
dev.off()

#----------------------------------------------------------------------------
# 4. Boxplots for significant metabolites (Supplementary Fig. 21)
#----------------------------------------------------------------------------

# Boxplots for all metabolites with a significant (BH-adjusted) q-value
sig_metabolites_qval_fec_sub <- wilcox_results_fec_sub %>%
  filter(q_value < 0.05) %>%
  pull(metabolite)

box_df_fec_sub <- met_fec_sub %>%
  as.data.frame() %>%
  rownames_to_column("ID") %>%
  pivot_longer(-ID, names_to = "metabolite", values_to = "value") %>%
  filter(metabolite %in% sig_metabolites_qval_fec_sub) %>%
  left_join(sample_info_fec_sub, by = "ID") %>%
  mutate(metabolite = factor(metabolite, levels = sig_metabolites_qval_fec_sub),
         Group = factor(Group, levels = c("Water-treated", "HA-114-treated")))

# One q-value label per facet, taken directly from wilcox_results_fec
qval_labels_fec_sub <- wilcox_results_fec_sub %>%
  filter(metabolite %in% sig_metabolites_qval_fec_sub) %>%
  mutate(metabolite = factor(metabolite, levels = sig_metabolites_qval_fec_sub),
         label = paste0("p (adj) = ", format.pval(q_value, digits = 2, eps = 0.001)))

(box_sig_fec_sub <- ggplot(box_df_fec_sub, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.4) +
    geom_jitter(width = 0.2, alpha = 0.5, height = 0) +
    geom_text(data = qval_labels_fec_sub, aes(x = Inf, y = Inf, label = label),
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

ggsave("r_out_metabolites_feces/boxplots_sig_metabolites_noF14.png", box_sig_fec_sub, width = 10, height = 12, device = "png", bg = "white", dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
