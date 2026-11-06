# Clean metabolomics data HA-114 // FECES data from CMRF

## Load libraries
library(tidyverse)
library(rio)
library(forcats)
library(dplyr)
library(ggsci)
library(ggpubr)
library(vegan)
library(mixOmics)
library(patchwork)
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

# Function to calculate correlations and identify significant ones
correlate_bugs_metabolites <- function(merged_df, bugs, metabolites) {
  library(Hmisc)
  mat <- as.matrix(merged_df[, c(bugs, metabolites)])
  res <- rcorr(mat, type = "spearman")
  r <- res$r[bugs, metabolites, drop = FALSE]
  p <- res$P[bugs, metabolites, drop = FALSE]
  r_df <- as.data.frame(as.table(r), responseName = "Correlation") %>%
    rename(Bug = Var1, Metabolites = Var2)
  p_df <- as.data.frame(as.table(p), responseName = "P.value") %>%
    rename(Bug = Var1, Metabolites = Var2)
  left_join(r_df, p_df, by = c("Bug", "Metabolites"))
}


#----------------------------------------------------------------------------
# 1. Cleaning up the data
#----------------------------------------------------------------------------

## Open metadata
df_fec <- rio::import("../2_Data\ analysis/2_R/r_out_metabolites_feces/meta_metabolites_feces.xlsx") %>% 
  dplyr::select(SampleID, Group) %>%
  mutate(Group = case_when(str_detect(Group, "HA-114") ~ "HA-114-treated",
                           str_detect(Group, "Control") ~ "Water-treated",
                           .default = NA))
summary(df_fec$Group)
saveRDS(df_fec, "r_out_metabolites_feces/metadata.RDS")
df_fec <- readRDS("r_out_metabolites_feces/metadata.RDS")

# Open metabolomics data
met_fec <- rio::import("../2_Data\ analysis/2_R/r_out_metabolites_feces/data_metabolites_feces.xlsx") %>%
  mutate(compound = str_remove(compound, "-->.*"))

IDs <- colnames(met_fec)[2:ncol(met_fec)]
rownames(met_fec) <- met_fec$compound
met_fec$compound <- NULL
dim(met_fec) #137 compounds and 16 samples

# Normalize each sample by its median value before log10 transformation
met_fec <- met_fec %>%
  mutate(across(everything(), ~ as.numeric(.x) / median(as.numeric(.x), na.rm = TRUE)))

met_fec <- replace_zeros(met_fec)

met_fec <- apply(t(met_fec), 2, function(x) log10(as.numeric(x)))
met_ser <- met_ser %>%
  as.data.frame()
rownames(met_fec) <- IDs
head(met_fec)
dim(met_fec) #137 compounds and 16 samples
any(sapply(met_fec, function(x) sum(is.na(x))))
sapply(met_fec, function(x) sd(x))
saveRDS(met_fec, "r_out_metabolites_feces/metabolomics_feces.RDS")

met_fec <- readRDS("r_out_metabolites_feces/metabolomics_feces.RDS")
df_fec %>%  filter(SampleID %in% rownames(met_fec))

#----------------------------------------------------------------------------
# 2. PCA and PLS-DA
#----------------------------------------------------------------------------
# Opening data files #
meta_fec <- readRDS("r_out_metabolites_feces/metadata.RDS") %>%
  rename(ID = SampleID) %>%
  mutate(Group = fct_rev(Group))
meta_fec %>% filter(!ID == "F14")

met_fec <- readRDS("r_out_metabolites_feces/metabolomics_feces.RDS")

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
    scale_color_manual(values = pal_nejm()(2)[c(2,1)]) +
    scale_fill_manual(values = pal_nejm()(2)[c(2,1)]) +
    theme_minimal() +
    labs(x=str_c('PC1 ', pc1_ev_fec, '%'), y=str_c('PC2 ', pc2_ev_fec, '%')) +
    theme_Publication() +
    theme(legend.title = element_blank(),
          legend.position = "bottom") +
    geom_text(data = as.data.frame(adonis_group_fec)["Group", ],
              aes(x = Inf, y = Inf,
                  label = paste0("R\u00b2 = ", round(R2, 3),
                                 ", p = ", round(`Pr(>F)`, 3))),
              hjust = 1.1, vjust = 1.1, size = 4, inherit.aes = FALSE))

ggsave("r_out_metabolites_feces/pca_feces_no14.png", device = "png", width = 6, height = 6, dpi = 300)


# PLS-DA plot metabolites #
set.seed(112)
plsda_fec <- mixOmics::plsda(met_fec_subset, metadata_fec$Group, ncomp = 2)


# Run Permutation Test for P-Value #
# Note: Using Balanced Error Rate (BER) to calculate the real and permuted performance
real_perf <- mixOmics::perf(plsda_fec, validation = "Mfold", folds = 5, nrepeat = 10, dist = "max.dist")
real_error <- real_perf$error.rate$BER["comp2", "max.dist"]

n_permutations <- 999 
perm_errors <- numeric(n_permutations)

for (i in 1:n_permutations) {
  Y_perm <- sample(metadata_fec$Group) 
  tmp_model <- mixOmics::plsda(met_fec_subset, Y_perm, ncomp = 2)
  tmp_perf <- tryCatch({
    mixOmics::perf(tmp_model, validation = "Mfold", folds = 5, nrepeat = 1, dist = "max.dist")
  }, error = function(e) NULL)
  if (!is.null(tmp_perf)) {
    available_comps <- rownames(tmp_perf$error.rate$BER)
    
    if ("Comp 2" %in% available_comps) {
      perm_errors[i] <- tmp_perf$error.rate$BER["Comp 2", "max.dist"]
    } else {
      perm_errors[i] <- tmp_perf$error.rate$BER[nrow(tmp_perf$error.rate$BER), "max.dist"]
    }
  } else {
    perm_errors[i] <- NA # Assign NA if the entire cross-validation failed
  }
}

# Empirical p-value: how often does random chance yield a lower/equal error rate?
p_value <- sum(perm_errors <= real_error) / n_permutations
p_label <- if (p_value == 0) paste0("p < ", 1/n_permutations) else paste0("p = ", round(p_value, 4))

# Build Dataframe for Plotting #
df_plsda_fec <- as.data.frame(plsda_fec$variates$X[, 1:2])
names(df_plsda_fec) <- c("Comp1", "Comp2")

comp1_ev_fec <- round(plsda_fec$prop_expl_var$X[1] * 100, 2)
comp2_ev_fec <- round(plsda_fec$prop_expl_var$X[2] * 100, 2)

# Cleaner row matching using metadata directly
df_plsda_fec$ID <- rownames(df_plsda_fec)
df_plsda_fec$Group <- metadata_fec$Group[match(df_plsda_fec$ID, metadata_fec$ID)] 
df_plsda_fec <- df_plsda_fec %>% arrange(Group)

# Generate ggplot with P-Value Subtitle #
(p_plsda_fec <- ggplot(df_plsda_fec, aes(x=Comp1, y=Comp2, color=Group)) +
    stat_ellipse(geom = "polygon", aes(fill = Group, color = Group), alpha = 0.3) +
    geom_point(size = 5) +
    ggtitle('PLS-DA serum metabolites') +
    # Appends the validation metrics clearly below the title
    labs(
      subtitle = paste0(p_label),
      x = str_c('Component 1 ', comp1_ev_fec, '%'), 
      y = str_c('Component 2 ', comp2_ev_fec, '%')
    ) +
    scale_color_manual(values = pal_nejm()(2)[c(2,1)]) +
    scale_fill_manual(values = pal_nejm()(2)[c(2,1)]) +
    theme_minimal() +
    theme_Publication() +
    theme(legend.title = element_blank()))


ggsave("r_out_metabolites_feces/plsda_noF14.pdf", width = 6, height = 6)

#----------------------------------------------------------------------------
# 3. PLS-DA VIP scores lollipop
#----------------------------------------------------------------------------

vip_fec <- mixOmics::vip(plsda_fec)
vip_df_fec <- as.data.frame(vip_fec) %>%
  rownames_to_column("metabolite") %>%
  dplyr::select(metabolite, VIP = comp1) %>%
  arrange(desc(VIP)) %>%
  slice_head(n = 20)

# Wilcoxon p-value per VIP metabolite (Water vs HA114), used for lollipop point size
wilcox_vip_fec <- map_dfr(vip_df_fec$metabolite, function(m) {
  df_m <- tibble(value = met_fec_subset[, m], Group = metadata_fec$Group)
  test <- wilcox.test(value ~ Group, data = df_m)
  tibble(metabolite = m, p_value = test$p.value)
})
vip_df_fec <- vip_df_fec %>%
  left_join(wilcox_vip_fec, by = "metabolite") %>%
  mutate(metabolite = factor(metabolite, levels = metabolite[order(VIP)]))

(vip_fec <- ggplot(vip_df_fec, aes(x = metabolite, y = VIP)) +
    geom_segment(aes(xend = metabolite, y = 0, yend = VIP), color = "grey60") +
    geom_point(aes(size = -log10(p_value)), color = pal_nejm()(6)[3]) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
    coord_flip() +
    ggtitle('PLS-DA VIP scores') +
    labs(x = NULL, y = "VIP score", size = "-log10(p)") +
    theme_Publication() +
    theme(legend.position = "right"))

ggsave("r_out_metabolites_feces/plsda_vip.pdf", vip_fec, width = 6, height = 6)

#----------------------------------------------------------------------------
# 4. Heatmap
#----------------------------------------------------------------------------
# Load data
met_fec_sub <- readRDS("r_out_metabolites_feces/metabolomics_feces.RDS") %>%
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
col_fun <- circlize::colorRamp2(c(-1, 0, 1), c(pal_nejm()(6)[6], "white", pal_nejm()(3)[3])) # color mapping for blocks heatmap
pvalue_col_fun = colorRamp2(c(0, 1, 3), c("lightgrey", "white", pal_nejm()(5)[5])) # color mapping for -log10(pvalue)

row_ha_samples <- rowAnnotation(
  Group = sample_info_fec_sub$Group,
  col = list(Group = c("Water-treated" = pal_nejm()(2)[2], "HA-114-treated" = pal_nejm()(2)[1])), 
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
                        column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
                        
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
                        column_names_gp = grid::gpar(fontsize = 10),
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

png("r_out_metabolites_feces/heatmap_noF14.png", width = 12, height = 6, units = "in", res = 300)
draw(pl1_fec_sub, annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub),
     padding = heatmap_padding, merge_legend = TRUE)
dev.off()

#----------------------------------------------------------------------------
# 4. Boxplots for significant metabolites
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
    scale_fill_manual(values = c("Water-treated" = pal_nejm()(2)[2], "HA-114-treated" = pal_nejm()(2)[1])) +
    labs(x = NULL, y = "log10(concentration)") +
    theme_Publication() +
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 11),
          legend.text = element_text(size = 11),
          legend.key.size = unit(0.6, "cm"), 
          strip.text = element_text(size=10),
          legend.title = element_blank()))

ggsave("r_out_metabolites_feces/boxplots_sig_metabolites_noF14.pdf", box_sig_fec_sub, width = 10, height = 12)

# Boxplots for metabolites of interest
int_met_fec <- c("Pantothenate_B5", "Nicotinate_B3", "Thiamine_B1")

int_box_df_fec_sub <- met_fec_sub %>%
  as.data.frame() %>%
  rownames_to_column("ID") %>%
  pivot_longer(-ID, names_to = "metabolite", values_to = "value") %>%
  filter(metabolite %in% int_met_fec) %>%
  left_join(sample_info_fec_sub, by = "ID") %>%
  mutate(Group = factor(Group, levels = c("Water-treated", "HA-114-treated")))

# One q-value label per facet, taken directly from wilcox_results_fec
int_pval_labels_fec_sub <- wilcox_results_fec_sub %>%
  filter(metabolite %in% int_met_fec) %>%
  mutate(label = paste0("p-value (adj) = ", format.pval(q_value, digits = 2, eps = 0.001)))

(int_box_sig_fec_sub <- ggplot(int_box_df_fec_sub, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.4) +
    geom_jitter(width = 0.2, alpha = 0.5, height = 0) +
    geom_text(data = int_pval_labels_fec_sub, aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1, vjust = 1.5, size = 3.5) +
    facet_wrap(~metabolite, scales = "free_y", ncol = 4 ,labeller = labeller(metabolite = label_wrap_gen(20))) +
    scale_fill_manual(values = c("Water-treated" = pal_nejm()(2)[2], "HA-114-treated" = pal_nejm()(2)[1])) +
    labs(x = NULL, y = "log10(concentration)") +
    theme_Publication() +
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 11),
          legend.text = element_text(size = 11),
          legend.key.size = unit(0.6, "cm"), 
          strip.text = element_text(size=9),
          legend.title = element_blank()))

ggsave("r_out_metabolites_feces/boxplots_other_met_noF14.pdf", int_box_sig_fec_sub, width = 12, height = 6)

#----------------------------------------------------------------------------
# 5. Correlation between microbiome and fecal metabolites // Excluding F14 (L54)
#----------------------------------------------------------------------------

## Get microbiome data // all taxa from wks 21 (Water) and 28 (HA114)
list <- c("L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32",
          "L49", "L50", "L51", "L52", "L53", "L54", "L55", "L56")
meta <- readRDS("r_out/meta_microbiome.RDS") %>%
  dplyr::select(ID, MouseID, Age_weeks, Group) %>%
  filter(ID %in% list)
dim(meta)

meta_x <- meta %>%
  filter(ID != "L54")

mb_raw_no_f14 <- readRDS("r_out/microbiome_filtered.RDS") %>%
  filter(rownames(.) != "L54")
pseudocounts_x <- mb_raw_no_f14 %>%
  summarise(across(where(is.numeric), ~ {
    positive_values <- .x[.x > 0]
    if (length(positive_values) == 0) NA_real_ else min(positive_values) / 2
  }))
bugs_x <- names(pseudocounts_x)[!is.na(unlist(pseudocounts_x[1, ]))]
mb_raw_x <- mb_raw_no_f14 %>%
  filter(rownames(.) %in% meta_x$ID)
mb_subset_x <- mb_raw_x %>%
  mutate(across(where(is.numeric), ~ log10(.x + pseudocounts_x[[cur_column()]])))

dim(mb_subset_x)
mb_subset_x$ID <- rownames(mb_subset_x)

## Get fecal metabolite data // excluding F14
mtblts_fec <- readRDS("r_out_metabolites_feces/metabolomics_feces.RDS") #already log10-transformed
rownames(mtblts_fec) <- list[match(rownames(mtblts_fec), paste0("F", seq_along(list)))] #match the IDs for the metabolites
mtblts_fec_x <- mtblts_fec %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "ID") %>%
  filter(ID != "L54")
head(mtblts_fec_x)
dim(mtblts_fec_x)
metabolites_fec_x <- setdiff(colnames(mtblts_fec_x), "ID")


# Merge the mb dataframe with the pathways dataframe
merged_fec_x <- mb_subset_x %>%
  right_join(mtblts_fec_x, by = "ID") %>%
  dplyr::select(-ID)

### Correlations and heatmap ###
# Calculate correlations and identify significant ones
correlations_fec_x <- correlate_bugs_metabolites(merged_fec_x, bugs_x, metabolites_fec_x) %>% 
  mutate(q.value = p.adjust(P.value, method = "fdr"))
sig_metabolites_fec_x <- correlations_fec_x %>% filter(q.value < 0.05) %>% pull(Metabolites) %>% unique()
# Keep only bugs with at least one strong (|r| > 0.5) and significant (q < 0.05) correlation
sig_bugs_fec_x <- correlations_fec_x %>% filter(q.value < 0.05, abs(Correlation) > 0.5) %>% pull(Bug) %>% unique()
correlations_filtered_fec_x <- correlations_fec_x %>% 
  filter(Metabolites %in% sig_metabolites_fec_x, Bug %in% sig_bugs_fec_x)

# Transform correlation data to matrix format - TRANSPOSED
corr_matrix_fec_x <- correlations_filtered_fec_x %>%
  dplyr::select(Bug, Metabolites, Correlation) %>%
  pivot_wider(names_from = Bug, values_from = Correlation) %>%
  column_to_rownames("Metabolites")

# Store q-values in a matrix format for cell annotation - TRANSPOSED
qval_matrix_fec_x <- correlations_filtered_fec_x %>%
  dplyr::select(Bug, Metabolites, q.value) %>%
  pivot_wider(names_from = Bug, values_from = q.value) %>%
  column_to_rownames("Metabolites")

# Flip orientation so bugs are rows and metabolites are columns
corr_matrix_fec_x <- t(corr_matrix_fec_x)
qval_matrix_fec_x <- t(qval_matrix_fec_x)

# Define color scheme
col_fun <- circlize::colorRamp2(c(-1, 0, 1), c(pal_nejm()(6)[6], "white", pal_nejm()(3)[3]))
wrapped_labels <- wrap_label(rownames(corr_matrix_fec_x), width = 100)

# Create the ComplexHeatmap with transposed matrix
heatmap_bugs_metabol_feces_x <- Heatmap(
  as.matrix(corr_matrix_fec_x),
  name = "Correlation",
  col = col_fun,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",  # Color for NA values
  layer_fun = function(j, i, x, y, width, height, fill) {   # Vectorized version of cell_fun for large heatmaps
    corr_v <- ComplexHeatmap::pindex(as.matrix(corr_matrix_fec_x), i, j)
    qval_v <- ComplexHeatmap::pindex(as.matrix(qval_matrix_fec_x), i, j)
    l1 <- !is.na(corr_v) & qval_v < 0.001
    l2 <- !is.na(corr_v) & qval_v >= 0.001 & qval_v < 0.01
    l3 <- !is.na(corr_v) & qval_v >= 0.01 & qval_v < 0.05
    if (any(l1)) grid.text("***", x[l1], y[l1], gp = gpar(fontsize = 11), vjust = 0.75)
    if (any(l2)) grid.text("**", x[l2], y[l2], gp = gpar(fontsize = 11), vjust = 0.75)
    if (any(l3)) grid.text("*", x[l3], y[l3], gp = gpar(fontsize = 11), vjust = 0.75)
  },
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_side = "left",
  row_dend_side = "right",
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 12),
  row_names_rot = 0,
  column_names_rot = 45,
  height = unit(nrow(corr_matrix_fec_x) * 3, "mm") # scale height to the (large) number of bug rows so cells stay visible
)
heatmap_bugs_metabol_feces_x

lgd_sig_metab = Legend(title = "q-value", pch = c("*","**","***","****"), type = "points", 
                       labels = c("<0.05", "<0.01", "<0.001", "<0.001"),
                       legend_gp = gpar(fontsize = 8))
heatmap_anno_fec_metab_x <- draw(heatmap_bugs_metabol_feces_x, annotation_legend_list = list(lgd_sig_metab))

heatmap_grob_fec_x <- grid.grabExpr(draw(
  heatmap_bugs_metabol_feces_x, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(2, 10, 10, 2), "mm"), # bottom, left, top, right padding
)
)
ggsave("r_out_metabolites_feces/correlation_microbes_metabolites_feces_noF14.pdf", plot = as_ggplot(heatmap_grob_fec_x),
       width = 15, height = nrow(corr_matrix_fec_x) * 0.15 + 10, limitsize = FALSE)

### Scatter plots for correlations of interest ###
plot_microbe_metabolite_fec_x <- function(bug_feature, metabolite_feature) {
  correlation_result <- correlations_fec_x %>%
    filter(Bug == bug_feature, Metabolites == metabolite_feature)
  plot_data <- mb_subset_x %>%
    dplyr::select(ID, all_of(bug_feature)) %>%
    inner_join(mtblts_fec_x %>% dplyr::select(ID, all_of(metabolite_feature)), by = "ID")
  
  ggplot(
    plot_data,
    aes(x = .data[[bug_feature]], y = .data[[metabolite_feature]])
  ) +
    geom_point(color = pal_nejm()(2)[2], size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "black") +
    annotate(
      "text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2,
      label = sprintf(
        "Spearman rho = %.2f\nFDR q = %.3g",
        correlation_result$Correlation,
        correlation_result$q.value
      )
    ) +
    labs(
      title = paste(bug_feature, str_replace_all(metabolite_feature, "_", " "), sep = " and "),
      x = "log10(relative abundance)",
      y = "log10(concentration)"
    ) +
    theme_Publication()
}

scatter_specs <- tribble(
  ~bug, ~metabolite, ~filename,
  "Faecalibacterium prausnitzii", "3-Hydroxybutyrate", "scatter_faecalibacterium_3_hydroxybutyrate_noF14.pdf",
  "Flintibacter sp. KGMB00164", "Kynurenate", "scatter_flintibacter_kynurenate_noF14.pdf",
  "Lawsonibacter asaccharolyticus", "Kynurenate", "scatter_lawsonibacter_kynurenate_noF14.pdf",
  "Lacticaseibacillus rhamnosus", "Thiamine_B1", "scatter_l_rhamnosus_thiamine_b1_noF14.pdf",
  "Enterococcus faecium", "Thiamine_B1", "scatter_enterococcus_thiamine_b1_noF14.pdf",
  "Dysosmobacter welbionis", "Kynurenate", "scatter_dysosmobacter_kynurenate_noF14.pdf",
  "Ruthenibacterium sp. TH_2024_36131", "3-Hydroxybutyrate", "scatter_ruthenibacterium_3_hydroxybutyrate_noF14.pdf",
  "Pseudoflavonifractor gallinarum", "Kynurenate", "scatter_pseudoflavonifractor_kynurenate_noF14.pdf",
  "Lacticaseibacillus rhamnosus", "Naringenin", "scatter_l_rhamnosus_naringenin_noF14.pdf",
  "Lacticaseibacillus rhamnosus", "N-Acetyl-alanine", "scatter_l_rhamnosus_NAA_noF14.pdf",
  "Lacticaseibacillus rhamnosus", "4-Acetamidobutyrate", "scatter_l_rhamnosus_4AB_noF14.pdf",
  "Enterocloster bolteae", "3-Hydroxybutyrate", "scatter_enterocloster_3_hydroxybutyrate_noF14.pdf"
)

scatter_plots <- purrr::pmap(scatter_specs, function(bug, metabolite, filename) {
  plot <- plot_microbe_metabolite_fec_x(bug, metabolite)
  print(plot)
  ggsave(
    file.path("r_out_metabolites_feces/scatter_plots_noF14", filename),
    plot,
    width = 6, height = 6
  )
  plot
})

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
