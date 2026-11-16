# Clean metabolomics data HA-114 // SERUM data from CMRF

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


#----------------------------------------------------------------------------
# 1. Cleaning up the data
#----------------------------------------------------------------------------

## Open metadata
df_ser <- rio::import("../2_Data\ analysis/2_R/r_out_metabolites_serum/meta_metabolites_serum.xlsx") %>% 
  dplyr::select(SampleID, Group) %>%
  mutate(Group = case_when(str_detect(Group, "HA-114") ~ "HA-114-treated",
                           str_detect(Group, "Control") ~ "Water-treated",
                           .default = NA))
summary(df_ser$Group)
saveRDS(df_ser, "r_out_metabolites_serum/metadata.RDS")
df_ser <- readRDS("r_out_metabolites_serum/metadata.RDS")

# Open metabolomics data
met_ser <- rio::import("../2_Data\ analysis/2_R/r_out_metabolites_serum/data_metabolites_serum.xlsx") %>%
  mutate(compound = str_remove(compound, "-->.*"))

IDs <- colnames(met_ser)[2:ncol(met_ser)]
rownames(met_ser) <- met_ser$compound
met_ser$compound <- NULL
dim(met_ser) #137 compounds and 16 samples

# Normalize each sample by its median value before log10 transformation
met_ser <- met_ser %>%
  mutate(across(everything(), ~ as.numeric(.x) / median(as.numeric(.x), na.rm = TRUE)))

met_ser <- replace_zeros(met_ser)

met_ser <- apply(t(met_ser), 2, function(x) log10(as.numeric(x)))
met_ser <- met_ser %>%
  as.data.frame() %>%
  dplyr::select(-`Inosine`, -`MYO-INOSITOL-also-Cyclohexanehexol`, -`Folinate`)
rownames(met_ser) <- IDs
head(met_ser)
dim(met_ser) #135 compounds and 16 samples, NAs removed for Inosine and Myoinositol
any(sapply(met_ser, function(x) sum(is.na(x))))
sapply(met_ser, function(x) sd(x))
saveRDS(met_ser, "r_out_metabolites_serum/metabolomics_serum.RDS")

met_ser <- readRDS("r_out_metabolites_serum/metabolomics_serum.RDS")
df_ser %>%  filter(SampleID %in% rownames(met_ser))

#----------------------------------------------------------------------------
# 2. PCA and PLS-DA
#----------------------------------------------------------------------------
# Opening data files #
meta_ser <- readRDS("r_out_metabolites_serum/metadata.RDS") %>%
  rename(ID = SampleID) %>%
  mutate(Group = fct_rev(Group))
meta_ser %>% filter(!ID == "S5")

met_ser <- readRDS("r_out_metabolites_serum/metabolomics_serum.RDS")

# PCA plot metabolites #
met_ser_subset <- met_ser %>% 
  as.data.frame() %>%
  rownames_to_column(var = "ID") %>% 
  filter(!ID == "S5") %>% # EXCLUDING S5, outlier
  column_to_rownames(var = "ID")
dim(met_ser_subset)
met_ser_subset <- as.matrix(met_ser_subset)
set.seed(112)
pca_ser <- prcomp(met_ser_subset, center = TRUE, scale = TRUE)
df_ser <- as.data.frame(pca_ser$x[, 1:5])
summary(pca_ser)
pc1_ev_ser <- round(summary(pca_ser)$importance[2,1] * 100, 2)
pc2_ev_ser <- round(summary(pca_ser)$importance[2,2] * 100, 2)
head(df_ser)
df_ser$ID <- rownames(df_ser)
df_ser$Group <- meta_ser$Group[match(df_ser$ID, meta_ser$ID)]
df_ser$ID <- meta_ser$ID[match(df_ser$ID, meta_ser$ID)]
df_ser <- df_ser %>% arrange(Group)

# PERMANOVA (adonis) tests #
scaled_met_ser <- scale(met_ser_subset, center = TRUE, scale = TRUE)
dist_matrix_ser <- vegdist(scaled_met_ser, method = "euclidean")
metadata_ser <- meta_ser[match(rownames(met_ser_subset), meta_ser$ID), ]

# Test for Group
set.seed(112)
adonis_group_ser <- adonis2(dist_matrix_ser ~ Group, 
                                data = metadata_ser, 
                                permutations = 999, 
                                by = "term")
print(adonis_group_ser)

### Plot the PCA with adnois test
(pca_ser <- ggplot(df_ser, aes(x=PC1, y=PC2, color=Group)) +
    stat_ellipse(geom = "polygon", aes(fill = Group, color = Group),
                 alpha = 0.3) +
    geom_point(size = 5) +
    ggtitle('PCA serum metabolites') +
    scale_color_manual(values = pal_nejm()(2)[c(2,1)]) +
    scale_fill_manual(values = pal_nejm()(2)[c(2,1)]) +
    theme_minimal() +
    labs(x=str_c('PC1 ', pc1_ev_ser, '%'), y=str_c('PC2 ', pc2_ev_ser, '%')) +
    theme_Publication() +
    theme(legend.title = element_blank(),
          legend.position = "bottom") +
    geom_text(data = as.data.frame(adonis_group_ser)["Group", ],
              aes(x = Inf, y = Inf,
                  label = paste0("R\u00b2 = ", round(R2, 3),
                                 ", p = ", round(`Pr(>F)`, 3))),
              hjust = 1.1, vjust = 1.1, size = 4, inherit.aes = FALSE))

ggsave("r_out_metabolites_serum/pca_serum_noS5.png", width = 6, height = 6, device = "png", dpi = 300, units = "in")


# PLS-DA plot metabolites #
set.seed(112)
plsda_ser <- mixOmics::plsda(met_ser_subset, metadata_ser$Group, ncomp = 2)


# Run Permutation Test for P-Value #
# Note: Using Balanced Error Rate (BER) to calculate the real and permuted performance
real_perf <- mixOmics::perf(plsda_ser, validation = "Mfold", folds = 5, nrepeat = 10, dist = "max.dist")
real_error <- real_perf$error.rate$BER["comp2", "max.dist"]

n_permutations <- 999 
perm_errors <- numeric(n_permutations)

for (i in 1:n_permutations) {
  Y_perm <- sample(metadata_ser$Group) 
  tmp_model <- mixOmics::plsda(met_ser_subset, Y_perm, ncomp = 2)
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
df_plsda_ser <- as.data.frame(plsda_ser$variates$X[, 1:2])
names(df_plsda_ser) <- c("Comp1", "Comp2")

comp1_ev_ser <- round(plsda_ser$prop_expl_var$X[1] * 100, 2)
comp2_ev_ser <- round(plsda_ser$prop_expl_var$X[2] * 100, 2)

# Cleaner row matching using metadata directly
df_plsda_ser$ID <- rownames(df_plsda_ser)
df_plsda_ser$Group <- metadata_ser$Group[match(df_plsda_ser$ID, metadata_ser$ID)] 
df_plsda_ser <- df_plsda_ser %>% arrange(Group)

# Generate ggplot with P-Value Subtitle #
(p_plsda_ser <- ggplot(df_plsda_ser, aes(x=Comp1, y=Comp2, color=Group)) +
   stat_ellipse(geom = "polygon", aes(fill = Group, color = Group), alpha = 0.3) +
   geom_point(size = 5) +
   ggtitle('PLS-DA serum metabolites') +
   # Appends the validation metrics clearly below the title
   labs(
     subtitle = paste0(p_label),
     x = str_c('Component 1 ', comp1_ev_ser, '%'), 
     y = str_c('Component 2 ', comp2_ev_ser, '%')
   ) +
   scale_color_manual(values = pal_nejm()(2)[c(2,1)]) +
   scale_fill_manual(values = pal_nejm()(2)[c(2,1)]) +
   theme_minimal() +
   theme_Publication() +
   theme(legend.title = element_blank()))


ggsave("r_out_metabolites_serum/plsda_noS5.pdf", width = 6, height = 6)

#----------------------------------------------------------------------------
# 3. PLS-DA VIP scores lollipop
#----------------------------------------------------------------------------

vip_ser <- mixOmics::vip(plsda_ser)
vip_df_ser <- as.data.frame(vip_ser) %>%
  rownames_to_column("metabolite") %>%
  dplyr::select(metabolite, VIP = comp1) %>%
  arrange(desc(VIP)) %>%
  slice_head(n = 20)

# Wilcoxon p-value per VIP metabolite (Water vs HA114), used for lollipop point size
wilcox_vip_ser <- map_dfr(vip_df_ser$metabolite, function(m) {
  df_m <- tibble(value = met_ser_subset[, m], Group = metadata_ser$Group)
  test <- wilcox.test(value ~ Group, data = df_m)
  tibble(metabolite = m, p_value = test$p.value)
})
vip_df_ser <- vip_df_ser %>%
  left_join(wilcox_vip_ser, by = "metabolite") %>%
  mutate(metabolite = factor(metabolite, levels = metabolite[order(VIP)]))

(vip_ser <- ggplot(vip_df_ser, aes(x = metabolite, y = VIP)) +
    geom_segment(aes(xend = metabolite, y = 0, yend = VIP), color = "grey60") +
    geom_point(aes(size = -log10(p_value)), color = pal_nejm()(6)[3]) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
    coord_flip() +
    ggtitle('PLS-DA VIP scores') +
    labs(x = NULL, y = "VIP score", size = "-log10(p)") +
    theme_Publication() +
    theme(legend.position = "right"))

ggsave("r_out_metabolites_serum/plsda_vip.pdf", vip_ser, width = 6, height = 6)

#----------------------------------------------------------------------------
# 4. Heatmap
#----------------------------------------------------------------------------
# Load data
met_ser_sub <- readRDS("r_out_metabolites_serum/metabolomics_serum.RDS") %>% 
  rownames_to_column(var = "SampleID") %>% 
  filter(!SampleID == "S5") %>%
  column_to_rownames(var = "SampleID")
meta_ser_sub <- readRDS("r_out_metabolites_serum/metadata.RDS") %>%
  rename(ID = SampleID) %>%
  dplyr::filter(!ID == "S5")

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
write.csv(wilcox_results_ser_sub, "r_out_metabolites_serum/wilcoxon_metabolites_noS5.csv", row.names = FALSE)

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
col_fun <- circlize::colorRamp2(c(-1, 0, 1), c(pal_nejm()(6)[6], "white", pal_nejm()(3)[3])) # color mapping for blocks heatmap
pvalue_col_fun = colorRamp2(c(0, 1, 3), c("lightgrey", "white", pal_nejm()(5)[5])) # color mapping for -log10(pvalue)

row_ha_samples <- rowAnnotation(
  Group = sample_info_ser_sub$Group,
  col = list(Group = c("Water-treated" = pal_nejm()(2)[2], "HA-114-treated" = pal_nejm()(2)[1])), 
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
pl1_ser_anno_sub <- draw(pl1_ser_sub, annotation_legend_list = list(lgd_pvalue_sub, lgd_sig_sub))

# Extra left padding avoids clipping the longest row (metabolite) label
# merge_legend stacks the heatmap and annotation legends into a single column
pl1_ser_anno_sub <- draw(pl1_ser_anno_sub, padding = unit(c(17, 2, 2, 2), "mm"), merge_legend = TRUE)

png("r_out_metabolites_serum/heatmap_noS5.png", width = 10, height = 6, units = "in", res = 300)
pl1_ser_anno_sub
dev.off()

#----------------------------------------------------------------------------
# 4. Boxplots for significant metabolites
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
    scale_fill_manual(values = c("Water-treated" = pal_nejm()(2)[2], "HA-114-treated" = pal_nejm()(2)[1])) +
    labs(x = NULL, y = "log10(concentration)") +
    theme_Publication() +
    theme(axis.text.x = element_blank(),
          axis.title.y = element_text(size = 11),
          legend.text = element_text(size = 11),
          legend.key.size = unit(0.6, "cm"), 
          strip.text = element_text(size=10),
          legend.title = element_blank(),
          legend.position = "bottom"))

ggsave("r_out_metabolites_serum/boxplots_sig_metabolites_noS5.pdf", box_sig_ser_sub, width = 12, height = 6)

# Boxplots for metabolites of interest
int_met_ser <- c("Pantothenate_B5", "Nicotinate_B3", "Thiamine_B1")

int_box_df_ser_sub <- met_ser_sub %>%
  as.data.frame() %>%
  rownames_to_column("ID") %>%
  pivot_longer(-ID, names_to = "metabolite", values_to = "value") %>%
  filter(metabolite %in% int_met_ser) %>%
  left_join(sample_info_ser_sub, by = "ID") %>%
  mutate(Group = factor(Group, levels = c("Water-treated", "HA-114-treated")))

# One q-value label per facet, taken directly from wilcox_results_ser
int_pval_labels_ser_sub <- wilcox_results_ser_sub %>%
  filter(metabolite %in% int_met_ser) %>%
  mutate(label = paste0("p-value (adj) = ", format.pval(q_value, digits = 2, eps = 0.001)))

(int_box_sig_ser_sub <- ggplot(int_box_df_ser_sub, aes(x = Group, y = value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, width = 0.4) +
    geom_jitter(width = 0.2, alpha = 0.5, height = 0) +
    geom_text(data = int_pval_labels_ser_sub, aes(x = Inf, y = Inf, label = label),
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

ggsave("r_out_metabolites_serum/boxplots_other_met_noS5.pdf", int_box_sig_ser_sub, width = 12, height = 6)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
