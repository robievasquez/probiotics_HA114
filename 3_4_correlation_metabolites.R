## Correlations between microbes and metabolites within HA-114 mice at week 28
## Figure 6E-F, Supplementary Fig. 23

## Load libraries
library(tidyverse)
library(ggpubr)
library(ComplexHeatmap)

# Plot theme
theme_Publication <- function(base_size=12, base_family="sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.0), hjust = 0.5),
            text = element_text(family = 'Helvetica'),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(0.9)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text.x = element_text(size = rel(0.9)),
            axis.text = element_text(), 
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.7, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold")
    ))
  
} 

# All n! orderings of 1..n, one per row
all_permutations <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  p <- all_permutations(n - 1)
  do.call(rbind, lapply(seq_len(n), function(i) cbind(i, ifelse(p >= i, p + 1L, p))))
}

# Spearman correlations between bugs and metabolites with exact two-sided
# permutation p-values. With n = 8 (feces) or 7 (serum) mice, the metabolite
# values are permuted over all n! orderings of the mice, so the p-value is exact,
# also with tied values. The smallest possible p-value is 1/n! x (number of
# orderings with the same |rho|), e.g. 5e-5 for n = 8. Bugs or metabolites that
# are constant in these mice are dropped. P-values are nominal (not adjusted).
correlate_bugs_metabolites <- function(merged_df, bugs, metabolites) {
  rank_z <- function(X) {
    X <- X[, apply(X, 2, function(v) length(unique(v)) > 1), drop = FALSE]
    scale(apply(X, 2, rank)) # Pearson correlation of ranks = Spearman's rho
  }
  B <- rank_z(as.matrix(merged_df[, bugs]))
  M <- rank_z(as.matrix(merged_df[, metabolites]))
  n <- nrow(B)
  r <- crossprod(B, M) / (n - 1)
  perms <- all_permutations(n)
  n_extreme <- matrix(0, ncol(B), ncol(M), dimnames = dimnames(r))
  for (k in seq_len(nrow(perms))) {
    r_perm <- crossprod(B, M[perms[k, ], , drop = FALSE]) / (n - 1)
    n_extreme <- n_extreme + (abs(r_perm) >= abs(r) - 1e-9)
  }
  p <- n_extreme / nrow(perms)
  r_df <- as.data.frame(as.table(r), responseName = "Correlation") %>%
    rename(Bug = Var1, Metabolites = Var2)
  p_df <- as.data.frame(as.table(p), responseName = "P.value") %>%
    rename(Bug = Var1, Metabolites = Var2)
  left_join(r_df, p_df, by = c("Bug", "Metabolites"))
}

p_cutoff <- 0.002 # nominal p-value used to select bugs and metabolites for the heatmaps


#----------------------------------------------------------------------------
# 1. Correlation between microbiome and fecal metabolites (Supplementary Fig. 23, Figure 6E)
#----------------------------------------------------------------------------

## Get microbiome data // all samples from wk 28 (HA114)
ha114_ids <- c("L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32") # same mice as F1-F8 / S1-S8
meta <- readRDS("r_out/meta_microbiome.RDS") %>%
  dplyr::select(ID, MouseID, Age_weeks, Group) %>%
  filter(ID %in% ha114_ids)
dim(meta)

mb_raw <- readRDS("r_out/microbiome_filtered.RDS") #only as rel abundance, not log10-transformed; low abundance removed
pseudocounts <- mb_raw %>%
  summarise(across(where(is.numeric), ~ min(.x[.x > 0], na.rm = TRUE) / 2))
mb <- mb_raw %>%
  mutate(across(where(is.numeric), ~ log10(.x + pseudocounts[[cur_column()]])))

mb_subset <- mb %>%
  filter(rownames(.) %in% meta$ID) # only samples that are in the metadata
dim(mb_subset)
bugs <- names(mb_subset)
mb_subset$ID <- rownames(mb_subset)

## Get fecal metabolite data // all samples from wk 28 (HA114)
mtblts_fec <- readRDS("r_out_metabolites_feces/metabolomics_feces.RDS") #already log10-transformed
mtblts_fec <- mtblts_fec %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "ID") %>%
  filter(!ID %in% c("F9", "F10", "F11", "F12", "F13", "F14", "F15", "F16")) %>%
  tibble::column_to_rownames(var = "ID")
rownames(mtblts_fec) <- ha114_ids[match(rownames(mtblts_fec), paste0("F", seq_along(ha114_ids)))] #match the IDs for the metabolites
head(mtblts_fec)
dim(mtblts_fec)
# Select metabolite columns: exclude placeholder columns (X\d+, ID, F_id)
metabolites_fec <- colnames(mtblts_fec)[!grepl("^X\\d+$|^ID$|^F_id$", colnames(mtblts_fec))]

# Merge the microbiome and metabolite data
mtblts_fec$ID <- rownames(mtblts_fec)
merged_df <- mb_subset %>%
  right_join(mtblts_fec, by = "ID") %>%
  dplyr::select(-ID)

### Correlations and heatmap ###
# Calculate correlations and identify significant ones
correlations <- correlate_bugs_metabolites(merged_df, bugs, metabolites_fec)
write.csv(correlations, "r_out_metabolites_feces/correlation_microbes_metabolites_feces_w28.csv", row.names = FALSE)
sig_metabolites <- correlations %>% filter(P.value < p_cutoff) %>% pull(Metabolites) %>% unique()
# Keep only bugs with at least one strong (|r| > 0.5) correlation with p < p_cutoff
sig_bugs <- correlations %>% filter(P.value < p_cutoff, abs(Correlation) > 0.5) %>% pull(Bug) %>% unique()
correlations_filtered <- correlations %>% 
  filter(Metabolites %in% sig_metabolites, Bug %in% sig_bugs)

# Transform correlation data to matrix format
corr_matrix <- correlations_filtered %>%
  dplyr::select(Bug, Metabolites, Correlation) %>%
  pivot_wider(names_from = Bug, values_from = Correlation) %>%
  column_to_rownames("Metabolites")

# Store p-values in a matrix format for cell annotation
pval_matrix <- correlations_filtered %>%
  dplyr::select(Bug, Metabolites, P.value) %>%
  pivot_wider(names_from = Bug, values_from = P.value) %>%
  column_to_rownames("Metabolites")

# Define color scheme
col_fun_fec <- circlize::colorRamp2(c(-1, 0, 1), c("#8DA0CB", "white", "#FC8D62"))

# Create the ComplexHeatmap with transposed matrix
heatmap_bugs_metabol_feces <- Heatmap(
  as.matrix(corr_matrix),
  name = "Spearman \nCorrelation",
  col = col_fun_fec,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",  # Color for NA values
  layer_fun = function(j, i, x, y, width, height, fill) {   # Add significance stars
    corr_v <- ComplexHeatmap::pindex(as.matrix(corr_matrix), i, j)
    pval_v <- ComplexHeatmap::pindex(as.matrix(pval_matrix), i, j)
    l1 <- !is.na(corr_v) & pval_v < 0.001
    l2 <- !is.na(corr_v) & pval_v >= 0.001 & pval_v < 0.01
    l3 <- !is.na(corr_v) & pval_v >= 0.01 & pval_v < 0.05
    if (any(l1)) grid.text("***", x[l1], y[l1], gp = gpar(fontsize = 10), vjust = 0.75)
    if (any(l2)) grid.text("**", x[l2], y[l2], gp = gpar(fontsize = 10), vjust = 0.75)
    if (any(l3)) grid.text("*", x[l3], y[l3], gp = gpar(fontsize = 10), vjust = 0.75)
  },
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_side = "left",
  row_dend_side = "right",
  row_names_gp = gpar(fontsize = 11),
  column_names_gp = gpar(fontsize = 12),
  row_names_rot = 0,
  column_names_rot = 45,
  width = unit(ncol(corr_matrix) * 7, "mm"),
  height = unit(nrow(corr_matrix) * 7, "mm")
)

lgd_sig_metab = Legend(title = "p-value", pch = c("*","**","***"), type = "points",
                       labels = c("<0.05", "<0.01", "<0.001"),
                       legend_gp = gpar(fontsize = 8))
heatmap_grob <- grid.grabExpr(draw(
  heatmap_bugs_metabol_feces, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(5, 30, 10, 5), "mm"), # bottom, left, top, right padding
  background = "transparent" 
)
)
ggsave("r_out_metabolites_feces/correlation_microbes_metabolites_feces_w28.png", plot = as_ggplot(heatmap_grob),
       device = "png", dpi = 300,
       width = ncol(corr_matrix) * 7 / 25.4 + 8, height = nrow(corr_matrix) * 7 / 25.4 + 5,
       limitsize = FALSE, bg = "transparent")

#----------------------------------------------------------------------------
# Subset of the fecal heatmap: 15 left- and rightmost microbes (Figure 6E)
#----------------------------------------------------------------------------

pdf(NULL)
ht_drawn <- draw(heatmap_bugs_metabol_feces)
col_ord <- column_order(ht_drawn)
row_dend <- row_dend(ht_drawn)
dev.off()

# Get 15 right most and leftmost
n_cols <- length(col_ord)
if (n_cols > 30) {
  keep_cols <- c(col_ord[1:15], col_ord[(n_cols - 14):n_cols])
} else {
  keep_cols <- col_ord
}

# Subset BOTH matrices using those exact column indices (keep original row order so row_dend aligns)
corr_sub <- as.matrix(corr_matrix)[, keep_cols]
pval_sub <- as.matrix(pval_matrix)[, keep_cols]

# Draw the final heatmap with aligned asterisks and identical row/column ordering
heatmap_bugs_metabol_feces_subset <- Heatmap(
  corr_sub,
  name = "Spearman \nCorrelation",
  col = col_fun_fec,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",
  layer_fun = function(j, i, x, y, width, height, fill) {
    corr_v <- ComplexHeatmap::pindex(corr_sub, i, j)
    pval_v <- ComplexHeatmap::pindex(pval_sub, i, j)
    l1 <- !is.na(corr_v) & pval_v < 0.001
    l2 <- !is.na(corr_v) & pval_v >= 0.001 & pval_v < 0.01
    l3 <- !is.na(corr_v) & pval_v >= 0.01 & pval_v < 0.05
    if (any(l1)) grid.text("***", x[l1], y[l1], gp = gpar(fontsize = 10), vjust = 0.75)
    if (any(l2)) grid.text("**", x[l2], y[l2], gp = gpar(fontsize = 10), vjust = 0.75)
    if (any(l3)) grid.text("*", x[l3], y[l3], gp = gpar(fontsize = 10), vjust = 0.75)
  },
  cluster_rows = row_dend,   # Exact row tree & order from your original heatmap
  cluster_columns = FALSE,   # Preserves the exact 20 left + 20 right order
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_side = "left",
  row_dend_side = "right",
  row_names_gp = gpar(fontsize = 12),
  column_names_gp = gpar(fontsize = 12),
  row_names_rot = 0,
  column_names_rot = 45,
  width = unit(ncol(corr_sub) * 7, "mm"),
  height = unit(nrow(corr_sub) * 7, "mm")
)

heatmap_grob <- grid.grabExpr(draw(
  heatmap_bugs_metabol_feces_subset, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(0, 25, 0, 5), "mm"), # bottom, left, top, right padding
  background = "transparent" 
)
)
ggsave("r_out_metabolites_feces/correlation_microbes_metabolites_feces_w28_subset.png", plot = as_ggplot(heatmap_grob),
       device = "png", dpi = 300,
       width = ncol(corr_sub) * 7 / 25.4 + 8, height = nrow(corr_sub) * 7 / 25.4 + 5,
       limitsize = FALSE, bg = "transparent")

#----------------------------------------------------------------------------
# 2. Correlation between microbiome and serum metabolites (Figure 6F)
#----------------------------------------------------------------------------

mb_raw <- readRDS("r_out/microbiome_filtered.RDS") #only as rel abundance, not log10-transformed; low abundance removed
pseudocounts <- mb_raw %>%
  summarise(across(where(is.numeric), ~ min(.x[.x > 0], na.rm = TRUE) / 2))
mb <- mb_raw %>%
  mutate(across(where(is.numeric), ~ log10(.x + pseudocounts[[cur_column()]])))

mb_subset_ser <- mb %>%
  filter(rownames(.) %in% meta$ID) %>% # only samples that are in the metadata
  filter(!rownames(.) == "L29")  # L29 outlier
dim(mb_subset_ser)
bugs_ser <- names(mb_subset_ser)
mb_subset_ser$ID <- rownames(mb_subset_ser)

## Get serum metabolite data // all
mtblts_ser <- readRDS("r_out_metabolites_serum/metabolomics_serum.RDS") #already log10-transformed
mtblts_ser <- mtblts_ser %>%
  tibble::rownames_to_column(var = "ID") %>%
  filter(! ID %in% c("S9", "S10", "S11", "S12", "S13", "S14", "S15", "S16")) %>%
  tibble::column_to_rownames(var = "ID")
rownames(mtblts_ser) <- ha114_ids[match(rownames(mtblts_ser), paste0("S", seq_along(ha114_ids)))] #match the IDs for the metabolites
mtblts_ser <- mtblts_ser %>%
  filter(!rownames(.) == "L29")  # L29 outlier
head(mtblts_ser)
dim(mtblts_ser)
# Select metabolite columns: exclude placeholder columns (X\d+, ID, F_id)
metabolites_ser <- colnames(mtblts_ser)[!grepl("^X\\d+$|^ID$|^F_id$", colnames(mtblts_ser))]

# Merge the microbiome and metabolite data
mtblts_ser$ID <- rownames(mtblts_ser)
merged_df_ser <- mb_subset_ser %>%
  right_join(mtblts_ser, by = "ID") %>%
  dplyr::select(-ID)

### Correlations and heatmap ###
# Calculate correlations and identify significant ones
correlations_ser <- correlate_bugs_metabolites(merged_df_ser, bugs_ser, metabolites_ser)
write.csv(correlations_ser, "r_out_metabolites_serum/correlation_microbes_metabolites_serum_w28.csv", row.names = FALSE)
sig_metabolites_ser <- correlations_ser %>% filter(P.value < p_cutoff) %>% pull(Metabolites) %>% unique()
# Keep only bugs with at least one strong (|r| > 0.5) correlation with p < p_cutoff
# (same thresholds as the fecal correlations)
sig_bugs_ser <- correlations_ser %>% filter(P.value < p_cutoff, abs(Correlation) > 0.5) %>% pull(Bug) %>% unique()
correlations_ser_filtered <- correlations_ser %>% 
  filter(Metabolites %in% sig_metabolites_ser, Bug %in% sig_bugs_ser)

# Transform correlation data to matrix format
corr_matrix_ser <- correlations_ser_filtered %>%
  dplyr::select(Bug, Metabolites, Correlation) %>%
  pivot_wider(names_from = Bug, values_from = Correlation) %>%
  column_to_rownames("Metabolites")

# Store p-values in a matrix format for cell annotation
pval_matrix_ser <- correlations_ser_filtered %>%
  dplyr::select(Bug, Metabolites, P.value) %>%
  pivot_wider(names_from = Bug, values_from = P.value) %>%
  column_to_rownames("Metabolites")

# Define color scheme
col_fun_ser <- circlize::colorRamp2(c(-1, 0, 1), c("#8DA0CB", "white", "#FC8D62"))

# Create the ComplexHeatmap with transposed matrix
heatmap_bugs_metabol_ser <- Heatmap(
  as.matrix(corr_matrix_ser),
  name = "Spearman \nCorrelation",
  col = col_fun_ser,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",  # Color for NA values
  layer_fun = function(j, i, x, y, width, height, fill) {   # Add significance stars
    corr_v <- ComplexHeatmap::pindex(as.matrix(corr_matrix_ser), i, j)
    pval_v <- ComplexHeatmap::pindex(as.matrix(pval_matrix_ser), i, j)
    l1 <- !is.na(corr_v) & pval_v < 0.001
    l2 <- !is.na(corr_v) & pval_v >= 0.001 & pval_v < 0.01
    l3 <- !is.na(corr_v) & pval_v >= 0.01 & pval_v < 0.05
    if (any(l1)) grid.text("***", x[l1], y[l1], gp = gpar(fontsize = 15), vjust = 0.75)
    if (any(l2)) grid.text("**", x[l2], y[l2], gp = gpar(fontsize = 15), vjust = 0.75)
    if (any(l3)) grid.text("*", x[l3], y[l3], gp = gpar(fontsize = 15), vjust = 0.75)
  },
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_side = "left",
  row_dend_side = "right",
  row_names_gp = gpar(fontsize = 12),
  column_names_gp = gpar(fontsize = 12),
  row_names_rot = 0,
  column_names_rot = 45,
  width = unit(ncol(corr_matrix_ser) * 8, "mm"),
  height = unit(nrow(corr_matrix_ser) * 12, "mm")
)
lgd_sig_metab = Legend(title = "p-value", pch = c("*","**","***"), type = "points",
                       labels = c("<0.05", "<0.01", "<0.001"),
                       legend_gp = gpar(fontsize = 8))
heatmap_grob_ser <- grid.grabExpr(draw(
  heatmap_bugs_metabol_ser, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(2, 15, 5, 2), "mm"), # bottom, left, top, right padding
  background = "transparent"
)
)
ggsave("r_out_metabolites_serum/correlation_microbes_metabolites_serum_w28.png", plot = as_ggplot(heatmap_grob_ser),
       device = "png", dpi = 300,
       width = 10, height = nrow(corr_matrix_ser) * 0.15 + 5, limitsize = FALSE, bg = "transparent")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------