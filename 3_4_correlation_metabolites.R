## Correlations between microbes and metabolites (fecal / serum)
## Barbara Verhaar, barbara.verhaar@dkfz-heidelberg.de

## Libraries
## Load libraries
library(tidyverse)
library(ggsci)
library(ggpubr)
library(rio)
library(forcats)
library(ComplexHeatmap)
library(Cairo)
library(microbiome)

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

wrap_label <- function(label, width = 20) {
  # Insert \n every `width` characters at spaces if possible
  sapply(label, function(x) {
    if (is.na(x)) return(NA)
    paste(strwrap(x, width = width), collapse = "\n")
  })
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
# 1. Correlation between microbiome and fecal metabolites // Only week 28 data
#----------------------------------------------------------------------------

## Get microbiome data // all samples from wk 28 (HA114)
list <- c("L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32")
meta <- readRDS("r_out/meta_microbiome.RDS") %>%
  dplyr::select(ID, MouseID, Age_weeks, Group) %>%
  filter(ID %in% list)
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
rownames(mtblts_fec) <- list[match(rownames(mtblts_fec), paste0("F", seq_along(list)))] #match the IDs for the metabolites
head(mtblts_fec)
dim(mtblts_fec)
# Select metabolite columns: exclude placeholder columns (X\d+, ID, F_id)
metabolites_fec <- colnames(mtblts_fec)[!grepl("^X\\d+$|^ID$|^F_id$", colnames(mtblts_fec))]

# Merge the mb dataframe with the pathways dataframe
mtblts_fec$ID <- rownames(mtblts_fec)
merged_df <- mb_subset %>%
  right_join(mtblts_fec, by = "ID") %>%
  dplyr::select(-ID)

### Correlations and heatmap ###
# Calculate correlations and identify significant ones
correlations <- correlate_bugs_metabolites(merged_df, bugs, metabolites_fec) %>% 
  mutate(q.value = p.adjust(P.value, method = "fdr"))
sig_metabolites <- correlations %>% filter(q.value < 0.05) %>% pull(Metabolites) %>% unique()
# Keep only bugs with at least one strong (|r| > 0.5) and significant (q < 0.05) correlation
sig_bugs <- correlations %>% filter(q.value < 0.05, abs(Correlation) > 0.5) %>% pull(Bug) %>% unique()
correlations_filtered <- correlations %>% 
  filter(Metabolites %in% sig_metabolites, Bug %in% sig_bugs)

# Transform correlation data to matrix format
corr_matrix <- correlations_filtered %>%
  dplyr::select(Bug, Metabolites, Correlation) %>%
  pivot_wider(names_from = Bug, values_from = Correlation) %>%
  column_to_rownames("Metabolites")

# Store q-values in a matrix format for cell annotation
qval_matrix <- correlations_filtered %>%
  dplyr::select(Bug, Metabolites, q.value) %>%
  pivot_wider(names_from = Bug, values_from = q.value) %>%
  column_to_rownames("Metabolites")

# Define color scheme
col_fun_fec <- circlize::colorRamp2(c(-1, 0, 1), c("#8DA0CB", "white", "#FC8D62"))
wrapped_labels <- wrap_label(rownames(corr_matrix), width = 100)

# Create the ComplexHeatmap with transposed matrix
heatmap_bugs_metabol_feces <- Heatmap(
  as.matrix(corr_matrix),
  name = "Spearman \nCorrelation",
  col = col_fun_fec,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",  # Color for NA values
  layer_fun = function(j, i, x, y, width, height, fill) {   # Add significance stars
    corr_v <- ComplexHeatmap::pindex(as.matrix(corr_matrix), i, j)
    qval_v <- ComplexHeatmap::pindex(as.matrix(qval_matrix), i, j)
    l1 <- !is.na(corr_v) & qval_v < 0.001
    l2 <- !is.na(corr_v) & qval_v >= 0.001 & qval_v < 0.01
    l3 <- !is.na(corr_v) & qval_v >= 0.01 & qval_v < 0.05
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
  row_names_gp = gpar(fontsize = 11),
  column_names_gp = gpar(fontsize = 12),
  row_names_rot = 0,
  column_names_rot = 45,
  width = unit(ncol(corr_matrix) * 5, "mm"),
  height = unit(nrow(corr_matrix) * 7, "mm")
)

print(heatmap_bugs_metabol_feces)

lgd_sig_metab = Legend(title = "q-value", pch = c("*","**","***","****"), type = "points", 
                       labels = c("<0.05", "<0.01", "<0.001", "<0.001"),
                       legend_gp = gpar(fontsize = 8))
heatmap_anno_fec_metab <- draw(heatmap_bugs_metabol_feces, annotation_legend_list = list(lgd_sig_metab))

heatmap_grob <- grid.grabExpr(draw(
  heatmap_bugs_metabol_feces, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(5, 30, 10, 5), "mm"), # bottom, left, top, right padding
)
)
ggsave("r_out_metabolites_feces/correlation_microbes_metabolites_feces_w28.png", plot = as_ggplot(heatmap_grob),
       device = "png", dpi = 300,
       width = 17, height = 20, limitsize = FALSE, bg = "white")

#----------------------------------------------------------------------------
# Subsetting the heatmap
#----------------------------------------------------------------------------

pdf(NULL)
ht_drawn <- draw(heatmap_bugs_metabol_feces)
col_ord <- column_order(ht_drawn)
row_dend <- row_dend(ht_drawn)
dev.off()

# Get 15 right most and leftmost
n_cols <- length(col_ord)
if (n_cols > 40) {
  keep_cols <- c(col_ord[1:15], col_ord[(n_cols - 14):n_cols])
} else {
  keep_cols <- col_ord
}

# Subset BOTH matrices using those exact column indices (keep original row order so row_dend aligns)
corr_sub <- as.matrix(corr_matrix)[, keep_cols]
qval_sub <- as.matrix(qval_matrix)[, keep_cols]

# Draw the final heatmap with aligned asterisks and identical row/column ordering
heatmap_bugs_metabol_feces_subset <- Heatmap(
  corr_sub,
  name = "Spearman \nCorrelation",
  col = col_fun_fec,
  rect_gp = gpar(col = "white", lwd = 2),
  na_col = "grey95",
  layer_fun = function(j, i, x, y, width, height, fill) {
    corr_v <- ComplexHeatmap::pindex(corr_sub, i, j)
    qval_v <- ComplexHeatmap::pindex(qval_sub, i, j)
    l1 <- !is.na(corr_v) & qval_v < 0.001
    l2 <- !is.na(corr_v) & qval_v >= 0.001 & qval_v < 0.01
    l3 <- !is.na(corr_v) & qval_v >= 0.01 & qval_v < 0.05
    if (any(l1)) grid.text("***", x[l1], y[l1], gp = gpar(fontsize = 15), vjust = 0.75)
    if (any(l2)) grid.text("**", x[l2], y[l2], gp = gpar(fontsize = 15), vjust = 0.75)
    if (any(l3)) grid.text("*", x[l3], y[l3], gp = gpar(fontsize = 15), vjust = 0.75)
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
  width = unit(ncol(corr_sub) * 5, "mm"),
  height = unit(nrow(corr_sub) * 7, "mm")
)

print(heatmap_bugs_metabol_feces_subset)

heatmap_anno_fec_metab_sub <- draw(heatmap_bugs_metabol_feces_subset, annotation_legend_list = list(lgd_sig_metab))

heatmap_grob <- grid.grabExpr(draw(
  heatmap_bugs_metabol_feces_subset, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(0, 25, 0, 5), "mm"), # bottom, left, top, right padding
)
)
ggsave("r_out_metabolites_feces/correlation_microbes_metabolites_feces_w28_subset.png", plot = as_ggplot(heatmap_grob),
       device = "png", dpi = 300,
       width = 13, height = 17, limitsize = FALSE, bg = "white")

#----------------------------------------------------------------------------
# 2. Correlation between microbiome and serum metabolites // Only week 28 data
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
rownames(mtblts_ser) <- list[match(rownames(mtblts_ser), paste0("S", seq_along(list)))] #match the IDs for the metabolites
mtblts_ser <- mtblts_ser %>%
  filter(!rownames(.) == "L29")  # L29 outlier
head(mtblts_ser)
dim(mtblts_ser)
# Select metabolite columns: exclude placeholder columns (X\d+, ID, F_id)
metabolites_ser <- colnames(mtblts_ser)[!grepl("^X\\d+$|^ID$|^F_id$", colnames(mtblts_ser))]

# Merge the mb dataframe with the pathways dataframe
mtblts_ser$ID <- rownames(mtblts_ser)
merged_df_ser <- mb_subset_ser %>%
  right_join(mtblts_ser, by = "ID") %>%
  dplyr::select(-ID)

### Correlations and heatmap ###
# Calculate correlations and identify significant ones
correlations_ser <- correlate_bugs_metabolites(merged_df_ser, bugs_ser, metabolites_ser) %>% 
  mutate(q.value = p.adjust(P.value, method = "fdr"))
sig_metabolites_ser <- correlations_ser %>% filter(q.value < 0.05) %>% pull(Metabolites) %>% unique()
# Keep only bugs with at least one strong (|r| > 0.5) and significant (q < 0.05) correlation
# Using same threshold as fecal correlations for consistency
sig_bugs_ser <- correlations_ser %>% filter(q.value < 0.05, abs(Correlation) > 0.5) %>% pull(Bug) %>% unique()
correlations_ser_filtered <- correlations_ser %>% 
  filter(Metabolites %in% sig_metabolites_ser, Bug %in% sig_bugs_ser)

# Transform correlation data to matrix format
corr_matrix_ser <- correlations_ser_filtered %>%
  dplyr::select(Bug, Metabolites, Correlation) %>%
  pivot_wider(names_from = Bug, values_from = Correlation) %>%
  column_to_rownames("Metabolites")

# Store q-values in a matrix format for cell annotation
qval_matrix_ser <- correlations_ser_filtered %>%
  dplyr::select(Bug, Metabolites, q.value) %>%
  pivot_wider(names_from = Bug, values_from = q.value) %>%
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
    qval_v <- ComplexHeatmap::pindex(as.matrix(qval_matrix_ser), i, j)
    l1 <- !is.na(corr_v) & qval_v < 0.001
    l2 <- !is.na(corr_v) & qval_v >= 0.001 & qval_v < 0.01
    l3 <- !is.na(corr_v) & qval_v >= 0.01 & qval_v < 0.05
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
heatmap_bugs_metabol_ser

lgd_sig_metab = Legend(title = "q-value", pch = c("*","**","***","****"), type = "points", 
                       labels = c("<0.05", "<0.01", "<0.001", "<0.001"),
                       legend_gp = gpar(fontsize = 8))
heatmap_anno_ser_metab <- draw(heatmap_bugs_metabol_ser, annotation_legend_list = list(lgd_sig_metab))

heatmap_grob_ser <- grid.grabExpr(draw(
  heatmap_bugs_metabol_ser, 
  annotation_legend_list = list(lgd_sig_metab),
  padding = unit(c(2, 15, 5, 2), "mm"), # bottom, left, top, right padding
)
)
ggsave("r_out_metabolites_serum/correlation_microbes_metabolites_serum_w28.png", plot = as_ggplot(heatmap_grob_ser),
       device = "png", dpi = 300,
       width = 10, height = nrow(corr_matrix_ser) * 0.15 + 5, limitsize = FALSE, bg = "white")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------