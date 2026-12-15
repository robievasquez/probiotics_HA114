# CAZyme analyses (Cayman, CPM) - Figure 5I, Supplementary Figs. 18-19, Supplementary Table 5

# Library
library(tidyverse)
library(ggsci)
library(ggpubr)
library(rio)
library(rstatix)
library(ggrepel)
library(vegan)
library(MicrobiomeStat)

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

dir.create("r_out/cazymes/linda", recursive = TRUE, showWarnings = FALSE)

# Data
cayman <- rio::import("data/families_cpm_table.tsv")
rownames(cayman) <- cayman$family
cayman$family <- NULL
cayman <- as.data.frame(t(as.matrix(cayman)))
cayman[is.na(cayman)] <- 0
cayman$sampleID <- rownames(cayman)
meta <- readRDS("r_out/meta_microbiome.RDS")

# Exclude CAZymes annotated from from HA114
# HA114 annotation data is available upon reasonable request from the authors
caz_ha <- rio::import("data/all_cayman_results.csv")
caz_ha_list <- caz_ha %>%
  pull(family) %>%
  unique()
length(caz_ha_list)
cayman <- cayman[, !names(cayman) %in% caz_ha_list, drop = FALSE]

#----------------------------------------------------------------------------
# 1. Beta diversity: CAZyme families (Supplementary Fig. 18)
#----------------------------------------------------------------------------

# Prepare numeric matrix
caz_mat <- cayman[, setdiff(names(cayman), "sampleID")]
caz_mat <- caz_mat[rownames(caz_mat) %in% meta$ID, ]
caz_mat <- log10(caz_mat + 1)

# Beta diversity: week 5, 14 & 21 only
week14_21_ids <- meta |>
  filter(Age_weeks %in% c(5,14,21)) |>
  pull(ID) |>
  intersect(rownames(caz_mat))

caz <- caz_mat[week14_21_ids, , drop = FALSE]
bray_caz <- vegan::vegdist(caz, method = 'bray')
set.seed(14)
pcoord_caz <- ape::pcoa(bray_caz, correction = "cailliez")
expl_variance_caz <- pcoord_caz$values$Rel_corr_eig * 100
dbray_caz <- pcoord_caz$vectors[, c('Axis.1', 'Axis.2')]
dbray_caz <- as.data.frame(dbray_caz)
dbray_caz$ID <- rownames(dbray_caz)
dbray_caz <- left_join(dbray_caz, meta |> filter(ID %in% week14_21_ids), by = 'ID')
set.seed(14)
res_caz <- dbray_caz |>
  group_split(Age_weeks) |>
  lapply(function(df_week) {
    week_ids <- df_week$ID
    bray_week <- as.dist(as.matrix(bray_caz)[week_ids, week_ids])
    ad <- adonis2(bray_week ~ Group, data = df_week)
    tibble(
      Age_weeks = unique(df_week$Age_weeks),
      R2 = ad$R2[1],
      pvalue = ad$`Pr(>F)`[1]
    )
  }) |>
  bind_rows()

  fac_lab <- as_labeller(c("5" = "Week 5", "14" = "Week 14", "21" = "Week 21"))

(pl_caz <- ggplot(data = dbray_caz, aes(Axis.1, Axis.2)) +
    geom_point(aes(color = Group), size = 3, alpha = 0.7) +
    xlab(paste0('PCo1 (', round(expl_variance_caz[1], digits = 1),'%)')) +
    ylab(paste0('PCo2 (', round(expl_variance_caz[2], digits = 1),'%)')) +
    facet_wrap(~Age_weeks, labeller=fac_lab) +
    scale_color_manual(values = c("Control" = "#E5C494",
                                  "HA114" = "#E78AC3"),
                       labels = c("Control" = "Water-treated", "HA114" = "HA-114-treated")) +
    scale_fill_manual(values = c("Control" = "#E5C494",
                                 "HA114" = "#E78AC3"), guide = "none") +
    theme_Publication() +
    labs(color = "", fill = "", title = "CAZymes: HA-114 vs Water") +
    stat_ellipse(geom = "polygon", aes(color = Group, fill = Group), type = "norm",
                 alpha = 0.1, linewidth = 1.0) +
    geom_text(
      data = res_caz,
      aes(x = -Inf, y = Inf,
          label = paste0("R\u00b2 = ", round(R2, 3), ", p = ", round(pvalue, 3))),
      hjust = -0.1,
      vjust = 1.1,
      size = 5,
      inherit.aes = FALSE
    ) +
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 12, face = "bold"),
          legend.text = element_text(size = 14),
          strip.text = element_text(size = 12),
          legend.position = "bottom"))

## Save the plot
ggsave("r_out/cazymes/bdiv_bray_5_14_21.png", plot = pl_caz,
       device = "png", bg = "white", height = 5, width = 10, units = "in", dpi = 300)

#----------------------------------------------------------------------------
# 2. CAZy family abundance differences: HA114 vs Control per week (LinDA; Figure 5I, Supplementary Table 5)
#----------------------------------------------------------------------------

# LinDA (Linear model for Differential Abundance) from MicrobiomeStat.
# log2FoldChange direction follows factor reference levels set below:
#   Group: ref = "Control" → positive log2FC = Higher in HA114

grp_colors <- c(
  "Higher in HA-114-treated" = "#E78AC3",
  "Higher in Water-treated"   = "#E5C494",
  "Not significant" = "grey70"
)

# Plot helpers
make_wx_plotdf <- function(wx_res, pos_label, neg_label, n_labels = 5) {
  preferred <- c("AA10", "GH5_37", "GH48", "GH106")

  wx_res |>
    mutate(
      qval = as.numeric(as.character(qval)),
      pval = as.numeric(as.character(pval)),
      direction = ifelse(diff > 0, pos_label, neg_label),
      color_grp = ifelse(qval < 0.05, direction, "Not significant"),
      sig       = case_when(
        qval < 0.05 ~ "q < 0.05",
        pval < 0.05 ~ "p < 0.05",
        TRUE        ~ "ns"
      ),
      sig       = factor(sig, levels = c("q < 0.05", "p < 0.05", "ns")),
      feature   = fct_reorder(as.character(feature), diff)
    ) |>
    # Label significant preferred families and the n_labels lowest-p significant families in each direction
    group_by(direction) |>
    mutate(show_label = !is.na(qval) & qval < 0.05 &
             (as.character(feature) %in% preferred |
                rank(ifelse(!is.na(qval) & qval < 0.05, pval, Inf), ties.method = "first") <= n_labels)) |>
    ungroup()
}

wx_volcano_caz <- function(plot_df, title, xlab, col_vals, x_lim = NULL) {
  ggplot(plot_df, aes(x = diff, y = -log10(pval), color = color_grp)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.7, size = 3) +
    geom_text_repel(
      data = subset(plot_df, show_label),
      aes(label = stringr::str_wrap(as.character(feature), width = 20)),
      colour = "black",
      size = 4, 
      max.overlaps = Inf,
      seed = 1234
    ) +
    scale_color_manual(values = col_vals, name = NULL) +
    scale_x_continuous(limits = x_lim) +
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication() +
    theme(axis.title = element_text(size = 12),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14)) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE))
}

# Metadata aligned to the CAZyme samples (cayman rows are already keyed by sampleID)
metadata_subset <- meta
rownames(metadata_subset) <- metadata_subset$ID
common_samples_linda <- intersect(cayman$sampleID, metadata_subset$ID)
metadata_subset <- metadata_subset[common_samples_linda, ]
metadata_subset$Group <- relevel(factor(metadata_subset$Group), ref = "Control")

# CAZyme families (rows) x samples (columns) matrix for LinDA
mb_linda <- t(as.matrix(cayman[common_samples_linda, setdiff(names(cayman), "sampleID")]))

# Helper: prevalence filter + LinDA linear model.
# term: the coefficient to extract (e.g. "GroupHA114").
run_linda <- function(counts, col_data, formula, term) {
  cts  <- counts[, rownames(col_data)]
  keep <- rowMeans(cts > 0) >= 0.1
  cts  <- cts[keep, ]
  res  <- MicrobiomeStat::linda(feature.dat      = cts,
                                meta.dat          = col_data,
                                formula           = formula,
                                feature.dat.type  = "proportion",
                                prev.filter       = 0.3,
                                mean.abund.filter = 0,
                                alpha             = 0.05,
                                p.adj.method      = "BH",
                                verbose           = TRUE)
  res$output[[term]] |>
    rownames_to_column("feature") |>
    dplyr::select(feature, diff = log2FoldChange, pval = pvalue, qval = padj)
}

# ── Run Comparisons: HA114 vs Control at each week ───────────────────────────
li_wk5_caz    <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 5,  ], "~ Group", "GroupHA114")
li_wk14_caz   <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21_caz   <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

# ── Save Combined Results ─────────────────────────────────────────────────────
list(wk5 = li_wk5_caz, wk14 = li_wk14_caz, wk21 = li_wk21_caz) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  write.csv("r_out/cazymes/linda/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_wk5_caz   <- make_wx_plotdf(li_wk5_caz,   "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk14_caz  <- make_wx_plotdf(li_wk14_caz,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21_caz  <- make_wx_plotdf(li_wk21_caz,  "Higher in HA-114-treated", "Higher in Water-treated")

# Volcano plots, with the same x-axis range in all three weeks
x_lim_caz <- range(c(pdf_li_wk5_caz$diff, pdf_li_wk14_caz$diff, pdf_li_wk21_caz$diff), na.rm = TRUE)
(p_li_wk5_caz   <- wx_volcano_caz(pdf_li_wk5_caz,   "CAZymes: HA-114 vs Water (Week 5)",   "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))
(p_li_wk14_caz  <- wx_volcano_caz(pdf_li_wk14_caz,  "CAZymes: HA-114 vs Water (Week 14)",  "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))
(p_li_wk21_caz  <- wx_volcano_caz(pdf_li_wk21_caz,  "CAZymes: HA-114 vs Water (Week 21)",  "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))

# Combine 5, 14 and 21
p_li_wk5_14_21_caz <- ggarrange(p_li_wk5_caz, p_li_wk14_caz, p_li_wk21_caz, nrow = 3, align = "v", common.legend = TRUE, legend = "bottom")
print(p_li_wk5_14_21_caz)
ggsave(p_li_wk5_14_21_caz,  filename = "r_out/cazymes/linda/linda_wk5_14_21_volcano.png",  width = 5, height = 12, dpi = 300, device = "png", bg = "white")

#----------------------------------------------------------------------------
# 3. Lineplots for GH106 (Supplementary Fig. 19)
#----------------------------------------------------------------------------

# CLR (centred log-ratio) transformation: log(x / geometric_mean(x)) per sample
clr_transform <- function(mat, pseudocount = 0.5) {
  mat <- as.matrix(mat) + pseudocount
  log_mat <- log(mat)
  sweep(log_mat, 1, rowMeans(log_mat), "-")
}
## Load and prepare data
cayman <- rio::import("data/families_cpm_table.tsv")
meta <- readRDS("r_out/meta_microbiome.RDS")
stat <- rio::import("data/sample_statistics.tsv")

rownames(cayman) <- cayman$family
cayman$family <- NULL
cayman[is.na(cayman)] <- 0
# No log transformation here: the CLR below is already a log-ratio transformation of the cpm
cayman <- as.data.frame(t(as.matrix(cayman)))
cayman$sampleID <- rownames(cayman)
cayman <- cayman[, !names(cayman) %in% caz_ha_list, drop = FALSE] # Filter HA-114-annotated CAZymes

# Filter out low-count samples (< 1M reads)
lowcountids <- meta$ID[meta$LowCount == TRUE]
message("Removing ", length(lowcountids), " low-count samples: ", paste(lowcountids, collapse = ", "))

# Join with metadata, filter low counts and exclude week 28 (HA-114 only)
gene_families <- setdiff(names(cayman), "sampleID")
df_tot <- cayman |>
  left_join(meta, by = c("sampleID" = "ID")) |>
  left_join(stat |> select(sample, passed_reads), by = c("sampleID" = "sample")) |>
  filter(!is.na(Group)) |>
  filter(!sampleID %in% lowcountids) |>
  filter(!Age_weeks == 28)

message(nrow(df_tot), " samples after filtering")

# Set reference levels
df_tot$Group <- relevel(factor(df_tot$Group), ref = "Control")

# Define timepoints
timepoints <- sort(unique(df_tot$Age_weeks))

# Precompute CLR-transformed matrix once (samples x gene_families)
clr_mat <- clr_transform(df_tot[, gene_families])
rownames(clr_mat) <- df_tot$sampleID

## --- Line plots over time for retained target families: LMM with Age as factor ---
# Age as a factor: no linearity assumption. Age_fac is coded with the earliest timepoint
df_tot$Age_fac <- factor(df_tot$Age_weeks)

# Difference-in-differences vs baseline (week 5): is the between-group difference at age X
# different from the between-group difference at baseline? Tested by refitting the model on
# just that pair of timepoints (baseline + age X) and reading off the group:age interaction
# coefficient directly - under this treatment coding, that coefficient *is* the DiD estimate.
# BH-adjusted across the non-baseline ages.
pairwise_contrast_vs_baseline <- function(data, response, group_var, baseline_age, ages, stratum = "All") {
  rows <- lapply(ages, function(age) {
    d2 <- data |> filter(Age_weeks %in% c(baseline_age, age))
    d2$Age_fac <- relevel(droplevels(factor(d2$Age_weeks)), ref = as.character(baseline_age))
    f <- as.formula(paste(response, "~", group_var, "* Age_fac + scale(passed_reads) + (1 | MouseID)"))
    m <- tryCatch(lmerTest::lmer(f, data = d2, REML = FALSE), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    coefs <- summary(m)$coefficients
    int_row <- grep(paste0("^", group_var, ".*:Age_fac"), rownames(coefs), value = TRUE)
    if (length(int_row) == 0) return(NULL)
    data.frame(Age_weeks = age,
               estimate = coefs[int_row[1], "Estimate"],
               p.value  = coefs[int_row[1], "Pr(>|t|)"])
  })
  df <- bind_rows(rows)
  df$q.value <- p.adjust(df$p.value, method = "fdr")
  df$grouping_variable <- group_var
  df$Genotype_stratum  <- stratum
  df$sig <- case_when(
    df$q.value < 0.001 ~ "***",
    df$q.value < 0.01  ~ "**",
    df$q.value < 0.05  ~ "*",
    TRUE ~ "ns"
  )
  df
}

line_plist_group <- list()
lmm_anova_results    <- list()
lmm_contrast_results <- list()
gene_families2 <- intersect(c("GH106"), gene_families)
stopifnot(length(gene_families2) > 0)

for (i in seq_along(gene_families2)) {
  gf <- gene_families2[i]
  df_tot$cazy_val <- clr_mat[df_tot$sampleID, gf]
  df_lmm <- df_tot |> filter(Age_weeks %in% timepoints)
  
  means_group <- df_lmm |>
    group_by(Group, Age_weeks) |>
    summarise(mean = mean(cazy_val, na.rm = TRUE),
              se = sd(cazy_val, na.rm = TRUE) /
                sqrt(sum(!is.na(cazy_val))), .groups = "drop")
  
  lmm_group <- tryCatch(
    lmerTest::lmer(cazy_val ~ Group * Age_fac + scale(passed_reads) + (1 | MouseID),
                   data = df_lmm, REML = FALSE),
    error = function(e) NULL
  )
  if (!is.null(lmm_group)) {
    anova_group <- anova(lmm_group)
    contr_group <- pairwise_contrast_vs_baseline(df_lmm, "cazy_val", "Group",
                                                 baseline_age = min(timepoints),
                                                 ages = setdiff(timepoints, min(timepoints)))
    y_fixed_group <- max(means_group$mean + means_group$se, na.rm = TRUE) + 0.15
    contr_group$y_pos <- y_fixed_group
    lmm_anova_results[[paste0(gf, "_group")]] <- data.frame(
      anova_group, term = rownames(anova_group), model = paste0(gf, "_group")
    )
    lmm_contrast_results[[paste0(gf, "_group")]] <- data.frame(
      contr_group, model = paste0(gf, "_group")
    )
  } else {
    contr_group <- NULL
  }
  
  pl_group <- ggplot(means_group, aes(x = Age_weeks, y = mean, group = Group, color = Group)) +
    geom_line() +
    geom_point(size = 1) +
    geom_jitter(data = df_lmm, aes(x = Age_weeks, y = cazy_val, color = Group),
                width = 0.2, alpha = 0.5, inherit.aes = FALSE) +
    scale_color_manual(labels = c("Control" = "Water-treated",
                                  "HA114" = "HA-114-treated"),
                       values = c("Control" = "#E5C494", 
                                  "HA114"   = "#E78AC3")) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3) +
    labs(title = gf, x = "Age (weeks)", y = "CLR(CPM)") +
    scale_x_continuous(breaks = timepoints) +
    theme_Publication() 
  if (!is.null(contr_group)) {
    pl_group <- pl_group +
      geom_text(data = contr_group |> filter(sig != "ns"), aes(x = Age_weeks, y = y_pos, label = sig),
                inherit.aes = FALSE, size = 6, vjust = 0)
  }
  line_plist_group[[length(line_plist_group) + 1]] <- pl_group
}

# LMM results (group x age contrasts vs week 5, BH-adjusted)
target_families <- paste(gene_families2, collapse = "_")
write.csv(bind_rows(lmm_contrast_results),
          file.path("r_out/cazymes", paste0(target_families, "_lmm_contrasts.csv")), row.names = FALSE)

total_plots <- length(line_plist_group)
required_rows <- ceiling(total_plots / 1) # assumes ncol = 2

line_plots_group <- ggarrange(plotlist = line_plist_group, 
                              ncol = 1, 
                              nrow = required_rows, # Dynamic row calculation
                              common.legend = TRUE, 
                              legend = "bottom")

line_plots_group <- annotate_figure(line_plots_group,
                                    top = text_grob("HA-114 vs Water", face = "bold", size = 14))
print(line_plots_group)

ggsave(file.path("r_out/cazymes", paste0(target_families, "_lineplots.png")),
       line_plots_group, width = 8, height = 6,
       device = "png", bg = "white", dpi = 300)

#----------------------------------------------------------------------------
# 4. Unfiltered CAZyme LinDA analysis (Supplementary Fig. 18)
#----------------------------------------------------------------------------

dir.create("r_out/cazymes/linda_unfiltered", recursive = TRUE, showWarnings = FALSE)

# Data
cayman_unf <- rio::import("data/families_cpm_table.tsv")
rownames(cayman_unf) <- cayman_unf$family
cayman_unf$family <- NULL
cayman_unf <- as.data.frame(t(as.matrix(cayman_unf)))
cayman_unf[is.na(cayman_unf)] <- 0
cayman_unf$sampleID <- rownames(cayman_unf)
meta <- readRDS("r_out/meta_microbiome.RDS")

# log2FoldChange direction follows factor reference levels set below:
#   Group: ref = "Control" → positive log2FC = Higher in HA114

grp_colors <- c(
  "Higher in HA-114-treated" = "#E78AC3",
  "Higher in Water-treated"   = "#E5C494",
  "Not significant" = "grey70"
)

# Plot helpers
make_wx_plotdf_2 <- function(wx_res, pos_label, neg_label, n_labels = 5) {
  preferred <- c("AA10", "GH13_29", "GH59", "GH126",
                 "PL12_1", "GH5_37", "GH30_9")
  
  wx_res |>
    mutate(
      qval = as.numeric(as.character(qval)),
      pval = as.numeric(as.character(pval)),
      direction = ifelse(diff > 0, pos_label, neg_label),
      color_grp = ifelse(qval < 0.05, direction, "Not significant"),
      sig       = case_when(
        qval < 0.05 ~ "q < 0.05",
        pval < 0.05 ~ "p < 0.05",
        TRUE        ~ "ns"
      ),
      sig       = factor(sig, levels = c("q < 0.05", "p < 0.05", "ns")),
      feature   = fct_reorder(as.character(feature), diff)
    ) |>
    group_by(direction) |>
    mutate(
      show_label = case_when(
        diff > 0 &
          sum(preferred %in% as.character(feature[!is.na(diff) & diff > 0])) > 1 ~
          as.character(feature) %in% preferred,
        TRUE ~
          !is.na(qval) & qval < 0.05 &
          rank(ifelse(!is.na(qval) & qval < 0.05, pval, Inf),
               ties.method = "first") <= n_labels
      )
    ) |>
    ungroup()
}


wx_volcano_caz <- function(plot_df, title, xlab, col_vals, x_lim = NULL) {
  ggplot(plot_df, aes(x = diff, y = -log10(pval), color = color_grp)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.7, size = 3) +
    geom_text_repel(
      data = subset(plot_df, show_label),
      aes(label = stringr::str_wrap(as.character(feature), width = 20)),
      colour = "black",
      size = 4, 
      max.overlaps = 20,
      seed = 1234
    ) +
    scale_color_manual(values = col_vals, name = NULL) +
    scale_x_continuous(limits = x_lim) +
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication() +
    theme(axis.title = element_text(size = 12),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14)) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE))
}

# Metadata aligned to the CAZyme samples (cayman rows are already keyed by sampleID)
metadata_subset <- meta
rownames(metadata_subset) <- metadata_subset$ID
common_samples_linda <- intersect(cayman_unf$sampleID, metadata_subset$ID)
metadata_subset <- metadata_subset[common_samples_linda, ]
metadata_subset$Group <- relevel(factor(metadata_subset$Group), ref = "Control")

# CAZyme families (rows) x samples (columns) matrix for LinDA
mb_linda_unf <- t(as.matrix(cayman_unf[common_samples_linda, setdiff(names(cayman_unf), "sampleID")]))

# Helper: prevalence filter + LinDA linear model.
# term: the coefficient to extract (e.g. "GroupHA114").
run_linda <- function(counts, col_data, formula, term) {
  cts  <- counts[, rownames(col_data)]
  keep <- rowMeans(cts > 0) >= 0.1
  cts  <- cts[keep, ]
  res  <- MicrobiomeStat::linda(feature.dat      = cts,
                                meta.dat          = col_data,
                                formula           = formula,
                                feature.dat.type  = "proportion",
                                prev.filter       = 0.3,
                                mean.abund.filter = 0,
                                alpha             = 0.05,
                                p.adj.method      = "BH",
                                verbose           = TRUE)
  res$output[[term]] |>
    rownames_to_column("feature") |>
    dplyr::select(feature, diff = log2FoldChange, pval = pvalue, qval = padj)
}

# ── Run Comparisons: HA114 vs Control at each week ───────────────────────────
li_wk5_caz_unf    <- run_linda(mb_linda_unf, metadata_subset[metadata_subset$Age_weeks == 5,  ], "~ Group", "GroupHA114")
li_wk14_caz_unf   <- run_linda(mb_linda_unf, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21_caz_unf   <- run_linda(mb_linda_unf, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

# ── Save Combined Results ─────────────────────────────────────────────────────
list(wk5 = li_wk5_caz_unf, wk14 = li_wk14_caz_unf, wk21 = li_wk21_caz_unf) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  write.csv("r_out/cazymes/linda_unfiltered/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_wk5_caz_unf   <- make_wx_plotdf_2(li_wk5_caz_unf,   "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk14_caz_unf  <- make_wx_plotdf_2(li_wk14_caz_unf,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21_caz_unf  <- make_wx_plotdf_2(li_wk21_caz_unf,  "Higher in HA-114-treated", "Higher in Water-treated")

# Volcano plots, with the same x-axis range in all three weeks
x_lim_caz <- range(c(pdf_li_wk5_caz_unf$diff, pdf_li_wk14_caz_unf$diff, pdf_li_wk21_caz_unf$diff), na.rm = TRUE)
(p_li_wk5_caz_unf   <- wx_volcano_caz(pdf_li_wk5_caz_unf,   "CAZymes: HA-114 vs Water (Week 5)",   "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))
(p_li_wk14_caz_unf  <- wx_volcano_caz(pdf_li_wk14_caz_unf,  "CAZymes: HA-114 vs Water (Week 14)",  "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))
(p_li_wk21_caz_unf  <- wx_volcano_caz(pdf_li_wk21_caz_unf,  "CAZymes: HA-114 vs Water (Week 21)",  "log2FC (HA-114 / Water)", grp_colors, x_lim_caz))

# Combine 5, 14 and 21
p_li_wk5_14_21_caz_unf <- ggarrange(p_li_wk5_caz_unf, p_li_wk14_caz_unf, p_li_wk21_caz_unf, nrow = 1, align = "h", common.legend = TRUE, legend = "bottom")
print(p_li_wk5_14_21_caz_unf)
ggsave(p_li_wk5_14_21_caz_unf,  filename = "r_out/cazymes/linda_unfiltered/linda_wk5_14_21_volcano.png",  width = 12, height = 5, dpi = 300, device = "png", bg = "white")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------