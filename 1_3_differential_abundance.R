# Differential abundance of species (LinDA) - Supplementary Figs. 17 and 20

# Libraries
library(tidyverse)
library(ggrepel)
library(MicrobiomeStat)

theme_Publication <- function(base_size=14, base_family="sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.1), hjust = 0.5),
            text = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(1.0)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(),
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.2, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold")
    ))
  
}

# colors
grp_colors <- c(
  "Higher in Water-treated"   = "#E5C494", 
  "Higher in HA-114-treated" = "#E78AC3",
  "Not significant" = "grey70"
)

grp_colors_2 <- c(
  "Higher in Week 5"  = "#E5C494",
  "Higher in Week 14" = "#E78AC3",
  "Higher in Week 21" = "#E78AC3",
  "Higher in Week 28" = "#E78AC3",
  "Not significant"   = "grey70"
)


# Plot helpers
make_wx_plotdf <- function(wx_res, pos_label, neg_label, n_labels = 6) {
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
    # Volcano plots label only the n_labels significant species with the
    # lowest p-value in each direction
    group_by(direction) |>
    mutate(show_label = !is.na(qval) & qval < 0.05 &
             rank(ifelse(!is.na(qval) & qval < 0.05, pval, Inf), ties.method = "first") <= n_labels) |>
    ungroup()
}

wx_volcano <- function(plot_df, title, xlab, col_vals, x_lim = NULL) {
  ggplot(plot_df, aes(x = diff, y = -log10(pval), color = color_grp)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.7, size = 2) +
    geom_text_repel(
      data = subset(plot_df, show_label),
      aes(label = stringr::str_wrap(as.character(feature), width = 20)),
      colour = "black",
      size = 3,
      min.segment.length = 0,
      box.padding = 0.5,
      force = 3,
      max.iter = 50000,
      max.overlaps = Inf,
      seed = 1234
    ) +
    scale_color_manual(values = col_vals, name = NULL) +
    scale_x_continuous(limits = x_lim) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + # room for labels at the top
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication()
}

wx_barplot <- function(plot_df, title, xlab, col_vals, q_only = TRUE) {
  plot_df_sig <- if (q_only) filter(plot_df, sig == "q < 0.05") else filter(plot_df, sig != "ns")
  if (nrow(plot_df_sig) == 0) return(list(plot = NULL, n = 0))
  p <- ggplot(plot_df_sig, aes(x = diff, y = feature, fill = color_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_col() +
    scale_fill_manual(values = col_vals, name = NULL) +
    labs(x = xlab, y = NULL, title = title) +
    theme_Publication() +
    theme(axis.text = element_text(size = 12),
          legend.text = element_text(size = 14))
  list(plot = p, n = nrow(plot_df_sig))
}

#----------------------------------------------------------------------------
# Data
#----------------------------------------------------------------------------

mb_full <- readRDS("r_out/microbiome_run.RDS")
df <- readRDS("r_out/meta_microbiome.RDS")
rownames(df) <- df$ID
common_samples <- intersect(rownames(mb_full), df$ID)
mb_linda <- t(as.matrix(mb_full[common_samples, ]))  # taxa x samples

# ── LinDA Helper Function ─────────────────────────────────────────────────────
run_linda <- function(counts, col_data, formula, term) {
  cts  <- counts[, rownames(col_data), drop = FALSE]
  keep <- rowMeans(cts > 0) >= 0.1
  cts  <- cts[keep, ]
  
  res  <- MicrobiomeStat::linda(feature.dat      = cts,
                                meta.dat          = col_data,
                                formula           = formula,
                                feature.dat.type  = "proportion",
                                prev.filter       = 0.3,
                                mean.abund.filter = 0.001,
                                alpha             = 0.05,
                                verbose           = FALSE)
  
  res$output[[term]] |>
    rownames_to_column("feature") |>
    dplyr::select(feature, diff = log2FoldChange, pval = pvalue, qval = padj)
}

#----------------------------------------------------------------------------
# 1. Between groups: HA-114 vs water at weeks 5, 14, and 21 (Supplementary Fig. 17)
#----------------------------------------------------------------------------

# Reference level so positive log2FC = higher in HA-114
metadata_subset <- df[common_samples, ]
metadata_subset$Group <- relevel(factor(metadata_subset$Group), ref = "Control")

li_wk5 <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 5, ], "~ Group", "GroupHA114")
li_wk14 <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21 <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

dir.create("r_out/linda", recursive = TRUE, showWarnings = FALSE)
list(wk5 = li_wk5, wk14 = li_wk14, wk21 = li_wk21) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  write.csv("r_out/linda/linda_results.csv", row.names = FALSE)

pdf_li_wk5 <- make_wx_plotdf(li_wk5, "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk14 <- make_wx_plotdf(li_wk14, "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21 <- make_wx_plotdf(li_wk21, "Higher in HA-114-treated", "Higher in Water-treated")

# Barplots: q < 0.05 only (skipped when no hits)
bar_q_li_wk5 <- wx_barplot(pdf_li_wk5, "HA-114 vs Water (Week 5)", "log2FC (HA-114 / Water)", grp_colors)
bar_q_li_wk14 <- wx_barplot(pdf_li_wk14, "HA-114 vs Water (Week 14)", "log2FC (HA-114 / Water)", grp_colors)
bar_q_li_wk21 <- wx_barplot(pdf_li_wk21, "HA-114 vs Water (Week 21)", "log2FC (HA-114 / Water)", grp_colors)

if (bar_q_li_wk5$n > 0) ggsave(bar_q_li_wk5$plot, filename = "r_out/linda/linda_wk5_barplot_q05.png", width = 9, height = 0.3 * bar_q_li_wk5$n + 2, dpi = 600, device = "png", bg = "white", units = "in")
if (bar_q_li_wk14$n > 0) ggsave(bar_q_li_wk14$plot, filename = "r_out/linda/linda_wk14_barplot_q05.png", width = 9, height = 8, dpi = 600, device = "png", bg = "white", units = "in")
if (bar_q_li_wk21$n > 0) ggsave(bar_q_li_wk21$plot, filename = "r_out/linda/linda_wk21_barplot_q05.png", width = 9, height = 0.3 * bar_q_li_wk21$n + 2, dpi = 600, device = "png", bg = "white", units = "in")

#----------------------------------------------------------------------------
# 2. Within HA-114: weeks 14, 21 and 28 vs week 5 baseline (Supplementary Fig. 20)
#----------------------------------------------------------------------------

# Plot helper for this specific plot
make_wx_plotdf_2 <- function(wx_res, pos_label, neg_label, n_labels = 5) {
  preferred <- c("Lacticaseibacillus rhamnosus", "Akkermansia muciniphila", "Lactiplantibacillus plantarum", 
                 "Phocaeicola dorei", "Phocaeicola vulgatus", "Parabacteroides goldsteinii", "Parabacteroides distasonis", 
                 "Ligilactobacillus murinus", "Enterococcus faecium", "Bacteroides caecimuris", "Bacteroides faecium", 
                 "Bacteroides thetaiotaomicron", "Bacteroides xylanisolvens", "Bacteroides caccae", "Bacteroides ovatus", 
                 "Bacteroides finegoldii", "Bacteroides luhongzhouii", "Bacteroides faecis", "Bacteroides sp. DH3716P")
  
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

# Reference level so positive log2FC = higher at the later week
meta_ha114 <- df[common_samples, ]
meta_ha114 <- meta_ha114[meta_ha114$Group == "HA114", ]
meta_ha114$Age_weeks <- relevel(factor(meta_ha114$Age_weeks), ref = "5")

li_ha114_wk14 <- run_linda(mb_linda, meta_ha114, "~ Age_weeks", "Age_weeks14")
li_ha114_wk21 <- run_linda(mb_linda, meta_ha114, "~ Age_weeks", "Age_weeks21")
li_ha114_wk28 <- run_linda(mb_linda, meta_ha114, "~ Age_weeks", "Age_weeks28")

dir.create("r_out/linda_within", recursive = TRUE, showWarnings = FALSE)
list(ha114_wk14 = li_ha114_wk14, ha114_wk21 = li_ha114_wk21, ha114_wk28 = li_ha114_wk28) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  write.csv("r_out/linda_within/linda_results.csv", row.names = FALSE)

pdf_ha114_wk14 <- make_wx_plotdf_2(li_ha114_wk14, "Higher in Week 14", "Higher in Week 5")
pdf_ha114_wk21 <- make_wx_plotdf_2(li_ha114_wk21, "Higher in Week 21", "Higher in Week 5")
pdf_ha114_wk28 <- make_wx_plotdf_2(li_ha114_wk28, "Higher in Week 28", "Higher in Week 5")

# Same x-axis range in all three plots
x_lim_ha114 <- range(c(pdf_ha114_wk14$diff, pdf_ha114_wk21$diff, pdf_ha114_wk28$diff), na.rm = TRUE)
p_ha114_wk14 <- wx_volcano(pdf_ha114_wk14, "HA114-treated: Week 5 vs 14", "log2FC (Week 14 / 5)", grp_colors_2, x_lim_ha114)
p_ha114_wk21 <- wx_volcano(pdf_ha114_wk21, "HA114-treated: Week 5 vs 21", "log2FC (Week 21 / 5)", grp_colors_2, x_lim_ha114)
p_ha114_wk28 <- wx_volcano(pdf_ha114_wk28, "HA114-treated: Week 5 vs 28", "log2FC (Week 28 / 5)", grp_colors_2, x_lim_ha114)

ggsave(p_ha114_wk14, filename = "r_out/linda_within/linda_ha114_wk14_volcano.png", width = 7, height = 6, device = "png", bg = "white", dpi = 300)
ggsave(p_ha114_wk21, filename = "r_out/linda_within/linda_ha114_wk21_volcano.png", width = 7, height = 6, device = "png", bg = "white", dpi = 300)
ggsave(p_ha114_wk28, filename = "r_out/linda_within/linda_ha114_wk28_volcano.png", width = 7, height = 6, device = "png", bg = "white", dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
