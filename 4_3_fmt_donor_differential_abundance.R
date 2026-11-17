## For Mouse-to-Mouse FMT 
## Differential abundance
## Data from QIIME 2 analysis

# Load Packages
library(tidyverse)
library(ggpubr)
library(ggsci)
library(ggrepel)
library(MicrobiomeStat)

# Theme function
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

# Colors
grp_colors_geno <- c(
  "Higher in TDP43"     = pal_nejm()(6)[3], "Higher in WT" = pal_nejm()(6)[6],
  "Not significant"     = "grey70"
)

grp_colors_sex <- c(
  "Higher in Female"   = pal_nejm()(2)[1], "Higher in Male" = pal_nejm()(2)[2],
  "Not significant"    = "grey70"
)

# Plot helpers
make_wx_plotdf <- function(wx_res, pos_label, neg_label) {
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
    )
}

wx_volcano <- function(plot_df, title, xlab, col_vals) {
  ggplot(plot_df, aes(x = diff, y = -log10(pval), color = color_grp)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.7, size = 2) +
    geom_text_repel(
      data = subset(plot_df, qval < 0.05),
      aes(label = as.character(feature)),
      size = 3, 
      max.overlaps = 20
    ) +
    scale_color_manual(values = col_vals, name = NULL) +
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
    theme_Publication()
  list(plot = p, n = nrow(plot_df_sig))
}

# ── Load and Preprocess Data ──────────────────────────────────────────────────
# Load data from QIIME2
meta <- read_tsv("../data/metadata.tsv")
mb_full <- read_csv("../data/rel_abundance_tables/rel-table-8.csv") %>%
  column_to_rownames(var = "features")


common_samples <- intersect(colnames(mb_full), meta$ID)
meta <- as.data.frame(meta)  # Convert from tibble to data.frame
rownames(meta) <- meta$ID
meta <- meta[common_samples, ]

# Set reference level so positive log2FC = Higher in TDP43 or Female
meta$Genotype <- relevel(factor(meta$Genotype), ref = "WT")
meta$Sex <- relevel(factor(meta$Sex), ref = "Male")

# Match microbiome data to the filtered metadata
mb_subset <- mb_full[, common_samples]
mb_linda <- as.matrix(mb_subset)  # features × samples (required format for linda)
dim(mb_linda) # 408 features # 32 samples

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

# ── Run Comparisons ───────────────────────────────────────────────────────────

li_main    <- run_linda(mb_linda, meta,                              "~ Genotype", "GenotypeTDP43")
li_wt_sex  <- run_linda(mb_linda, meta[meta$Genotype == "WT", ],     "~ Sex",      "SexFemale")
li_tdp_sex <- run_linda(mb_linda, meta[meta$Genotype == "TDP43", ],  "~ Sex",      "SexFemale")

# ── Save Combined Results ─────────────────────────────────────────────────────
dir.create("../r_out/linda", recursive = TRUE, showWarnings = FALSE)

list(genotype = li_main, wt_sex = li_wt_sex, tdp_sex = li_tdp_sex) |>
  imap(function(df, nm) rename_with(df, function(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(left_join, by = "feature") |>
  write.csv("../r_out/linda/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_main  <- make_wx_plotdf(li_main,   "Higher in TDP43", "Higher in WT")
pdf_li_wt_sex   <- make_wx_plotdf(li_wt_sex,   "Higher in Female", "Higher in Male")
pdf_li_tdp_sex  <- make_wx_plotdf(li_tdp_sex,  "Higher in Female", "Higher in Male")

# Volcano plots
(p_li_main  <- wx_volcano(pdf_li_main,   "Genotype difference: TDP43 vs WT", "log2FC (TDP43 / WT)", grp_colors_geno))
(p_li_wt_sex   <- wx_volcano(pdf_li_wt_sex,   "Sex difference in WT", "log2FC (Female / Male)", grp_colors_sex))
(p_li_tdp_sex  <- wx_volcano(pdf_li_tdp_sex,  "Sex difference in TDP43", "log2FC (Female / Male)", grp_colors_sex))

ggsave(p_li_main,   filename = "../r_out/linda/linda_genotype_volcano.tif",  width = 7, height = 6, dpi = 300)
ggsave(p_li_wt_sex,   filename = "../r_out/linda/linda_wt_sex_volcano.tif",   width = 7, height = 6, dpi = 300)
ggsave(p_li_tdp_sex,  filename = "../r_out/linda/linda_tdp_sex_volcano.tif",  width = 7, height = 6, dpi = 300)

# Barplots – q < 0.05 only (skipped when no hits)
(bar_q_li_main  <- wx_barplot(pdf_li_main,    "TDP43 vs WT (q < 0.05)", "log2FC (TDP43 / WT)",  grp_colors_geno))
(bar_q_li_wt_sex   <- wx_barplot(pdf_li_wt_sex,    "Female vs Male (WT) (q < 0.05)", "log2FC (Female / Male)",  grp_colors_sex))
(bar_q_li_tdp_sex  <- wx_barplot(pdf_li_tdp_sex,   "Female vs Male (TDP43) (q < 0.05)", "log2FC (Female / Male)",  grp_colors_sex))

if (bar_q_li_main$n  > 0) ggsave(bar_q_li_main$plot,  filename = "../r_out/linda/linda_genotype_barplot_q05.pdf", width = 10, height = 0.25 * bar_q_li_main$n + 2)
if (bar_q_li_wt_sex$n   > 0) ggsave(bar_q_li_wt_sex$plot,   filename = "../r_out/linda/linda_wt_sex_barplot_q05.pdf",  width = 10, height = 0.25 * bar_q_li_wt_sex$n  + 2)
if (bar_q_li_tdp_sex$n  > 0) ggsave(bar_q_li_tdp_sex$plot,  filename = "../r_out/linda/linda_tdp_sex_barplot_q05.pdf", width = 10, height = 0.25 * bar_q_li_tdp_sex$n + 2)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------