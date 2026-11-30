# Test separate microbes – LinDA
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

# Libraries
library(tidyverse)
library(ggrepel)
library(MicrobiomeStat)
library(ggsci)
library(ggpubr)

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
      data = subset(plot_df, qval < 0.05 & (diff <= -0.5 | diff >= 0.5)),
      aes(label = stringr::str_wrap(as.character(feature), width = 20)),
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
    theme_Publication() +
    theme(axis.text = element_text(size = 12),
          legend.text = element_text(size = 14))
  list(plot = p, n = nrow(plot_df_sig))
}

# ── Load and Preprocess Data ──────────────────────────────────────────────────
mb_full <- readRDS("r_out/microbiome_run.RDS")%>%
  select(-'Homo sapiens')
df <- readRDS("r_out/meta_microbiome.RDS") %>%
  {
    if ("sample" %in% names(.)) rename(., ID = sample) else .
  }

common_samples <- intersect(rownames(mb_full), df$ID)
mb <- mb_full[common_samples, ]
rownames(df) <- df$ID

# Set reference level so positive log2FC = Higher in HA114
df$Group <- relevel(factor(df$Group), ref = "Control")

# Subset metadata to your three target time points
metadata_subset <- df[common_samples, ]

# Match microbiome data to the filtered subset
mb_subset <- mb_full[rownames(metadata_subset), ]
mb_linda <- t(as.matrix(mb_subset))  # taxa × samples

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

# Time-stratified models: HA114 vs Control 
li_wk14   <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21   <- run_linda(mb_linda, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

# ── Save Combined Results ─────────────────────────────────────────────────────
dir.create("r_out/linda", recursive = TRUE, showWarnings = FALSE)

list(wk14 = li_wk14, wk21 = li_wk21) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(left_join, by = "feature") |>
  write.csv("r_out/linda/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_wk14  <- make_wx_plotdf(li_wk14,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21  <- make_wx_plotdf(li_wk21,  "Higher in HA-114-treated", "Higher in Water-treated")

# Volcano plots
(p_li_wk14  <- wx_volcano(pdf_li_wk14,  "Water vs HA-114 (Week 14)",  "log2FC (HA-114 / Water)", grp_colors))
(p_li_wk21  <- wx_volcano(pdf_li_wk21,  "Water vs HA-114 (Week 21)",  "log2FC (HA-114 / Water)", grp_colors))

# Combine the plots
p_li_wk14_21 <- ggarrange(
  p_li_wk14, p_li_wk21,
  nrow = 1,
  widths = c(1, 1),
  align = "hv",
  common.legend = TRUE,
  legend = "bottom"
)
print(p_li_wk14_21)

# Save the Plots
ggsave(p_li_wk14, filename = "r_out/linda/linda_wk14_volcano.pdf", width = 5, height = 6)
ggsave(p_li_wk21, filename = "r_out/linda/linda_wk21_volcano.pdf", width = 5, height = 6)
ggsave(p_li_wk14_21, filename = "r_out/linda/linda_wk14_21_volcano.pdf", width = 14, height = 7)

# Barplots – q < 0.05 only (skipped when no hits)
(bar_q_li_wk14  <- wx_barplot(pdf_li_wk14,     "HA-114 vs Water (Week 14)", "log2FC (HA-114 / Water)",  grp_colors))
(bar_q_li_wk21  <- wx_barplot(pdf_li_wk21,  "HA-114 vs Water (Week 21)", "log2FC (HA-114 / Water",  grp_colors))

if (bar_q_li_wk14$n  > 0) ggsave(bar_q_li_wk14$plot,  filename = "r_out/linda/linda_wk14_barplot_q05.png", width = 9, height = 8, dpi = 600, device = "png", units = "in")
if (bar_q_li_wk21$n  > 0) ggsave(bar_q_li_wk21$plot,  filename = "r_out/linda/linda_wk21_barplot_q05.png", width = 9, height = 0.3 * bar_q_li_wk21$n + 2, dpi = 600, device = "png", units = "in")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------