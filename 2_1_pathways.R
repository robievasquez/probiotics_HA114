# Pathways – LinDA
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

# Libraries
library(tidyverse)
library(ggrepel)
library(MicrobiomeStat)
library(ggsci)
library(rio)
library(forcats)
library(ComplexHeatmap)
library(Cairo)
library(microbiome)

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
  "Higher in HA-114-treated" = "#E78AC3",
  "Higher in Water-treated"   = "#E5C494",
  "Not significant" = "grey70"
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

wx_volcano_path <- function(plot_df, title, xlab, col_vals) {
  plot_df$color_grp <- factor(plot_df$color_grp, levels = names(col_vals))
  
  ggplot(plot_df, aes(x = diff, y = -log10(pval), color = color_grp)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.7, size = 3, show.legend = TRUE) +
    geom_text_repel(
      data = subset(plot_df, qval < 0.05),
      aes(label = unname(pathway_expl_wrapped[as.character(feature)])),
      colour = "black",
      size = 4, 
      max.overlaps = 20,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = col_vals, 
      limits = names(col_vals), 
      name = NULL, 
      drop = FALSE
    ) +
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication() +
    theme(axis.title = element_text(size = 12),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14)) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE))
}



wx_barplot_path <- function(plot_df, title, xlab, col_vals, q_only = TRUE) {
  plot_df_sig <- if (q_only) filter(plot_df, sig == "q < 0.05") else filter(plot_df, sig != "ns")
  if (nrow(plot_df_sig) == 0) return(list(plot = NULL, n = 0))
  p <- ggplot(plot_df_sig, aes(x = diff, y = feature, fill = color_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_col() +
    scale_fill_manual(values = col_vals, name = NULL) +
    scale_y_discrete(
      labels = \(x) unname(pathway_expl_wrapped[as.character(x)])
    ) +
    labs(x = xlab, y = NULL, title = title) +
    theme_Publication()
  list(plot = p, n = nrow(plot_df_sig))
}


#----------------------------------------------------------------------------
# 1. Clean pathway data
#----------------------------------------------------------------------------

# Tidy pathway table
pathw <- rio::import("pathway_abundance_cpm_unstratified.txt") %>% 
  filter(`# Pathway` != "UNMAPPED" & `# Pathway` != "UNINTEGRATED") %>%
  select(`# Pathway`, contains("L")) %>%
  rename_with(~ str_remove(., "_Abundance"), 1:ncol(.))

head(pathw)
names(pathw)
paths <- pathw$`# Pathway`
keys <- str_extract(paths, "[A-Z0-9-]+(?=:)")
expl <- trimws(str_extract(paths, "(?<=:).*"))
lib <- data.frame(paths, keys, expl)
pathw <- pathw %>% mutate(`# Pathway` = str_extract(`# Pathway`, "[A-Z0-9-]+(?=:)"))
rownames(pathw) <- pathw$`# Pathway`
pathw$`# Pathway` <- NULL
pathdf <- as.data.frame(t(as.matrix(pathw)))
dim(pathdf) #56 samples 123 pathways

# Filter
pathway_filter <- apply(pathdf, 2, function(x) sum(x > 5) >= (0.5 * nrow(pathdf)))
pw_filtered <- pathdf[, pathway_filter]

# Log transform filtered pathways
pw <- log10(pw_filtered + 1)

# Print dimensions
dim(pw) #56 samples 67 pathways
head(pw)

saveRDS(pw, "r_out/pathways.RDS")
write.csv(pw, "r_out/pathways.csv")
saveRDS(lib, "r_out/pathwaykeys.RDS")
write.csv(lib, "r_out/pathwaykeys.csv", row.names = FALSE)

#----------------------------------------------------------------------------
# 2. Pathway differential abundance: LinDA
#----------------------------------------------------------------------------

pathdf 
df <- readRDS("r_out/meta_microbiome.RDS") %>%
  {
    if ("sample" %in% names(.)) rename(., ID = sample) else .
  }

common_samples <- intersect(rownames(pathdf), df$ID)
pathdf_sel <- pathdf[common_samples, ]
rownames(df) <- df$ID

# Pathway key
pathway_expl <- setNames(str_remove(lib$expl, "\\s*\\([^)]*\\)"), lib$keys)
pathway_expl_wrapped <- setNames(str_wrap(pathway_expl, width = 35), names(pathway_expl))

# Set reference level so positive log2FC = Higher in HA114
df$Group <- relevel(factor(df$Group), ref = "Control")

# Subset metadata to your three target time points
metadata_subset <- df[common_samples, ] %>%
  filter(Age_weeks %in% c(5, 14, 21))

# Match microbiome data to the filtered subset
path_subset <- pathdf_sel[rownames(metadata_subset), ]
path_linda <- t(as.matrix(path_subset))  # taxa × samples


# ── LinDA Helper Function ─────────────────────────────────────────────────────
run_linda <- function(counts, col_data, formula, term) {
  cts  <- counts[, rownames(col_data), drop = FALSE]
  keep <- rowMeans(cts > 0) >= 0.1
  cts  <- cts[keep, ]
  
  res  <- MicrobiomeStat::linda(feature.dat      = cts,
                                meta.dat          = col_data,
                                formula           = formula,
                                feature.dat.type  = "count",
                                prev.filter       = 0.3,
                                mean.abund.filter = 0.001,
                                alpha             = 0.05,
                                verbose           = FALSE)
  
  res$output[[term]] |>
    rownames_to_column("feature") |>
    dplyr::select(feature, diff = log2FoldChange, pval = pvalue, qval = padj)
}

# ── Run Comparisons ───────────────────────────────────────────────────────────
# Main model: Group effect across all time points, adjusting for age
li_main_path   <- run_linda(path_linda, metadata_subset, "~ Group + Age_weeks", "GroupHA114")

# Time-stratified models: HA114 vs Control at each specific week
li_wk5_path    <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 5,  ], "~ Group", "GroupHA114")
li_wk14_path   <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21_path   <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

# ── Save Combined Results ─────────────────────────────────────────────────────
dir.create("r_out/pathway/linda", recursive = TRUE, showWarnings = FALSE)

list(main = li_main_path, wk5 = li_wk5_path, wk14 = li_wk14_path, wk21 = li_wk21_path) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(left_join, by = "feature") |>
  mutate(pathway_name = unname(pathway_expl_wrapped[as.character(feature)])) |>
  write.csv("r_out/cmprsn_btw_8_8/linda_path/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_main_path  <- make_wx_plotdf(li_main_path,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk5_path   <- make_wx_plotdf(li_wk5_path,   "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk14_path  <- make_wx_plotdf(li_wk14_path,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21_path  <- make_wx_plotdf(li_wk21_path,  "Higher in HA-114-treated", "Higher in Water-treated")

# Volcano plots
(p_li_main_path  <- wx_volcano_path(pdf_li_main_path,  "Pathways: HA-114 vs Water (All Weeks)", "log2FC (HA114 / Water)", grp_colors))
(p_li_wk5_path   <- wx_volcano_path(pdf_li_wk5_path,   "Pathways: HA-114 vs Water (Week 5)",  "log2FC (HA-114 / Water)", grp_colors))
(p_li_wk14_path  <- wx_volcano_path(pdf_li_wk14_path,  "Pathways: HA-114 vs Water (Week 14)",  "log2FC (HA-114 / Water)", grp_colors))
(p_li_wk21_path  <- wx_volcano_path(pdf_li_wk21_path,  "Pathways: HA-114 vs Water (Week 21)",  "log2FC (HA-114 / Water)", grp_colors))

ggsave(p_li_main_path,  filename = "r_out/pathway/linda/linda_main_volcano.pdf",  width = 7, height = 6)
ggsave(p_li_wk5_path,   filename = "r_out/pathway/linda/linda_wk5_volcano.pdf",   width = 7, height = 6)
ggsave(p_li_wk14_path,  filename = "r_out/pathway/linda/linda_wk14_volcano.pdf",  width = 7, height = 6)
ggsave(p_li_wk21_path,  filename = "r_out/pathway/linda/linda_wk21_volcano.pdf",  width = 7, height = 6)

# Combine plots
p_li_wk14_21_path <- ggarrange(p_li_wk5_path, p_li_wk14_path, p_li_wk21_path, nrow = 3, common.legend = TRUE, legend = "bottom")
print(p_li_wk14_21_path)
ggsave(p_li_wk14_21_path,  filename = "r_out/pathway/linda//linda_wk5_14_21_volcano_2.png",  width = 5, height = 12, dpi = 300, device = "png")

# Barplots – q < 0.05 only (skipped when no hits)
(bar_q_li_main_path  <- wx_barplot(pdf_li_main_path,     "Water-treated vs HA114-treated (All Weeks) (q < 0.05)", "log2FC (HA114 / Water)",  grp_colors))
(bar_q_li_wk5_path   <- wx_barplot(pdf_li_wk5_path,   "Water-treated vs HA114-treated at Day 0 (Age = 5 Weeks)", "log2FC (HA114 / Water)",  grp_colors))
(bar_q_li_wk14_path  <- wx_barplot(pdf_li_wk14_path,     "Water-treated vs HA114-treated at Day 63 (Age = 14 Weeks)", "log2FC (HA114 / Water)",  grp_colors))
(bar_q_li_wk21_path  <- wx_barplot(pdf_li_wk21_path,  "Water-treated vs HA114-treated at Day 112 (Age = 14 Weeks)", "log2FC (HA114 / Water",  grp_colors))

if (bar_q_li_main_path$n  > 0) ggsave(bar_q_li_main_path$plot,  filename = "r_out/cmprsn_btw_8_8/linda_path/linda_main_barplot_q05.pdf", width = 10, height = 0.25 * bar_q_li_main_path$n + 2)
if (bar_q_li_wk5_path$n   > 0) ggsave(bar_q_li_wk5_path$plot,   filename = "r_out/cmprsn_btw_8_8/linda_path/linda_wk5_barplot_q05.pdf",  width = 10, height = 0.25 * bar_q_li_wk5_path$n  + 2)
if (bar_q_li_wk14_path$n  > 0) ggsave(bar_q_li_wk14_path$plot,  filename = "r_out/cmprsn_btw_8_8/linda_path/linda_wk14_barplot_q05.pdf", width = 10, height = 0.25 * bar_q_li_wk14_path$n + 2)
if (bar_q_li_wk21_path$n  > 0) ggsave(bar_q_li_wk21_path$plot,  filename = "r_out/cmprsn_btw_8_8/linda_path/linda_wk21_barplot_q05.pdf", width = 10, height = 0.25 * bar_q_li_wk21_path$n + 2)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------