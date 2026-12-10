# Pathways (HUMAnN, CPM) - LinDA HA-114 vs water at weeks 5, 14, 21 - Figure 5H

# Libraries
library(tidyverse)
library(ggrepel)
library(MicrobiomeStat)
library(rio)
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

wx_volcano_path <- function(plot_df, title, xlab, col_vals, x_lim = NULL) {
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
      seed = 1234,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = col_vals, 
      limits = names(col_vals), 
      name = NULL, 
      drop = FALSE
    ) +
    scale_x_continuous(limits = x_lim) +
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication() +
    theme(axis.title = element_text(size = 12),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14)) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE))
}


#----------------------------------------------------------------------------
# 1. Clean pathway data
#----------------------------------------------------------------------------

pathw <- rio::import("data/pathway_abundance_cpm_unstratified.txt") %>%
  filter(`# Pathway` != "UNMAPPED" & `# Pathway` != "UNINTEGRATED") %>%
  select(`# Pathway`, contains("L")) %>%
  rename_with(~ str_remove(., "_Abundance"), 1:ncol(.))

# Pathway keys (e.g. "PWY-5100") and descriptions, used for plot labels
paths <- pathw$`# Pathway`
lib <- data.frame(paths,
                  keys = str_extract(paths, "[A-Z0-9-]+(?=:)"),
                  expl = trimws(str_extract(paths, "(?<=:).*")))
pathw <- pathw %>% mutate(`# Pathway` = str_extract(`# Pathway`, "[A-Z0-9-]+(?=:)"))
rownames(pathw) <- pathw$`# Pathway`
pathw$`# Pathway` <- NULL
pathdf <- as.data.frame(t(as.matrix(pathw)))
dim(pathdf) # 56 samples, 123 pathways

pathway_expl <- setNames(str_remove(lib$expl, "\\s*\\([^)]*\\)"), lib$keys)
pathway_expl_wrapped <- setNames(str_wrap(pathway_expl, width = 35), names(pathway_expl))

#----------------------------------------------------------------------------
# 2. Pathway differential abundance: LinDA per week
#----------------------------------------------------------------------------

df <- readRDS("r_out/meta_microbiome.RDS")
common_samples <- intersect(rownames(pathdf), df$ID)
rownames(df) <- df$ID

# Reference level so positive log2FC = higher in HA-114
df$Group <- relevel(factor(df$Group), ref = "Control")
metadata_subset <- df[common_samples, ] %>%
  filter(Age_weeks %in% c(5, 14, 21))
path_linda <- t(as.matrix(pathdf[rownames(metadata_subset), ]))  # pathways x samples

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

li_wk5_path  <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 5,  ], "~ Group", "GroupHA114")
li_wk14_path <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 14, ], "~ Group", "GroupHA114")
li_wk21_path <- run_linda(path_linda, metadata_subset[metadata_subset$Age_weeks == 21, ], "~ Group", "GroupHA114")

dir.create("r_out/pathway/linda", recursive = TRUE, showWarnings = FALSE)
list(wk5 = li_wk5_path, wk14 = li_wk14_path, wk21 = li_wk21_path) |>
  imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  mutate(pathway_name = unname(pathway_expl_wrapped[as.character(feature)])) |>
  write.csv("r_out/pathway/linda/linda_results.csv", row.names = FALSE)

# Volcano plots
pdf_li_wk5_path  <- make_wx_plotdf(li_wk5_path,  "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk14_path <- make_wx_plotdf(li_wk14_path, "Higher in HA-114-treated", "Higher in Water-treated")
pdf_li_wk21_path <- make_wx_plotdf(li_wk21_path, "Higher in HA-114-treated", "Higher in Water-treated")

# Same x-axis range in all three weeks
x_lim_path <- range(c(pdf_li_wk5_path$diff, pdf_li_wk14_path$diff, pdf_li_wk21_path$diff), na.rm = TRUE)
p_li_wk5_path  <- wx_volcano_path(pdf_li_wk5_path,  "Pathways: HA-114 vs Water (Week 5)",  "log2FC (HA-114 / Water)", grp_colors, x_lim_path)
p_li_wk14_path <- wx_volcano_path(pdf_li_wk14_path, "Pathways: HA-114 vs Water (Week 14)", "log2FC (HA-114 / Water)", grp_colors, x_lim_path)
p_li_wk21_path <- wx_volcano_path(pdf_li_wk21_path, "Pathways: HA-114 vs Water (Week 21)", "log2FC (HA-114 / Water)", grp_colors, x_lim_path)

p_li_wk5_14_21_path <- ggarrange(p_li_wk5_path, p_li_wk14_path, p_li_wk21_path, nrow = 3, align = "v", common.legend = TRUE, legend = "bottom")
ggsave(p_li_wk5_14_21_path, filename = "r_out/pathway/linda/linda_wk5_14_21_volcano.png", width = 5, height = 12, dpi = 300, device = "png", bg = "white")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
