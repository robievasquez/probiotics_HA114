## FMT donors (16S): differential abundance of ASVs (LinDA) - Figure 3E-F ##

# Load Packages
library(tidyverse)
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
  "Higher in TDP43"     = "#A6D854", "Higher in WT" = "#E78AC3",
  "Not significant"     = "grey70"
)

grp_colors_sex <- c(
  "Higher in Female"   = "#E5C494", "Higher in Male" = "#66C2A5",
  "Not significant"    = "grey70"
)

# Plot helpers
make_wx_plotdf <- function(wx_res, pos_label, neg_label) {
  wx_res |>
    mutate(
      taxon_label = taxonomy$taxon_label[match(as.character(feature), taxonomy$feature)],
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
    geom_point(alpha = 0.7, size = 3) +
    geom_text_repel(
      data = subset(plot_df, qval < 0.05),
      aes(label = taxon_label),
      color = "black",
      size = 3, 
      max.overlaps = 20,
      seed = 1234
    ) +
    scale_color_manual(values = col_vals, name = NULL) +
    labs(x = xlab, y = expression(-log[10]("p")), title = title) + 
    theme_Publication() +
    theme(legend.text = element_text(size = 14))
}


# ── Load and Preprocess Data ──────────────────────────────────────────────────
# Load ASV counts and metadata from the ampliseq phyloseq object
# (taxonomy assigned with the SILVA reference database)
ps <- readRDS("data/dada2_phyloseq_silva.rds")
mb_linda <- as(phyloseq::otu_table(ps), "matrix")
if (!phyloseq::taxa_are_rows(ps)) mb_linda <- t(mb_linda)

meta <- data.frame(phyloseq::sample_data(ps), check.names = FALSE)
meta <- meta[colnames(mb_linda), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(mb_linda)))

meta$Genotype[meta$Genotype == "TDP44"] <- "TDP43"
meta$Genotype <- relevel(factor(meta$Genotype), ref = "WT")
meta$Sex <- relevel(factor(meta$Sex), ref = "Male")

ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")

taxonomy <- as.data.frame(as(phyloseq::tax_table(ps), "matrix")) |>
  rownames_to_column("feature") |>
  dplyr::select(feature, all_of(ranks))

taxonomy$taxon <- "Unclassified"
taxonomy$taxon_rank <- NA_character_
for (rank in ranks) {
  assigned <- !is.na(taxonomy[[rank]]) & nzchar(trimws(taxonomy[[rank]]))
  taxonomy$taxon[assigned] <- taxonomy[[rank]][assigned]
  taxonomy$taxon_rank[assigned] <- rank
}
stopifnot(!anyDuplicated(taxonomy$feature),
          all(rownames(mb_linda) %in% taxonomy$feature))

# Number ASVs by sorted original ID, consistently across comparisons.
taxonomy$asv <- paste0("ASV", match(taxonomy$feature, sort(taxonomy$feature, method = "radix")))
# Show Genus/Family name when assigned; otherwise show only the ASV number
taxonomy$taxon_label <- ifelse(taxonomy$taxon_rank %in% c("Genus", "Family"),
                               taxonomy$taxon,
                               taxonomy$asv)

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

li_main    <- run_linda(mb_linda, meta,                              "~ Genotype", "GenotypeTDP43")
li_tdp_sex <- run_linda(mb_linda, meta[meta$Genotype == "TDP43", ],  "~ Sex",      "SexFemale")

# ── Save Combined Results ─────────────────────────────────────────────────────
dir.create("r_out/fmt_donor/linda", recursive = TRUE, showWarnings = FALSE)

list(genotype = li_main, tdp_sex = li_tdp_sex) |>
  imap(function(df, nm) rename_with(df, function(x) paste0(x, "_", nm), -feature)) |>
  purrr::reduce(full_join, by = "feature") |>
  left_join(taxonomy, by = "feature") |>
  write.csv("r_out/fmt_donor/linda/linda_results.csv", row.names = FALSE)

# ── Plot Generation Setup ─────────────────────────────────────────────────────

pdf_li_main  <- make_wx_plotdf(li_main,   "Higher in TDP43", "Higher in WT")
pdf_li_tdp_sex  <- make_wx_plotdf(li_tdp_sex,  "Higher in Female", "Higher in Male")

# Volcano plots
(p_li_main  <- wx_volcano(pdf_li_main,   "Genotype difference: TDP43 vs WT", "log2FC (TDP43 / WT)", grp_colors_geno))
(p_li_tdp_sex  <- wx_volcano(pdf_li_tdp_sex,  "Sex difference in TDP43", "log2FC (Female / Male)", grp_colors_sex))

ggsave(p_li_main,    filename = "r_out/fmt_donor/linda/linda_genotype_volcano_new_col.png", width = 8, height = 7, dpi = 300, device = "png")
ggsave(p_li_tdp_sex, filename = "r_out/fmt_donor/linda/linda_tdp_sex_volcano_new_col.png",  width = 8, height = 7, dpi = 300, device = "png")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
