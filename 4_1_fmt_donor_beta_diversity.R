## FMT donors (16S): beta diversity based on Bray-Curtis - Figure 3A-D ##

set.seed(1234)

# Load Packages
library(tidyverse)
library(vegan)
library(ggpubr)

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

out_dir <- "r_out/fmt_donor"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load data from QIIME2 (core metrics, rarefied to 15,350 reads)
meta <- read_tsv("data/data_2/metadata_16s.tsv")
dat <- read_tsv("data/data_2/diversity/beta_diversity/bray_curtis_distance_matrix.tsv")

# Clean data
dist_mat <- as.matrix(column_to_rownames(dat, var = names(dat)[1]))
meta <- meta %>%
  mutate(Genotype = ifelse(Genotype == "TDP44", "TDP43", Genotype)) %>%
  column_to_rownames("ID")
meta <- meta[rownames(dist_mat), ]
head(meta)

# Helper: subset a distance matrix + metadata to a set of sample IDs
subset_dist <- function(dist_mat, meta, ids) {
  d <- as.dist(dist_mat[ids, ids])
  m <- meta[ids, ]
  list(dist = d, meta = m)
}

# Helper: run PERMANOVA (9,999 permutations, seeded) for a given model formula;
# returns one row per model term
run_permanova <- function(dist_mat, meta, rhs, label) {
  ids <- rownames(meta)
  sub <- subset_dist(dist_mat, meta, ids)
  set.seed(1234)
  permanova <- adonis2(as.formula(paste("sub$dist ~", rhs)), data = sub$meta,
                       permutations = 9999, add = "cailliez", by = "terms")
  as.data.frame(permanova) |>
    rownames_to_column("term") |>
    filter(!term %in% c("Residual", "Total")) |>
    transmute(comparison = label, term, df = Df, R2, F, p = `Pr(>F)`)
}

# Helper: format a q-value for the plot subtitle (smallest possible p = 1e-4)
fmt_q <- function(q) ifelse(q < 0.001, "q < 0.001", paste0("q = ", round(q, 3)))

# Helper: run PCoA and produce a plot, given an FDR-adjusted p-value (q) and named colors
plot_pcoa <- function(dist_mat, meta, group_var, title, r2, q_val, palette) {
  ids <- rownames(meta)
  sub <- subset_dist(dist_mat, meta, ids)
  
  pcoa <- cmdscale(sub$dist, k = 2, eig = TRUE, add = TRUE)
  var_explained <- round(100 * pcoa$eig / sum(pcoa$eig[pcoa$eig > 0]), 1)
  
  scores <- as.data.frame(pcoa$points) %>%
    rownames_to_column("ID") %>%
    rename(PCo1 = V1, PCo2 = V2) %>%
    left_join(rownames_to_column(sub$meta, "ID"), by = "ID")
  
  ggplot(scores, aes(x = PCo1, y = PCo2, color = .data[[group_var]])) +
    geom_point(size = 3) +
    stat_ellipse(
      geom = "polygon",
      aes(color = .data[[group_var]], fill = .data[[group_var]]),
      type = "norm", alpha = 0.1, linewidth = 1.0, level = 0.95
    ) +
    scale_color_manual(values = palette) +
    scale_fill_manual(values = palette, guide = "none") +
    theme_Publication() +
    theme(legend.text = element_text(size = 14)) +
    labs(
      title = title,
      subtitle = paste0("R² = ", round(r2, 3), ", ", fmt_q(q_val)),
      x = paste0("PCo1 (", var_explained[1], "%)"),
      y = paste0("PCo2 (", var_explained[2], "%)")
    )
}

# Define custom named palettes for each comparison
pal_genotype <- c(
  "WT"    = "#E78AC3",
  "TDP43" = "#A6D854"
)

pal_sex_wt <- c(
  "Male"   = "#8DA0CB",
  "Female" = "#FC8D62"
)

pal_sex_tdp <- c(
  "Male"   = "#66C2A5",
  "Female" = "#E5C494"
)

pal_grouped <- c(
  "WT Male"      = "#8DA0CB",
  "WT Female"    = "#FC8D62",
  "TDP43 Male"   = "#66C2A5",
  "TDP43 Female" = "#E5C494")

# Subsets used for each comparison
meta_wt <- meta %>% filter(Genotype == "WT")
meta_tdp43 <- meta %>% filter(Genotype == "TDP43")
meta_grouped <- meta %>%
  mutate(Group = factor(paste(Genotype, Sex),
                        levels = c("WT Male", "WT Female", "TDP43 Male", "TDP43 Female")))

# Run PERMANOVA for the 4 plotted comparisons, then FDR-correct the p-values together
pn <- bind_rows(
  run_permanova(dist_mat, meta, "Genotype", "Genotype (all donors)"),
  run_permanova(dist_mat, meta_wt, "Sex", "Sex within WT"),
  run_permanova(dist_mat, meta_tdp43, "Sex", "Sex within TDP43"),
  run_permanova(dist_mat, meta_grouped, "Group", "Four groups (genotype and sex)")
) |>
  mutate(q = p.adjust(p, method = "fdr"))

# Two-way PERMANOVA with the Genotype x Sex interaction (sequential terms).
# Reported separately; not part of the FDR correction above.
pn_interaction <- run_permanova(dist_mat, meta, "Genotype * Sex", "Two-way: Genotype * Sex") |>
  mutate(q = NA_real_)

permanova_res <- bind_rows(pn, pn_interaction)
print(permanova_res)
write.csv(permanova_res, file.path(out_dir, "permanova_results.csv"), row.names = FALSE)

# Plot 1: Genotype (WT vs TDP43), all samples
p_genotype <- plot_pcoa(dist_mat, meta, "Genotype", "WT vs TDP43 Donors", pn$R2[1], pn$q[1], pal_genotype)
print(p_genotype)

# Plot 2: Sex difference within WT
p_sex_wt <- plot_pcoa(dist_mat, meta_wt, "Sex", "WT Male vs WT Female Donors", pn$R2[2], pn$q[2], pal_sex_wt)
print(p_sex_wt)

# Plot 3: Sex difference within TDP43
p_sex_tdp43 <- plot_pcoa(dist_mat, meta_tdp43, "Sex", "TDP43 Male vs TDP43 Female Donors", pn$R2[3], pn$q[3], pal_sex_tdp)
print(p_sex_tdp43)

# Plot 4: Genotype and sex groups (four-group PERMANOVA; interaction term added to the subtitle)
int_row <- filter(pn_interaction, term == "Genotype:Sex")
p_grouped <- plot_pcoa(dist_mat, meta_grouped, "Group", "Genotype and Sex", pn$R2[4], pn$q[4], pal_grouped)
p_grouped <- p_grouped +
  labs(subtitle = paste0("R² = ", round(pn$R2[4], 3), ", ", fmt_q(pn$q[4]),
                         "\nGenotype × Sex: R² = ", round(int_row$R2, 3),
                         ", p = ", signif(int_row$p, 2))) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE))
print(p_grouped)

# Plot 5: Combine Plots 1-4
p_bray_all <- ggarrange(p_genotype, p_sex_wt, p_sex_tdp43, p_grouped, nrow = 1, align = "hv")
print(p_bray_all)

# Save the plots
ggsave("r_out/fmt_donor/bray_pcoa_geno.tif", p_genotype, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/bray_pcoa_wt_sex.tif", p_sex_wt, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/bray_pcoa_tdp_sex.tif", p_sex_tdp43, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/bray_pcoa_genotype_sex.tif", p_grouped, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/bray_pcoa_all_new_col.png", p_bray_all, device = "png", units = "in", height = 7, width = 21, bg = "white", dpi = 300)

# ==============================================================================
# End
# ==============================================================================
