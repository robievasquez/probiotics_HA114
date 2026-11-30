## For Mouse-to-Mouse FMT 
## Beta diversity based on Bray-Curtis
## Data from QIIME 2 analysis

# Set seets
set.seed(1234)

# Load Packages
library(tidyverse)
library(vegan)
library(ggpubr)
library(ggsci)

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

# Load data from QIIME2
meta <- read_tsv("../data/metadata.tsv")
dat <- read_tsv("../data/diversity/beta_diversity/bray_curtis_distance_matrix.tsv")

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

# Helper: run PERMANOVA for a given grouping variable
run_permanova <- function(dist_mat, meta, group_var) {
  ids <- rownames(meta)
  sub <- subset_dist(dist_mat, meta, ids)
  permanova <- adonis2(as.formula(paste("sub$dist ~", group_var)), data = sub$meta, permutations = 999, add = "cailliez")
  list(r2 = permanova$R2[1], p_raw = permanova$`Pr(>F)`[1])
}

# Helper: run PCoA and produce a plot, given a (possibly FDR-adjusted) p-value
plot_pcoa <- function(dist_mat, meta, group_var, title, r2, p_val) {
  ids <- rownames(meta)
  sub <- subset_dist(dist_mat, meta, ids)
  
  pcoa <- cmdscale(sub$dist, k = 2, eig = TRUE, add = TRUE)
  var_explained <- round(100 * pcoa$eig / sum(pcoa$eig[pcoa$eig > 0]), 1)
  
  scores <- as.data.frame(pcoa$points) %>%
    rownames_to_column("ID") %>%
    rename(PCo1 = V1, PCo2 = V2) %>%
    left_join(rownames_to_column(sub$meta, "ID"), by = "ID")
  
  p <- ggplot(scores, aes(x = PCo1, y = PCo2, color = .data[[group_var]])) +
    geom_point(size = 3) +
    stat_ellipse(geom = "polygon", aes(color = .data[[group_var]], fill = .data[[group_var]]), type = "norm",
                 alpha = 0.1, linewidth = 1.0, level = 0.95)
  
  if (group_var == "Genotype") {
    p <- p +
      scale_color_manual(values = c("WT" = "#B3B3B3",
                                    "TDP43" = "#66C2A5")) +
      scale_fill_manual(values = c("WT" = "#B3B3B3",
                                   "TDP43" = "#66C2A5"), 
                        guide = "none")
  } else if (group_var == "Group") {
    p <- p +
      scale_color_manual(values = pal_nejm()(8)[c(1,2,3,4)]) +
      scale_fill_manual(values = pal_nejm()(8)[c(1,2,3,4)], guide = "none")
  } else {
    p <- p +
      scale_color_manual(values = pal_nejm()(2)) +
      scale_fill_manual(values = pal_nejm()(2), guide = "none")
  }
  
  p +
    theme_Publication() +
    labs(
      title = title,
      subtitle = paste0("PERMANOVA: p-adj = ", round(p_val, 3)),
      x = paste0("PCo1 (", var_explained[1], "%)"),
      y = paste0("PCo2 (", var_explained[2], "%)")
    )
}

# Subsets used for each comparison
meta_wt <- meta %>% filter(Genotype == "WT")
meta_tdp43 <- meta %>% filter(Genotype == "TDP43")
meta_grouped <- meta %>%
  mutate(Group = factor(paste(Genotype, Sex),
                        levels = c("WT Male", "WT Female", "TDP43 Male", "TDP43 Female")))

# Run PERMANOVA for all 4 comparisons, then FDR-correct the p-values together
pn_genotype <- run_permanova(dist_mat, meta, "Genotype")
pn_sex_wt <- run_permanova(dist_mat, meta_wt, "Sex")
pn_sex_tdp43 <- run_permanova(dist_mat, meta_tdp43, "Sex")
pn_grouped <- run_permanova(dist_mat, meta_grouped, "Group")

p_adj <- p.adjust(c(pn_genotype$p_raw, pn_sex_wt$p_raw, pn_sex_tdp43$p_raw, pn_grouped$p_raw), method = "fdr")

# Plot 1: Genotype (WT vs TDP43), all samples
p_genotype <- plot_pcoa(dist_mat, meta, "Genotype", "Beta diversity: WT vs TDP43 Donors", pn_genotype$r2, p_adj[1])
print(p_genotype)

# Plot 2: Sex difference within WT
p_sex_wt <- plot_pcoa(dist_mat, meta_wt, "Sex", "Beta diversity: WT Male vs WT Female Donors", pn_sex_wt$r2, p_adj[2])
print(p_sex_wt)

# Plot 3: Sex difference within TDP43
p_sex_tdp43 <- plot_pcoa(dist_mat, meta_tdp43, "Sex", "Beta diversity: TDP43 Male vs TDP43 Female Donors", pn_sex_tdp43$r2, p_adj[3])
print(p_sex_tdp43)

# Plot 4: Genotype and sex groups
p_grouped <- plot_pcoa(dist_mat, meta_grouped, "Group", "Beta diversity: Genotype and Sex", pn_grouped$r2, p_adj[4])
print(p_grouped)

# Plot 5: Combine Plots 1-3
p_bray_all <- ggarrange(p_genotype, p_sex_wt, p_sex_tdp43, p_grouped, nrow = 1)
print(p_bray_all)

# Save the plots
ggsave("../r_out/bray_pcoa_geno.tif", p_genotype, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("../r_out/bray_pcoa_wt_sex.tif", p_sex_wt, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("../r_out/bray_pcoa_tdp_sex.tif", p_sex_tdp43, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("../r_out/bray_pcoa_genotype_sex.tif", p_grouped, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("../r_out/bray_pcoa_all.png", p_bray_all, device = "png", units = "in", height = 7, width = 24, bg = "white", dpi = 300)

# ==============================================================================
# End
# ==============================================================================
