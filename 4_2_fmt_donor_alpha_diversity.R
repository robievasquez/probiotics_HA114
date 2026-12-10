## FMT donors (16S): alpha diversity - Supplementary Fig. 8 ##

set.seed(1234) # reproducible jitter

# Load Packages
library(tidyverse)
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

# Load data from QIIME 2 (core metrics of the SILVA ampliseq run, rarefied to 15,427 reads)
sha <- read_tsv("data/qiime2_silva/diversity/alpha_diversity/shannon_vector/metadata.tsv") %>%
  slice(-1) %>% # drop the "#q2:types" row
  rename(ID = id) %>%
  mutate(
    shannon_entropy = as.numeric(shannon_entropy),
    Genotype = ifelse(Genotype == "TDP44", "TDP43", Genotype) # fix typo in source metadata (E24)
  )

# Subsets used for each comparison
sha_wt <- sha %>% filter(Genotype == "WT")
sha_tdp43 <- sha %>% filter(Genotype == "TDP43")

# Helper: run Wilcoxon rank-sum test for a given grouping variable
run_wilcox <- function(dat, group_var) {
  wilcox.test(as.formula(paste("shannon_entropy ~", group_var)), data = dat)$p.value
}

# Helper: produce a Shannon diversity boxplot for a given grouping variable
plot_shannon <- function(dat, group_var, title, p_val, palette) {
  ggplot(dat, aes(x = .data[[group_var]], y = shannon_entropy, 
                  color = .data[[group_var]], fill = .data[[group_var]])) +
    geom_boxplot(alpha = 0.1, outlier.shape = NA, linewidth = 1.0) +
    geom_jitter(width = 0.15, size = 2) +
    scale_color_manual(values = palette) +
    scale_fill_manual(values = palette, guide = "none") +
    theme_Publication() +
    labs(
      title = title,
      subtitle = paste0("q = ", round(p_val, 3)),
      x = group_var,
      y = "Shannon diversity"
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

# Run Wilcoxon tests for all 3 comparisons, then FDR-correct the p-values together
p_genotype_raw <- run_wilcox(sha, "Genotype")
p_sex_wt_raw <- run_wilcox(sha_wt, "Sex")
p_sex_tdp43_raw <- run_wilcox(sha_tdp43, "Sex")

p_adj <- p.adjust(c(p_genotype_raw, p_sex_wt_raw, p_sex_tdp43_raw), method = "fdr")

alpha_res <- tibble(
  comparison = c("Genotype (all donors)", "Sex within WT", "Sex within TDP43"),
  p = c(p_genotype_raw, p_sex_wt_raw, p_sex_tdp43_raw),
  q = p_adj
)
print(alpha_res)
write.csv(alpha_res, file.path(out_dir, "shannon_wilcoxon_results.csv"), row.names = FALSE)

# Plot 1: Genotype (WT vs TDP43), all samples
p_shannon_genotype <- plot_shannon(sha, "Genotype", "Shannon diversity (WT vs TDP43)", p_adj[1], pal_genotype)
print(p_shannon_genotype)

# Plot 2: Sex difference within WT
p_shannon_sex_wt <- plot_shannon(sha_wt, "Sex", "Shannon diversity (WT Male vs WT Female)", p_adj[2], pal_sex_wt)
print(p_shannon_sex_wt)

# Plot 3: Sex difference within TDP43
p_shannon_sex_tdp43 <- plot_shannon(sha_tdp43, "Sex", "Shannon diversity (TDP43 Male vs TDP43 Female)", p_adj[3], pal_sex_tdp)
print(p_shannon_sex_tdp43)

# Plot 4: Combine Plots (same panel order as Figure 3A-C: genotype, WT, TDP43)
p_shannon_all <- ggarrange(p_shannon_genotype, p_shannon_sex_wt, p_shannon_sex_tdp43,
                           nrow = 1)
print(p_shannon_all)

# Save the plots
ggsave("r_out/fmt_donor/shannon_boxplot_geno.tif", p_shannon_genotype, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/shannon_boxplot_wt_sex.tif", p_shannon_sex_wt, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/shannon_boxplot_tdp_sex.tif", p_shannon_sex_tdp43, device = "tiff", units = "in", height = 6, width = 7, bg = "white")
ggsave("r_out/fmt_donor/shannon_boxplot_all.png", p_shannon_all, device = "png", units = "in", height = 5, width = 15, bg = "white")

# ==============================================================================
# End
# ==============================================================================

