# Review check: metabolomics results with and without the excluded outliers
# (relates to Figure 6A-D, Supplementary Figs. 21-22)
# - PERMANOVA (Euclidean on scaled data, as in 3_1/3_2) with and without F14 / S5
# - Wilcoxon + BH with and without the outlier, with the direction of each difference
# - PCA of all 16 samples (as Figure 6A/C) with the excluded sample labelled
# Requires the outputs of 3_1_metabolites_feces.R and 3_2_metabolites_serum.R.
# Note: HA-114 samples are week 28 and water samples week 21 (age confounded with group).

## Libraries
library(tidyverse)
library(vegan)
library(ggrepel)

theme_Publication <- function(base_size=16, base_family="sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(0.8), hjust = 0.5),
            #family = 'Helvetica'
            text = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(0.8)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(), 
            axis.line.x = element_line(colour="black"),
            axis.line.y = element_line(colour="black"),
            axis.ticks.x = element_line(),
            axis.ticks.y = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "right",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.2, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(5,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold"),
            plot.caption = element_text(face = "italic", size=rel(0.6))
    ))
} 

# Replace non-detect zeros (post median-normalization) with a single dataset-wide floor:
# 1/20 of the smallest positive normalized value, matching MetaboAnalyst's missing value estimation
replace_zeros <- function(df) {
  m <- as.matrix(df)
  floor_val <- min(m[m > 0], na.rm = TRUE) / 20
  m[m == 0] <- floor_val
  out <- as.data.frame(m)
  colnames(out) <- colnames(df)
  rownames(out) <- rownames(df)
  out
}

out_dir <- "r_out/review"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

check_fluid <- function(fluid, outlier) {
  m <- as.matrix(readRDS(sprintf("r_out_metabolites_%s/metabolomics_%s.RDS", fluid, fluid)))
  md <- readRDS(sprintf("r_out_metabolites_%s/metadata.RDS", fluid))
  grp <- md$Group[match(rownames(m), md$SampleID)]

  map(c(excluded = TRUE, included = FALSE), function(excl) {
    keep <- if (excl) rownames(m) != outlier else rep(TRUE, nrow(m))
    x <- m[keep, ]
    g <- grp[keep]

    set.seed(112)
    pn <- adonis2(dist(scale(x)) ~ g, permutations = 999)

    wx <- tibble(
      metabolite = colnames(x),
      p_value = apply(x, 2, function(v) wilcox.test(v ~ g)$p.value),
      higher_in = apply(x, 2, function(v)
        ifelse(median(v[g == "HA-114-treated"]) > median(v[g == "Water-treated"]),
               "HA-114", "Water"))
    ) %>% mutate(q_value = p.adjust(p_value, method = "fdr"))

    list(
      summary = tibble(fluid = fluid,
                       outlier = paste(outlier, if (excl) "excluded" else "included"),
                       n_ha114 = sum(g == "HA-114-treated"), n_water = sum(g == "Water-treated"),
                       n_metabolites = ncol(x),
                       permanova_R2 = pn$R2[1], permanova_p = pn$`Pr(>F)`[1],
                       n_wilcoxon_q05 = sum(wx$q_value < 0.05)),
      wilcoxon = mutate(wx, fluid = fluid, outlier = if (excl) "excluded" else "included")
    )
  })
}

res <- list(check_fluid("feces", "F14"), check_fluid("serum", "S5"))

summary_tab <- map_dfr(res, \(r) map_dfr(r, "summary"))
print(summary_tab)
write.csv(summary_tab, file.path(out_dir, "metabolomics_outlier_sensitivity.csv"), row.names = FALSE)

wilcox_tab <- map_dfr(res, \(r) map_dfr(r, "wilcoxon")) %>%
  filter(q_value < 0.05) %>%
  arrange(fluid, outlier, higher_in, q_value)
print(wilcox_tab, n = Inf)
write.csv(wilcox_tab, file.path(out_dir, "metabolomics_significant_with_direction.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# PCA with all samples, excluded sample labelled (compare with Figure 6A/C)
#----------------------------------------------------------------------------
pca_all <- function(fluid, outlier, kept = character(0)) {
  m <- as.matrix(readRDS(sprintf("r_out_metabolites_%s/metabolomics_%s.RDS", fluid, fluid)))
  md <- readRDS(sprintf("r_out_metabolites_%s/metadata.RDS", fluid))
  pca <- prcomp(m, center = TRUE, scale = TRUE)
  ev <- round(summary(pca)$importance[2, 1:2] * 100, 2)
  df <- tibble(ID = rownames(m), PC1 = pca$x[, 1], PC2 = pca$x[, 2],
               Group = fct_rev(factor(md$Group[match(rownames(m), md$SampleID)])))

  df <- df %>% mutate(label = case_when(ID == outlier ~ paste(ID, "(excluded)"),
                                        ID %in% kept ~ paste(ID, "(kept)"),
                                        .default = ""))

  # PERMANOVA on all samples, as in 3_1/3_2
  set.seed(112)
  pn <- adonis2(vegdist(scale(m), method = "euclidean") ~ Group, data = df,
                permutations = 999, by = "term")

  pl <- ggplot(df, aes(x = PC1, y = PC2, color = Group)) +
    stat_ellipse(geom = "polygon", aes(fill = Group, color = Group), alpha = 0.3) +
    geom_point(size = 5) +
    geom_point(data = filter(df, ID %in% kept), shape = 21, size = 7, stroke = 1.2,
               color = "black", fill = NA) +
    geom_point(data = filter(df, ID == outlier), shape = 21, size = 7, stroke = 1.2,
               color = "black", fill = NA) +
    geom_text_repel(aes(label = label),
                    color = "black", size = 5, box.padding = 1, point.padding = 0.5,
                    min.segment.length = 0, seed = 1, show.legend = FALSE) +
    ggtitle(sprintf("PCA %s metabolites, all samples", ifelse(fluid == "feces", "fecal", fluid))) +
    scale_color_manual(values = c("Water-treated" = "#E5C494", "HA-114-treated" = "#E78AC3")) +
    scale_fill_manual(values = c("Water-treated" = "#E5C494", "HA-114-treated" = "#E78AC3"),
                      guide = "none") +
    labs(x = str_c("PC1 ", ev[1], "%"), y = str_c("PC2 ", ev[2], "%")) +
    theme_Publication() +
    theme(legend.title = element_blank(),
          axis.text = element_text(size = 12),
          legend.text = element_text(size = 14),
          legend.position = "bottom") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.1, size = 5,
             label = paste0("R² = ", round(pn$R2[1], 3), ", p = ", round(pn$`Pr(>F)`[1], 3)))

  ggsave(file.path(out_dir, sprintf("pca_%s_all_samples.png", fluid)), pl,
         width = 6, height = 6, dpi = 300, bg = "white")
  pl
}

pca_all("feces", "F14")
# S14 is on the edge of the water ellipse but was kept
pca_all("serum", "S5", kept = "S14")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
