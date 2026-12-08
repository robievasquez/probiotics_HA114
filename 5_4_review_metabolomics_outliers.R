# Review check: metabolomics results with and without the excluded outliers
# (relates to Figure 6A-D, Supplementary Figs. 21-22)
# - PERMANOVA (Euclidean on scaled data, as in 3_1/3_2) with and without F14 / S5
# - Wilcoxon + BH with and without the outlier, with the direction of each difference
# Requires the outputs of 3_1_metabolites_feces.R and 3_2_metabolites_serum.R.
# Note: HA-114 samples are week 28 and water samples week 21 (age confounded with group).

## Libraries
library(tidyverse)
library(vegan)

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
# END
#----------------------------------------------------------------------------
