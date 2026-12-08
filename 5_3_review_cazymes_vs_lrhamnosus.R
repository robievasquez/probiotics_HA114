# Review check: do the HA-114-enriched CAZyme families follow L. rhamnosus abundance?
# (relates to Figure 5I, Supplementary Table 5, Supplementary Fig. 19)
# - Spearman correlation of every CAZyme family (cpm) with L. rhamnosus relative abundance,
#   across all samples and within HA-114 after the start of treatment (weeks 14-28)
# - GH59 cpm per group and week
# Requires r_out/ from 1_1_clean_microbiome.R and data/families_cpm_table.tsv.

## Libraries
library(tidyverse)

out_dir <- "r_out/review"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#----------------------------------------------------------------------------
# Data
#----------------------------------------------------------------------------

meta <- readRDS("r_out/meta_microbiome.RDS")
rownames(meta) <- meta$ID
mb <- readRDS("r_out/microbiome_run.RDS") # relative abundance (%)
lr <- setNames(mb[, "Lacticaseibacillus rhamnosus"], rownames(mb))

caz <- read.delim("data/families_cpm_table.tsv", check.names = FALSE) %>%
  column_to_rownames("family")
ids <- Reduce(intersect, list(names(lr), colnames(caz), meta$ID))
caz <- as.matrix(caz[, ids])
lr <- lr[ids]
post_ids <- ids[meta[ids, "Group"] == "HA114" & meta[ids, "Age_weeks"] > 5]

#----------------------------------------------------------------------------
# 1. Correlation of each CAZyme family with L. rhamnosus
#----------------------------------------------------------------------------

spearman <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))

cor_tab <- tibble(
  family = rownames(caz),
  rho_all_samples = apply(caz, 1, spearman, y = lr),
  rho_ha114_wk14_28 = apply(caz[, post_ids], 1, spearman, y = lr[post_ids]),
  median_cpm_water = apply(caz[, ids[meta[ids, "Group"] == "Control"]], 1, median),
  median_cpm_ha114_post = apply(caz[, post_ids], 1, median)
) %>% arrange(desc(rho_all_samples))

# Families named in the manuscript
named <- c("GH59", "GH126", "PL12_1", "GH30_9", "AA10", "GH13_29", "GH5_37", "GH78", "GH106")
print(filter(cor_tab, family %in% named), digits = 2)
write.csv(cor_tab, file.path(out_dir, "cazyme_correlation_with_lrhamnosus.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 2. GH59 per group and week
#----------------------------------------------------------------------------

gh59 <- tibble(ID = ids, GH59_cpm = caz["GH59", ], L_rhamnosus = lr) %>%
  left_join(dplyr::select(meta, ID, Group, Age_weeks), by = "ID") %>%
  group_by(Group, Age_weeks) %>%
  summarise(n = n(), GH59_median = median(GH59_cpm), GH59_max = max(GH59_cpm),
            prop_GH59_detected = mean(GH59_cpm > 0),
            L_rhamnosus_median = median(L_rhamnosus), .groups = "drop")
print(gh59)
write.csv(gh59, file.path(out_dir, "gh59_by_group_week.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
