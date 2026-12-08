# Review check: baseline differences and time effects in the HA-114 metagenomics
# (relates to Figure 5E, Supplementary Figs. 16, 17 and 20)
# - L. rhamnosus and summed Bacteroides relative abundance per group and week
# - LinDA HA-114 vs water at week 5 (before treatment)
# - LinDA within the water group (weeks 14, 21 vs 5), mirroring the HA-114 analysis in 1_3
# - LinDA within HA-114 without and with a mouse random intercept
# - LinDA group x time interaction (weeks 5, 14, 21; mouse random intercept):
#   does the change from week 5 differ between HA-114 and water?
# Requires r_out/ from 1_1_clean_microbiome.R.

## Libraries
library(tidyverse)
library(MicrobiomeStat)

out_dir <- "r_out/review"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#----------------------------------------------------------------------------
# Data
#----------------------------------------------------------------------------

meta <- readRDS("r_out/meta_microbiome.RDS")
rownames(meta) <- meta$ID
mb <- readRDS("r_out/microbiome_run.RDS") # relative abundance (%), samples x species
common <- intersect(rownames(mb), meta$ID)
meta <- meta[common, ]
mb <- mb[common, ]
mb_linda <- t(as.matrix(mb)) # taxa x samples

# Same settings as run_linda() in 1_3; returns one table per requested term
run_linda <- function(col_data, formula, terms) {
  cts <- mb_linda[, rownames(col_data), drop = FALSE]
  cts <- cts[rowMeans(cts > 0) >= 0.1, ]
  res <- MicrobiomeStat::linda(feature.dat = cts, meta.dat = col_data, formula = formula,
                               feature.dat.type = "proportion", prev.filter = 0.3,
                               mean.abund.filter = 0.001, alpha = 0.05, verbose = FALSE)
  map(set_names(terms), function(t)
    res$output[[t]] %>%
      rownames_to_column("feature") %>%
      dplyr::select(feature, diff = log2FoldChange, pval = pvalue, qval = padj))
}

# Bind a named list of LinDA tables into one wide table (diff_/pval_/qval_ suffixes)
widen <- function(tabs) {
  tabs %>%
    imap(function(df, nm) rename_with(df, \(x) paste0(x, "_", nm), -feature)) %>%
    purrr::reduce(full_join, by = "feature")
}

#----------------------------------------------------------------------------
# 1. Abundance summaries
#----------------------------------------------------------------------------

summ <- tibble(ID = rownames(mb),
               L_rhamnosus = mb[, "Lacticaseibacillus rhamnosus"],
               Bacteroides_total = rowSums(mb[, grepl("^Bacteroides ", colnames(mb)), drop = FALSE])) %>%
  left_join(dplyr::select(meta, ID, Group, Age_weeks), by = "ID") %>%
  pivot_longer(c(L_rhamnosus, Bacteroides_total), names_to = "taxon", values_to = "rel_abundance") %>%
  group_by(taxon, Group, Age_weeks) %>%
  summarise(n = n(), median = median(rel_abundance), min = min(rel_abundance),
            max = max(rel_abundance), .groups = "drop")
print(summ, n = Inf)
write.csv(summ, file.path(out_dir, "abundance_summary_lrhamnosus_bacteroides.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 2. Baseline: HA-114 vs water at week 5
#----------------------------------------------------------------------------

m5 <- meta[meta$Age_weeks == 5, ]
m5$Group <- relevel(factor(m5$Group), ref = "Control") # positive = higher in HA-114
baseline <- run_linda(m5, "~ Group", "GroupHA114")[[1]]
cat("Week 5 HA-114 vs water: ", sum(baseline$qval < 0.05), "of", nrow(baseline), "species q < 0.05\n")
write.csv(baseline, file.path(out_dir, "linda_species_wk5_ha114_vs_water.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 3. Within water: weeks 14 and 21 vs week 5
#----------------------------------------------------------------------------

mw <- meta[meta$Group == "Control", ]
mw$Age_weeks <- relevel(factor(mw$Age_weeks), ref = "5")
within_water <- run_linda(mw, "~ Age_weeks", c("Age_weeks14", "Age_weeks21"))
names(within_water) <- c("water_wk14", "water_wk21")
write.csv(widen(within_water), file.path(out_dir, "linda_within_water.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 4. Within HA-114: fixed-effects model (as in 1_3) vs mouse random intercept
#----------------------------------------------------------------------------

mh <- meta[meta$Group == "HA114", ]
mh$Age_weeks <- relevel(factor(mh$Age_weeks), ref = "5")
mh$MouseID <- factor(mh$MouseID)
terms_h <- c("Age_weeks14", "Age_weeks21", "Age_weeks28")
h_fixed <- run_linda(mh, "~ Age_weeks", terms_h)
h_mixed <- run_linda(mh, "~ Age_weeks + (1|MouseID)", terms_h)
names(h_mixed) <- paste0("ha114_mixed_", c("wk14", "wk21", "wk28"))
write.csv(widen(h_mixed), file.path(out_dir, "linda_within_ha114_mixed.csv"), row.names = FALSE)

n_sig <- tibble(
  comparison = c(paste("water", c("wk14", "wk21"), "vs wk5"),
                 paste("HA-114 fixed", c("wk14", "wk21", "wk28"), "vs wk5"),
                 paste("HA-114 mixed", c("wk14", "wk21", "wk28"), "vs wk5")),
  n_sig = c(map_int(within_water, \(x) sum(x$qval < 0.05)),
            map_int(h_fixed, \(x) sum(x$qval < 0.05)),
            map_int(h_mixed, \(x) sum(x$qval < 0.05))),
  n_tested = c(map_int(within_water, nrow), map_int(h_fixed, nrow), map_int(h_mixed, nrow))
)
print(n_sig)
write.csv(n_sig, file.path(out_dir, "linda_within_group_counts.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 5. Group x time interaction (weeks 5, 14, 21)
#----------------------------------------------------------------------------

mi <- meta[meta$Age_weeks %in% c(5, 14, 21), ]
mi$Age_weeks <- relevel(factor(mi$Age_weeks), ref = "5")
mi$Group <- relevel(factor(mi$Group), ref = "Control")
mi$MouseID <- factor(mi$MouseID)
inter <- run_linda(mi, "~ Group * Age_weeks + (1|MouseID)",
                   c("GroupHA114:Age_weeks14", "GroupHA114:Age_weeks21"))
names(inter) <- c("interaction_wk14", "interaction_wk21")
inter_wide <- widen(inter) %>% arrange(qval_interaction_wk14)
cat("Group x time interaction q < 0.05: wk14", sum(inter$interaction_wk14$qval < 0.05),
    "| wk21", sum(inter$interaction_wk21$qval < 0.05), "\n")
write.csv(inter_wide, file.path(out_dir, "linda_group_x_time_interaction.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
