# Review check: FMT donor diversity statistics (Figure 3A-D, Supplementary Fig. 8)
# - Shannon Wilcoxon tests with BH (checks which q belongs to WT and to TDP43)
# - Seeded PERMANOVAs for the four comparisons in 4_1 (4_1 itself is unseeded)
# - Two-way PERMANOVA with the Genotype x Sex interaction term
# - Homogeneity of dispersion (betadisper) for genotype and the four groups
# Uses the same QIIME 2 inputs as 4_1 and 4_2 (data/data_2, rarefied to 15,350 reads).

## Libraries
library(tidyverse)
library(vegan)

out_dir <- "r_out/review"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fix_genotype <- function(x) ifelse(x == "TDP44", "TDP43", x) # typo in source metadata (E24)

#----------------------------------------------------------------------------
# 1. Alpha diversity (Shannon)
#----------------------------------------------------------------------------

sha <- read_tsv("data/data_2/diversity/alpha_diversity/shannon_vector/metadata.tsv",
                show_col_types = FALSE) %>%
  slice(-1) %>% # drop the "#q2:types" row
  mutate(shannon = as.numeric(shannon_entropy), Genotype = fix_genotype(Genotype))

alpha <- tibble(
  comparison = c("Genotype (WT vs TDP43)", "Sex within WT", "Sex within TDP43"),
  p = c(wilcox.test(shannon ~ Genotype, data = sha)$p.value,
        wilcox.test(shannon ~ Sex, data = filter(sha, Genotype == "WT"))$p.value,
        wilcox.test(shannon ~ Sex, data = filter(sha, Genotype == "TDP43"))$p.value)
) %>% mutate(q = p.adjust(p, method = "fdr"))
print(alpha)
write.csv(alpha, file.path(out_dir, "fmt_donor_alpha_wilcoxon.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 2. Beta diversity (Bray-Curtis)
#----------------------------------------------------------------------------

meta <- read_tsv("data/data_2/metadata_16s.tsv", show_col_types = FALSE) %>%
  mutate(Genotype = fix_genotype(Genotype),
         Group = paste(Genotype, Sex)) %>%
  column_to_rownames("ID")
dat <- read_tsv("data/data_2/diversity/beta_diversity/bray_curtis_distance_matrix.tsv",
                show_col_types = FALSE)
dist_mat <- as.matrix(column_to_rownames(dat, var = names(dat)[1]))
meta <- meta[rownames(dist_mat), ]

run_permanova <- function(ids, formula_rhs, label) {
  d <- as.dist(dist_mat[ids, ids])
  set.seed(1234)
  res <- adonis2(as.formula(paste("d ~", formula_rhs)), data = meta[ids, ],
                 permutations = 9999, add = "cailliez", by = "terms")
  as.data.frame(res) %>%
    rownames_to_column("term") %>%
    filter(!term %in% c("Residual", "Total")) %>%
    transmute(comparison = label, term, R2, F, p = `Pr(>F)`)
}

all_ids <- rownames(meta)
wt_ids <- all_ids[meta$Genotype == "WT"]
tdp_ids <- all_ids[meta$Genotype == "TDP43"]

# Same four tests as 4_1, BH-adjusted together as in 4_1
four <- bind_rows(
  run_permanova(all_ids, "Genotype", "Genotype (Fig. 3A)"),
  run_permanova(wt_ids, "Sex", "Sex within WT (Fig. 3B)"),
  run_permanova(tdp_ids, "Sex", "Sex within TDP43 (Fig. 3C)"),
  run_permanova(all_ids, "Group", "Four groups (Fig. 3D)")
) %>% mutate(q = p.adjust(p, method = "fdr"))

# Two-way model with the interaction term (what the Methods describe)
twoway <- run_permanova(all_ids, "Genotype * Sex", "Two-way: Genotype * Sex") %>%
  mutate(q = NA_real_)

permanova <- bind_rows(four, twoway)
print(permanova)
write.csv(permanova, file.path(out_dir, "fmt_donor_permanova.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# 3. Homogeneity of multivariate dispersion
#----------------------------------------------------------------------------

run_disp <- function(group, label) {
  set.seed(1234)
  tab <- permutest(betadisper(as.dist(dist_mat), group), permutations = 9999)$tab
  tibble(comparison = label, F = tab$F[1], p = tab$`Pr(>F)`[1])
}

dispersion <- bind_rows(
  run_disp(meta$Genotype, "Genotype"),
  run_disp(meta$Group, "Four groups")
)
print(dispersion)
write.csv(dispersion, file.path(out_dir, "fmt_donor_betadisper.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
