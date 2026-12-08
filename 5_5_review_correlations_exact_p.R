# Review check: microbe-metabolite correlations with exact p-values
# (relates to Figure 6E-F, Supplementary Fig. 23; analysis in 3_4)
# 3_4 uses Hmisc::rcorr, whose p-values come from a t-approximation. With n = 8 (feces)
# or n = 7 (serum) mice this is anti-conservative, and rcorr returns p = 0 when rho = 1.
# Here the same Spearman correlations get exact permutation p-values, obtained by
# enumerating all n! orderings (exact when there are no ties), followed by BH-FDR over
# all pairs, and are compared with the rcorr-based results.
# Requires r_out/ from 1_1 and the metabolomics RDS files from 3_1 and 3_2.

## Libraries
library(tidyverse)
library(Hmisc)

out_dir <- "r_out/review"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#----------------------------------------------------------------------------
# Data (same preparation as 3_4)
#----------------------------------------------------------------------------

ha114_ids <- paste0("L", 25:32) # HA-114, week 28; same mice as F1-F8 / S1-S8

mb_raw <- readRDS("r_out/microbiome_filtered.RDS")
pseudocounts <- sapply(mb_raw, function(x) min(x[x > 0], na.rm = TRUE) / 2)
mb <- as.data.frame(mapply(function(x, p) log10(x + p), mb_raw, pseudocounts))
rownames(mb) <- rownames(mb_raw)

load_metabolites <- function(fluid, prefix) {
  met <- as.data.frame(readRDS(sprintf("r_out_metabolites_%s/metabolomics_%s.RDS", fluid, fluid)))
  met <- met[paste0(prefix, 1:8), ]
  rownames(met) <- ha114_ids
  met
}

#----------------------------------------------------------------------------
# Exact null distribution of Spearman's rho for n observations (no ties)
#----------------------------------------------------------------------------

all_permutations <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  p <- all_permutations(n - 1)
  do.call(rbind, lapply(seq_len(n), function(i) cbind(i, ifelse(p >= i, p + 1L, p))))
}

exact_p_fun <- function(n) {
  null_abs <- sort(abs(apply(all_permutations(n), 1, function(x) cor(seq_len(n), x))))
  # two-sided p = P(|rho_null| >= |rho_obs|)
  function(rho) {
    out <- rep(NA_real_, length(rho))
    ok <- !is.na(rho)
    out[ok] <- 1 - findInterval(abs(rho[ok]) - 1e-9, null_abs) / length(null_abs)
    out
  }
}

#----------------------------------------------------------------------------
# Correlations
#----------------------------------------------------------------------------

correlate <- function(fluid, prefix, drop_ids = character(0)) {
  keep <- setdiff(ha114_ids, drop_ids)
  bugs <- as.matrix(mb[keep, ])
  mets <- as.matrix(load_metabolites(fluid, prefix)[keep, ])
  rc <- rcorr(cbind(bugs, mets), type = "spearman")
  r <- rc$r[colnames(bugs), colnames(mets)]
  p <- rc$P[colnames(bugs), colnames(mets)]
  exact_p <- exact_p_fun(length(keep))

  tibble(fluid = fluid, n = length(keep),
         bug = rep(rownames(r), times = ncol(r)),
         metabolite = rep(colnames(r), each = nrow(r)),
         rho = c(r), p_rcorr = c(p)) %>%
    filter(!is.na(rho)) %>% # bugs that are constant in these mice
    mutate(q_rcorr = p.adjust(p_rcorr, method = "fdr"),
           p_exact = exact_p(rho),
           q_exact = p.adjust(p_exact, method = "fdr"))
}

cors <- bind_rows(
  correlate("feces", "F"),
  correlate("serum", "S", drop_ids = "L29") # S5 (= L29) excluded as in 3_2/3_4
)

summary_tab <- cors %>%
  group_by(fluid, n) %>%
  summarise(n_tests = n(),
            n_q05_rcorr = sum(q_rcorr < 0.05),
            n_q05_exact = sum(q_exact < 0.05),
            n_rho_equal_1 = sum(abs(rho) > 1 - 1e-9),
            min_p_exact = min(p_exact),
            bh_rank1_threshold = 0.05 / n(),
            .groups = "drop")
print(summary_tab)
write.csv(summary_tab, file.path(out_dir, "correlations_exact_p_summary.csv"), row.names = FALSE)

# Pairs that were significant with rcorr, with their exact p and q
sig_rcorr <- cors %>% filter(q_rcorr < 0.05) %>% arrange(fluid, q_rcorr)
write.csv(sig_rcorr, file.path(out_dir, "correlations_rcorr_significant_with_exact_p.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
