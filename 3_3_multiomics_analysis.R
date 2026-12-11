## Multi-omics correlation modules (metagenomics + metabolites) - Supplementary Figs. 24-25
## PLS-DA top variables -> Spearman correlations -> network -> Louvain modules -> module values

library(mixOmics)
library(Hmisc)
library(igraph)
library(ggraph)
library(ggrepel)
library(ggsci)
library(tidyverse)  # loaded last so dplyr/purrr win name clashes with mixOmics and igraph
library(dplyr)

# Plot theme
theme_Publication <- function(base_size=12, base_family="sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.0), hjust = 0.5),
            text = element_text(family = 'Helvetica'),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold",size = rel(0.9)),
            axis.title.y = element_text(angle=90,vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text.x = element_text(size = rel(0.9)),
            axis.text = element_text(), 
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.7, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold")
    ))
  
} 

###------------------------------------------------------------------------------###
# 1. Metagenomics + Fecal metabolomics data
###------------------------------------------------------------------------------###

OUT_DIR <- "r_out_multiomics/modules_feces"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
options(device = function(...) pdf(NULL))  # mixOmics opens stray devices that would write Rplots*.pdf

GROUP_LEVELS <- c("Water-treated", "HA-114-treated")
GROUP_COLORS <- setNames(c(pal_nejm()(2)[2], pal_nejm()(2)[1]), GROUP_LEVELS)
N_TOP      <- 10    # top variables per PLS-DA dimension and block
RHO_CUTOFF <- 0.3
FDR_CUTOFF <- 0.05
N_PERM     <- 9999L # label permutations for the module test

#### Permutation test for the module group differences ####
# The variables are selected by PLS-DA for separating the two groups, so the Wilcoxon
# tests on module values are optimistic. To get a valid test, every label-dependent step
# (PLS-DA selection -> correlations -> network -> Louvain -> module values -> Wilcoxon)
# is repeated for shuffled group labels. The test statistic is the strongest module
# difference, max(-log10 p) over modules.
# - global p: how often a shuffled-label run gives a module difference at least as
#   strong as the strongest observed one
# - per-module p_perm: each observed module compared with the same max-statistic null
#   (controls the family-wise error rate across modules)
module_max_stat <- function(X, labels, louvain_seed) {
  labels <- factor(labels, levels = GROUP_LEVELS)
  top_variables <- imap_dfr(X, function(m, block) {
    loadings <- plsda(m, labels, ncomp = 2)$loadings$X
    map_dfr(1:2, function(comp) {
      tibble(block = block, variable = rownames(loadings), importance = loadings[, comp]) %>%
        slice_max(abs(importance), n = N_TOP)
    })
  }) %>% distinct(block, variable, .keep_all = TRUE)

  selected <- pmap(top_variables, function(block, variable, ...) X[[block]][, variable]) %>%
    setNames(paste(top_variables$block, top_variables$variable, sep = "|")) %>%
    as.data.frame(check.names = FALSE) %>% as.matrix()

  cor_res <- rcorr(selected, type = "spearman")
  edges_sig <- which(upper.tri(cor_res$r), arr.ind = TRUE) %>%
    as_tibble() %>%
    mutate(from = colnames(selected)[row], to = colnames(selected)[col],
           rho = cor_res$r[cbind(row, col)], p = cor_res$P[cbind(row, col)],
           q = p.adjust(p, method = "BH")) %>%
    filter(q < FDR_CUTOFF, abs(rho) > RHO_CUTOFF)
  if (nrow(edges_sig) == 0) return(0)  # no network, so no module can differ

  g <- graph_from_data_frame(edges_sig %>% dplyr::select(from, to, rho), directed = FALSE)
  set.seed(louvain_seed)
  modules <- as.integer(membership(cluster_louvain(g, weights = abs(E(g)$rho))))
  module_p <- map_dbl(unique(modules), function(mod) {
    module_data <- selected[, V(g)$name[modules == mod], drop = FALSE]
    w <- prcomp(module_data, scale. = TRUE)$rotation[, 1]
    if (w[which.max(abs(w))] < 0) w <- -w
    score <- as.numeric(scale(module_data) %*% w)
    wilcox.test(score ~ labels, exact = FALSE)$p.value
  })
  max(-log10(module_p))
}

run_module_permutation <- function(X, Y, module_stats, dataset, out_dir, seed) {
  # The function must reproduce the observed analysis with the true labels
  observed_stat <- max(-log10(module_stats$p))
  stopifnot(isTRUE(all.equal(module_max_stat(X, Y, louvain_seed = 112), observed_stat)))

  set.seed(seed)
  shuffled <- replicate(N_PERM, sample(as.character(Y)), simplify = FALSE)
  null_stats <- map_dbl(seq_len(N_PERM), function(i) module_max_stat(X, shuffled[[i]], seed + i))

  summary <- tibble(
    dataset = dataset,
    n_water = sum(Y == GROUP_LEVELS[1]),
    n_ha114 = sum(Y == GROUP_LEVELS[2]),
    n_permutations = N_PERM,
    observed_modules = nrow(module_stats),
    observed_min_module_p = min(module_stats$p),
    permutations_at_least_as_extreme = sum(null_stats >= observed_stat - 1e-12),
    permutations_without_network = sum(null_stats == 0),
    global_p_perm = (1 + sum(null_stats >= observed_stat - 1e-12)) / (N_PERM + 1)
  )
  write.csv(summary, file.path(out_dir, "modules_permutation_summary.csv"), row.names = FALSE)
  write.csv(tibble(permutation = seq_len(N_PERM), max_minus_log10_p = null_stats),
            file.path(out_dir, "modules_permutation_null.csv"), row.names = FALSE)
  print(summary)

  module_stats %>%
    mutate(p_perm = map_dbl(p, \(x) (1 + sum(null_stats >= -log10(x) - 1e-12)) / (N_PERM + 1)))
}

#### 1. Match metagenomics and fecal samples ####
# Same 16 mice: metagenomics L25-L32 / L49-L56 = fecal F1-F16
microbiome_ids <- c("L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32",
                    "L49", "L50", "L51", "L52", "L53", "L54", "L55", "L56")
fecal_ids <- paste0("F", 1:16)

# Exclude fecal outlier F14 (= L54) from both datasets
keep <- fecal_ids != "F14"
microbiome_ids <- microbiome_ids[keep]
fecal_ids <- fecal_ids[keep]

meta_fec <- readRDS("r_out_metabolites_feces/metadata.RDS")
Y <- factor(meta_fec$Group[match(fecal_ids, meta_fec$SampleID)], levels = GROUP_LEVELS)
names(Y) <- microbiome_ids

# Metagenomics: log10 with half-minimum pseudocount
mb <- readRDS("r_out/microbiome_filtered.RDS")[microbiome_ids, ]
global_pseudocount <- min(mb[mb > 0]) / 2
mb <- apply(mb, 2, function(x) {
  positive <- x[x > 0]
  pseudocount <- if (length(positive)) min(positive) / 2 else global_pseudocount
  log10(x + pseudocount)
})

# Metabolomics blocks are already log10-transformed
load_metabolites <- function(file, ids) {
  m <- as.matrix(readRDS(file))[ids, ]
  rownames(m) <- microbiome_ids
  m
}
fec <- load_metabolites("r_out_metabolites_feces/metabolomics_feces.RDS", fecal_ids)

# Remove only constant features, which cannot contribute to PLS-DA or correlations
drop_constant <- function(m) m[, apply(m, 2, function(x) var(x) > 0), drop = FALSE]
X <- lapply(list(Metagenomic = mb, Metabolomic = fec), drop_constant)
sapply(X, dim)

#### 2. PLS-DA per block: top variables on dimensions 1 and 2 ####
top_variables <- imap_dfr(X, function(m, block) {
  plsda_fit <- plsda(m, Y, ncomp = 2)
  loadings <- plsda_fit$loadings$X
  map_dfr(1:2, function(comp) {
    tibble(block = block, variable = rownames(loadings),
           importance = loadings[, comp], component = comp) %>%
      slice_max(abs(importance), n = N_TOP)
  })
}) %>% distinct(block, variable, .keep_all = TRUE)
write.csv(top_variables, file.path(OUT_DIR, "modules_plsda_top_variables.csv"), row.names = FALSE)

# Selected variables from all blocks in one sample x variable matrix
# (block name is prefixed so a name shared between blocks stays unique)
selected <- pmap(top_variables, function(block, variable, ...) X[[block]][, variable]) %>%
  setNames(paste(top_variables$block, top_variables$variable, sep = "|")) %>%
  as.data.frame(check.names = FALSE) %>% as.matrix()
rownames(selected) <- microbiome_ids

#### 3. Spearman correlations (intra- and inter-omics) ####
cor_res <- rcorr(selected, type = "spearman")
edges <- which(upper.tri(cor_res$r), arr.ind = TRUE) %>%
  as_tibble() %>%
  mutate(from = colnames(selected)[row], to = colnames(selected)[col],
         rho = cor_res$r[cbind(row, col)], p = cor_res$P[cbind(row, col)],
         q = p.adjust(p, method = "BH")) %>%
  dplyr::select(from, to, rho, p, q) %>%
  mutate(block_from = str_extract(from, "^[^|]+"), block_to = str_extract(to, "^[^|]+"))
edges_sig <- edges %>% filter(q < FDR_CUTOFF, abs(rho) > RHO_CUTOFF)
write.csv(edges_sig, file.path(OUT_DIR, "modules_significant_correlations.csv"), row.names = FALSE)
cat("Significant correlations:", nrow(edges_sig), "\n")
stopifnot(nrow(edges_sig) > 0)

#### 4. Network and Louvain modules ####
g <- graph_from_data_frame(edges_sig %>% 
                             dplyr::select(from, to, rho), directed = FALSE)
V(g)$block <- str_extract(V(g)$name, "^[^|]+")
V(g)$label <- str_remove(V(g)$name, "^[^|]+\\|")
set.seed(112)  # Louvain is randomized
louvain <- cluster_louvain(g, weights = abs(E(g)$rho))  # Louvain needs positive weights
V(g)$module <- as.integer(membership(louvain))

#### 5. Module values: PCA-loading-weighted sum of the module's variables ####
module_weights <- map_dfr(unique(V(g)$module), function(mod) {
  vars <- V(g)$name[V(g)$module == mod]
  pca <- prcomp(selected[, vars, drop = FALSE], scale. = TRUE)
  w <- pca$rotation[, 1]
  if (w[which.max(abs(w))] < 0) w <- -w  # PCA sign is arbitrary; fix it for reproducibility
  tibble(module = mod, variable = vars, weight = w)
})
module_values <- map_dfr(unique(module_weights$module), function(mod) {
  w <- module_weights %>% filter(module == mod)
  scaled <- scale(selected[, w$variable, drop = FALSE])
  tibble(sample = microbiome_ids, group = Y, module = mod,
         value = as.numeric(scaled %*% w$weight))
})

module_stats <- module_values %>%
  group_by(module) %>%
  summarise(p = wilcox.test(value ~ group, exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(q = p.adjust(p, method = "BH"),
         label = paste0("Module ", module, "\nq = ", signif(q, 2)))
module_stats <- run_module_permutation(X, Y, module_stats, "feces", OUT_DIR, seed = 20261008)
write.csv(module_stats, file.path(OUT_DIR, "modules_group_tests.csv"), row.names = FALSE)
write.csv(module_weights %>% mutate(block = str_extract(variable, "^[^|]+"),
                                    variable = str_remove(variable, "^[^|]+\\|")),
          file.path(OUT_DIR, "modules_variable_weights.csv"), row.names = FALSE)
print(module_stats)

#### 6. Figures ####
# Network (top panel): colour = module, shape = data block, size = weight in module, edge colour = sign of rho
node_data <- module_weights %>% dplyr::select(name = variable, weight)
V(g)$weight <- abs(node_data$weight[match(V(g)$name, node_data$name)])
set.seed(112)
network_plot <- ggraph(g, layout = "kk") +
  geom_edge_link(aes(colour = rho > 0, width = abs(rho)), alpha = 0.5) +
  scale_edge_colour_manual(values = c("TRUE" = "#C44E52", "FALSE" = "#4C78A8"),
                           labels = c("TRUE" = paste0("rho > ", RHO_CUTOFF),
                                      "FALSE" = paste0("rho < -", RHO_CUTOFF)),
                           name = "Spearman") +
  scale_edge_width_continuous(range = c(0.15, 1.1), guide = "none") +
  geom_node_point(aes(fill = factor(module), shape = block, size = weight),
                  colour = "white", stroke = 0.8) +
  geom_node_text(aes(label = label), repel = TRUE, size = 3.5,
                 box.padding = 0.4, point.padding = 0.25,
                 min.segment.length = 0, max.overlaps = Inf, seed = 112) +
  scale_fill_d3(name = "Module") +
  scale_shape_manual(values = c(Metagenomic = 21, Metabolomic = 22), name = "Data") +
  scale_size_continuous(range = c(3, 7), name = "Contribution\nto module") +
  theme_void() +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 4, colour = "#333333")),
    shape = guide_legend(override.aes = list(fill = "#999999", size = 4, colour = "#333333")),
    size = guide_legend(override.aes = list(shape = 21, fill = "#4C78A8", colour = "white")),
    edge_colour = guide_legend(override.aes = list(alpha = 1, linewidth = 1.2))
  ) +
  theme(legend.position = "right",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.key = element_rect(fill = "white", colour = NA),
        legend.text = element_text(colour = "#222222"),
        legend.title = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        plot.margin = margin(10, 18, 10, 10))
ggsave(file.path(OUT_DIR, "modules_network.pdf"), network_plot, width = 9, height = 8)

# Weight of each variable inside each module (bottom panel)
feature_group <- tibble(
  variable = colnames(selected),
  higher_group = map_chr(colnames(selected), function(feature) {
    group_means <- tapply(selected[, feature], Y, mean)
    if (group_means[GROUP_LEVELS[2]] > group_means[GROUP_LEVELS[1]]) {
      GROUP_LEVELS[2]
    } else {
      GROUP_LEVELS[1]
    }
  })
)

weight_plot <- module_weights %>%
  left_join(feature_group, by = "variable") %>%
  mutate(block = str_extract(variable, "^[^|]+"), variable = str_remove(variable, "^[^|]+\\|")) %>%
  left_join(module_stats, by = "module") %>%
  filter(q < FDR_CUTOFF) %>%
  mutate(variable = reorder(variable, weight)) %>%
  ggplot(aes(x = weight, y = variable, fill = higher_group)) +
  geom_col() +
  facet_wrap(~ label, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLORS, name = "Higher mean in",
                    labels = c("Water-treated" = "Water", "HA-114-treated" = "HA-114")) +
  labs(x = "Weight in module (PC1 loading)", y = NULL) +
  theme_Publication() +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "right")

print(weight_plot)

ggsave(file.path(OUT_DIR, "modules_weights.pdf"), weight_plot,
       width = 7, height = 6)

###------------------------------------------------------------------------------###
# 2. Metagenomics + Serum metabolomics data
###------------------------------------------------------------------------------###

OUT_DIR <- "r_out_multiomics/modules_serum"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

serum_ids_all <- paste0("S", 1:16)
microbiome_ids_all <- c("L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32",
                        "L49", "L50", "L51", "L52", "L53", "L54", "L55", "L56")

# Exclude serum outlier S5 (= L29) from both datasets
keep_serum <- serum_ids_all != "S5"
serum_ids <- serum_ids_all[keep_serum]
microbiome_ids <- microbiome_ids_all[keep_serum]

meta_ser <- readRDS("r_out_metabolites_serum/metadata.RDS")
meta_mb <- readRDS("r_out/meta_microbiome.RDS")
group_ser <- meta_ser$Group[match(serum_ids, meta_ser$SampleID)]
group_mb <- if_else(str_detect(meta_mb$Group[match(microbiome_ids, meta_mb$ID)], "HA"),
                    "HA-114-treated", "Water-treated")
stopifnot(!anyNA(group_ser), !anyNA(group_mb),
          identical(as.character(group_ser), as.character(group_mb)))
Y <- factor(group_ser, levels = GROUP_LEVELS)
names(Y) <- microbiome_ids

# Metagenomics: log10 with half-minimum pseudocount
mb <- readRDS("r_out/microbiome_filtered.RDS")[microbiome_ids, , drop = FALSE]
global_pseudocount <- min(mb[mb > 0]) / 2
mb <- apply(mb, 2, function(x) {
  positive <- x[x > 0]
  pseudocount <- if (length(positive)) min(positive) / 2 else global_pseudocount
  log10(x + pseudocount)
})

# Serum metabolomics data are already log10-transformed
load_metabolites <- function(file, ids) {
  m <- as.matrix(readRDS(file))[ids, , drop = FALSE]
  rownames(m) <- microbiome_ids
  m
}
ser <- load_metabolites("r_out_metabolites_serum/metabolomics_serum.RDS", serum_ids)

# Remove only constant features, which cannot contribute to PLS-DA or correlations
drop_constant <- function(m) m[, apply(m, 2, function(x) var(x) > 0), drop = FALSE]
X <- lapply(list(Metagenomic = mb, Metabolomic = ser), drop_constant)
sapply(X, dim)

#### 2. PLS-DA per block: top variables on dimensions 1 and 2 ####
top_variables <- imap_dfr(X, function(m, block) {
  plsda_fit <- plsda(m, Y, ncomp = 2)
  loadings <- plsda_fit$loadings$X
  map_dfr(1:2, function(comp) {
    tibble(block = block, variable = rownames(loadings),
           importance = loadings[, comp], component = comp) %>%
      slice_max(abs(importance), n = N_TOP)
  })
}) %>% distinct(block, variable, .keep_all = TRUE)
write.csv(top_variables, file.path(OUT_DIR, "modules_plsda_top_variables.csv"), row.names = FALSE)

# Selected variables from both blocks in one sample x variable matrix
# (block name is prefixed so a name shared between blocks stays unique)
selected <- pmap(top_variables, function(block, variable, ...) X[[block]][, variable]) %>%
  setNames(paste(top_variables$block, top_variables$variable, sep = "|")) %>%
  as.data.frame(check.names = FALSE) %>% as.matrix()
rownames(selected) <- microbiome_ids

#### 3. Spearman correlations (intra- and inter-omics) ####
cor_res <- rcorr(selected, type = "spearman")
edges <- which(upper.tri(cor_res$r), arr.ind = TRUE) %>%
  as_tibble() %>%
  mutate(from = colnames(selected)[row], to = colnames(selected)[col],
         rho = cor_res$r[cbind(row, col)], p = cor_res$P[cbind(row, col)],
         q = p.adjust(p, method = "BH")) %>%
  dplyr::select(from, to, rho, p, q) %>%
  mutate(block_from = str_extract(from, "^[^|]+"), block_to = str_extract(to, "^[^|]+"))
edges_sig <- edges %>% filter(q < FDR_CUTOFF, abs(rho) > RHO_CUTOFF)
write.csv(edges_sig, file.path(OUT_DIR, "modules_significant_correlations.csv"), row.names = FALSE)
cat("Serum significant correlations:", nrow(edges_sig), "\n")
stopifnot(nrow(edges_sig) > 0)

#### 3. Network and Louvain modules ####
g <- graph_from_data_frame(edges_sig %>%
                             dplyr::select(from, to, rho), directed = FALSE)
V(g)$block <- str_extract(V(g)$name, "^[^|]+")
V(g)$label <- str_remove(V(g)$name, "^[^|]+\\|")
set.seed(112)  # Louvain is randomized
louvain <- cluster_louvain(g, weights = abs(E(g)$rho))
V(g)$module <- as.integer(membership(louvain))

#### 4. Module values and treatment comparisons ####
module_weights <- map_dfr(unique(V(g)$module), function(mod) {
  vars <- V(g)$name[V(g)$module == mod]
  pca <- prcomp(selected[, vars, drop = FALSE], scale. = TRUE)
  w <- pca$rotation[, 1]
  if (w[which.max(abs(w))] < 0) w <- -w
  tibble(module = mod, variable = vars, weight = w)
})
module_values <- map_dfr(unique(module_weights$module), function(mod) {
  w <- module_weights %>% filter(module == mod)
  scaled <- scale(selected[, w$variable, drop = FALSE])
  tibble(sample = microbiome_ids, group = Y, module = mod,
         value = as.numeric(scaled %*% w$weight))
})

module_stats <- module_values %>%
  group_by(module) %>%
  summarise(p = wilcox.test(value ~ group, exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(q = p.adjust(p, method = "BH"),
         label = paste0("Module ", module, "\nq = ", signif(q, 2)))
module_stats <- run_module_permutation(X, Y, module_stats, "serum", OUT_DIR, seed = 20261009)
write.csv(module_stats, file.path(OUT_DIR, "modules_group_tests.csv"), row.names = FALSE)
write.csv(module_weights %>% mutate(block = str_extract(variable, "^[^|]+"),
                                    variable = str_remove(variable, "^[^|]+\\|")),
          file.path(OUT_DIR, "modules_variable_weights.csv"), row.names = FALSE)
print(module_stats)

#### 5. Serum figures ####
# Network (top panel): color = module, shape = data block, size = module contribution
node_data <- module_weights %>% dplyr::select(name = variable, weight)
V(g)$weight <- abs(node_data$weight[match(V(g)$name, node_data$name)])
set.seed(112)
network_plot <- ggraph(g, layout = "kk") +
  geom_edge_link(aes(colour = rho > 0, width = abs(rho)), alpha = 0.5) +
  scale_edge_colour_manual(values = c("TRUE" = "#C44E52", "FALSE" = "#4C78A8"),
                           labels = c("TRUE" = paste0("rho > ", RHO_CUTOFF),
                                      "FALSE" = paste0("rho < -", RHO_CUTOFF)),
                           name = "Spearman") +
  scale_edge_width_continuous(range = c(0.15, 1.1), guide = "none") +
  geom_node_point(aes(fill = factor(module), shape = block, size = weight),
                  colour = "white", stroke = 0.8) +
  geom_node_text(aes(label = label), repel = TRUE, size = 3.5,
                 box.padding = 0.4, point.padding = 0.25,
                 min.segment.length = 0, max.overlaps = Inf, seed = 112) +
  scale_fill_d3(name = "Module") +
  scale_shape_manual(values = c(Metagenomic = 21, Metabolomic = 22), name = "Data") +
  scale_size_continuous(range = c(3, 7), name = "Contribution\nto module") +
  theme_void() +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 4, colour = "#333333")),
    shape = guide_legend(override.aes = list(fill = "#999999", size = 4, colour = "#333333")),
    size = guide_legend(override.aes = list(shape = 21, fill = "#4C78A8", colour = "white")),
    edge_colour = guide_legend(override.aes = list(alpha = 1, linewidth = 1.2))
  ) +
  theme(legend.position = "right",
        legend.background = element_rect(fill = "white", colour = NA),
        legend.key = element_rect(fill = "white", colour = NA),
        legend.text = element_text(colour = "#222222"),
        legend.title = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        plot.margin = margin(10, 18, 10, 10))
ggsave(file.path(OUT_DIR, "modules_network.pdf"), network_plot, width = 9, height = 8)

# Feature weights (bottom panel), colored by treatment group with the higher mean
feature_group <- tibble(
  variable = colnames(selected),
  higher_group = map_chr(colnames(selected), function(feature) {
    group_means <- tapply(selected[, feature], Y, mean)
    if (group_means[GROUP_LEVELS[2]] > group_means[GROUP_LEVELS[1]]) {
      GROUP_LEVELS[2]
    } else {
      GROUP_LEVELS[1]
    }
  })
)
weight_plot <- module_weights %>%
  left_join(feature_group, by = "variable") %>%
  mutate(block = str_extract(variable, "^[^|]+"),
         variable = str_remove(variable, "^[^|]+\\|")) %>%
  left_join(module_stats, by = "module") %>%
  filter(q < FDR_CUTOFF) %>%
  mutate(variable = reorder(variable, weight)) %>%
  ggplot(aes(x = weight, y = variable, fill = higher_group)) +
  geom_col() +
  facet_wrap(~ label, scales = "free", nrow = 1) +
  scale_fill_manual(values = GROUP_COLORS, name = "Higher mean in",
                    labels = c("Water-treated" = "Water", "HA-114-treated" = "HA-114")) +
  labs(x = "Weight in module (PC1 loading)", y = NULL) +
  theme_Publication() +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "right")
ggsave(file.path(OUT_DIR, "modules_weights.pdf"), weight_plot,
       width = 14, height = 6)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
