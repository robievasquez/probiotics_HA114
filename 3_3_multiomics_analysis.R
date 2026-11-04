## Multi-omics correlation modules (metagenomics + metabolites)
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
dir.create(OUT_DIR, showWarnings = FALSE)
options(device = function(...) pdf(NULL))  # mixOmics opens stray devices that would write Rplots*.pdf

GROUP_LEVELS <- c("Water-treated", "HA-114-treated")
GROUP_COLORS <- setNames(c(pal_nejm()(2)[2], pal_nejm()(2)[1]), GROUP_LEVELS)
BLOCK_NAMES  <- c("Metagenomic", "Metabolomic")
BLOCK_COLORS <- setNames(pal_nejm()(length(BLOCK_NAMES)), BLOCK_NAMES)
N_TOP      <- 10    # top variables per PLS-DA dimension and block
RHO_CUTOFF <- 0.3
FDR_CUTOFF <- 0.05
N_PERM <- 999L

# Re-run all label-dependent selection and module steps for each shuffled label set.
run_pipeline_permutation <- function(X, Y, observed_p, dataset, out_dir, seed) {
  calculate_max_stat <- function(labels, iteration_seed) {
    labels <- factor(labels, levels = levels(Y))
    top_variables <- imap_dfr(X, function(m, block) {
      fit <- plsda(m, labels, ncomp = 2)
      loadings <- fit$loadings$X
      map_dfr(1:2, function(comp) {
        tibble(block = block, variable = rownames(loadings),
               importance = loadings[, comp]) %>%
          slice_max(abs(importance), n = N_TOP)
      })
    }) %>% distinct(block, variable, .keep_all = TRUE)
    
    selected <- pmap(top_variables, function(block, variable, ...) X[[block]][, variable]) %>%
      setNames(paste(top_variables$block, top_variables$variable, sep = "|")) %>%
      as.data.frame(check.names = FALSE) %>% as.matrix()
    rownames(selected) <- rownames(X[[1]])
    
    cor_res <- rcorr(selected, type = "spearman")
    edges <- which(upper.tri(cor_res$r), arr.ind = TRUE) %>%
      as_tibble() %>%
      mutate(from = colnames(selected)[row], to = colnames(selected)[col],
             rho = cor_res$r[cbind(row, col)], p = cor_res$P[cbind(row, col)],
             q = p.adjust(p, method = "BH"))
    edges_sig <- edges %>% filter(q < FDR_CUTOFF, abs(rho) > RHO_CUTOFF)
    if (nrow(edges_sig) == 0) return(NA_real_)
    
    g <- graph_from_data_frame(edges_sig %>% dplyr::select(from, to, rho), directed = FALSE)
    set.seed(iteration_seed)
    modules <- as.integer(membership(cluster_louvain(g, weights = abs(E(g)$rho))))
    module_p <- map_dbl(unique(modules), function(module_id) {
      variables <- V(g)$name[modules == module_id]
      module_data <- selected[, variables, drop = FALSE]
      pca <- prcomp(module_data, scale. = TRUE)
      weights <- pca$rotation[, 1]
      if (weights[which.max(abs(weights))] < 0) weights <- -weights
      score <- as.numeric(scale(module_data) %*% weights)
      wilcox.test(score ~ labels, exact = FALSE)$p.value
    })
    max(-log10(module_p), na.rm = TRUE)
  }
  
  set.seed(seed)
  shuffled_labels <- replicate(length(seq_len(N_PERM)), sample(as.character(Y)), simplify = FALSE)
  permutation_stats <- map_dbl(seq_len(N_PERM), function(i) {
    calculate_max_stat(shuffled_labels[[i]], seed + i)
  })
  observed_stat <- max(-log10(observed_p), na.rm = TRUE)
  exceedances <- sum(permutation_stats >= observed_stat, na.rm = TRUE)
  result <- tibble(
    dataset = dataset,
    n_samples = length(Y),
    n_water = sum(Y == GROUP_LEVELS[1]),
    n_ha114 = sum(Y == GROUP_LEVELS[2]),
    n_permutations = N_PERM,
    observed_modules = length(observed_p),
    observed_min_module_p = min(observed_p, na.rm = TRUE),
    observed_max_minus_log10_p = observed_stat,
    permutations_at_least_as_extreme = exceedances,
    permutations_without_significant_edges = sum(is.na(permutation_stats)),
    empirical_p = (1 + exceedances) / (N_PERM + 1)
  )
  write.csv(result, file.path(out_dir, "modules_permutation_summary.csv"), row.names = FALSE)
  write.csv(tibble(permutation = seq_len(N_PERM), max_minus_log10_p = permutation_stats),
            file.path(out_dir, "modules_permutation_null.csv"), row.names = FALSE)
  print(result)
  invisible(result)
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
write.csv(module_stats, file.path(OUT_DIR, "modules_group_tests.csv"), row.names = FALSE)
write.csv(module_weights %>% mutate(block = str_extract(variable, "^[^|]+"),
                                    variable = str_remove(variable, "^[^|]+\\|")),
          file.path(OUT_DIR, "modules_variable_weights.csv"), row.names = FALSE)
print(module_stats)

run_pipeline_permutation(X, Y, module_stats$p, "microbiome_fecal", OUT_DIR, seed = 20261008)

#### 6. Figures ####
# A) Significant feature correlations by block pair
correlation_counts <- tibble(
  relationship = c("Within metagenomic", "Within metabolomic", "Between omics"),
  n_correlations = c(
    sum(edges_sig$block_from == "Metagenomic" & edges_sig$block_to == "Metagenomic"),
    sum(edges_sig$block_from == "Metabolomic" & edges_sig$block_to == "Metabolomic"),
    sum(edges_sig$block_from != edges_sig$block_to)
  )
)
pdf(file.path(OUT_DIR, "modules_A_block_pair_counts.pdf"), width = 8, height = 4.5)
ggplot(correlation_counts,
       aes(x = n_correlations, y = fct_reorder(relationship, n_correlations), fill = relationship)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n_correlations), hjust = -0.35, size = 4) +
  scale_fill_manual(values = c(
    "Within metagenomic" = BLOCK_COLORS[["Metagenomic"]],
    "Within metabolomic" = BLOCK_COLORS[["Metabolomic"]],
    "Between omics" = "purple"
  )) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Inter- and intra-omics correlations",
       x = "Number of feature pairs", y = NULL) +
  theme_classic() +
  theme(legend.position = "none")
dev.off()

# B) Network: colour = module, shape = data block, size = weight in module, edge colour = sign of rho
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
ggsave(file.path(OUT_DIR, "modules_B_network.pdf"), network_plot, width = 9, height = 8)

# C) Module values by group (q-values from Wilcoxon + BH)
module_boxplot <- module_values %>%
  left_join(module_stats, by = "module") %>%
  ggplot(aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, height = 0, size = 1.5) +
  facet_wrap(~ label, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_discrete(labels = c("Water-treated" = "Water", "HA-114-treated" = "HA-114")) +
  labs(x = NULL, y = "Module value") +
  theme_classic() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_blank())
ggsave(file.path(OUT_DIR, "modules_C_boxplots.pdf"), module_boxplot,
       width = max(6, 2.2 * nrow(module_stats)), height = 4)

# D/E) Weight of each variable inside each module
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

ggsave(file.path(OUT_DIR, "modules_D_weights.pdf"), weight_plot,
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
write.csv(module_stats, file.path(OUT_DIR, "modules_group_tests.csv"), row.names = FALSE)
write.csv(module_weights %>% mutate(block = str_extract(variable, "^[^|]+"),
                                    variable = str_remove(variable, "^[^|]+\\|")),
          file.path(OUT_DIR, "modules_variable_weights.csv"), row.names = FALSE)
print(module_stats)

run_pipeline_permutation(X, Y, module_stats$p, "microbiome_serum", OUT_DIR, seed = 20261009)

#### 5. Serum figures ####
# A) Significant feature correlations by block pair
correlation_counts <- tibble(
  relationship = c("Within metagenomic", "Within serum metabolomic", "Between omics"),
  n_correlations = c(
    sum(edges_sig$block_from == "Metagenomic" & edges_sig$block_to == "Metagenomic"),
    sum(edges_sig$block_from == "Metabolomic" & edges_sig$block_to == "Metabolomic"),
    sum(edges_sig$block_from != edges_sig$block_to)
  )
)
pdf(file.path(OUT_DIR, "modules_A_block_pair_counts.pdf"), width = 8, height = 4.5)
ggplot(correlation_counts,
       aes(x = n_correlations, y = fct_reorder(relationship, n_correlations), fill = relationship)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n_correlations), hjust = -0.35, size = 4) +
  scale_fill_manual(values = c(
    "Within metagenomic" = BLOCK_COLORS[["Metagenomic"]],
    "Within serum metabolomic" = BLOCK_COLORS[["Metabolomic"]],
    "Between omics" = "purple"
  )) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Inter- and intra-omics correlations",
       x = "Number of feature pairs", y = NULL) +
  theme_classic() +
  theme(legend.position = "none")
dev.off()

# B) Network: color = module, shape = data block, size = module contribution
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
ggsave(file.path(OUT_DIR, "modules_B_network.pdf"), network_plot, width = 9, height = 8)

# C) Module values by group
module_boxplot <- module_values %>%
  left_join(module_stats, by = "module") %>%
  ggplot(aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.8) +
  geom_jitter(width = 0.15, height = 0, size = 1.5) +
  facet_wrap(~ label, scales = "free", ncol = 3) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_discrete(labels = c("Water-treated" = "Water", "HA-114-treated" = "HA-114")) +
  labs(x = NULL, y = "Module value") +
  theme_Publication() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"), axis.text.x = element_blank())
ggsave(file.path(OUT_DIR, "modules_C_boxplots.pdf"), module_boxplot,
       width = 8, height = 8)

# D) Feature weights, colored by treatment group with the higher mean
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
ggsave(file.path(OUT_DIR, "modules_D_weights.pdf"), weight_plot,
       width = 14, height = 6)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
