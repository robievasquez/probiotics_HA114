## Line plots of Bacteroides spp. relative abundance over time (both treatment groups) ##

# Load libraries
library(tidyverse)

theme_Publication <- function(base_size=14, base_family="sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.0), hjust = 0.5),
            text = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background = element_rect(colour = NA, fill = NA),
            panel.border = element_rect(colour = NA),
            axis.title = element_text(face = "bold", size = rel(0.8)),
            axis.title.y = element_text(angle = 90, vjust = 2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(size = rel(0.7)),
            axis.line = element_line(colour = "black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour = "#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            legend.key.size = unit(0.5, "cm"),
            legend.spacing = unit(0, "cm"),
            plot.margin = unit(c(10,5,5,5), "mm"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text = element_text(face = "bold.italic")
    ))
}

out_dir <- "r_out/bacteroides"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

group_colors <- c("Control" = "#E5C494", "HA114" = "#E78AC3")
group_labels <- c("Control" = "Water-treated", "HA114" = "HA-114-treated")

# Get data: species relative abundances (%) and metadata
mb <- readRDS("r_out/microbiome_run.RDS")
meta <- readRDS("r_out/meta_microbiome.RDS") %>%
  dplyr::select(ID, MouseID, Age_weeks, Group)

bacteroides <- grep("^Bacteroides ", colnames(mb), value = TRUE)

# Species shown: Bacteroides spp. that change over time within the HA-114 group
# (within-HA-114 LinDA, q < 0.05 at any week vs week 5; 1_3_differential_abundance.R)
linda_within <- read.csv("r_out/linda_within/linda_results.csv", check.names = FALSE)
sig_species <- linda_within %>%
  filter(feature %in% bacteroides) %>%
  filter(if_any(starts_with("qval_"), ~ !is.na(.x) & .x < 0.05)) %>%
  pull(feature)

# Long format, with the total for the genus
abund <- mb %>%
  rownames_to_column("ID") %>%
  dplyr::select(ID, all_of(bacteroides)) %>%
  mutate(`Bacteroides (total)` = rowSums(across(all_of(bacteroides)))) %>%
  pivot_longer(-ID, names_to = "taxon", values_to = "abundance") %>%
  inner_join(meta, by = "ID") %>%
  mutate(Group = factor(Group, levels = names(group_colors)))

# Panel order: genus total first, then species by mean abundance
species_order <- abund %>%
  filter(taxon %in% sig_species) %>%
  group_by(taxon) %>%
  summarise(mean = mean(abundance)) %>%
  arrange(desc(mean)) %>%
  pull(taxon)

# Line plot: thin lines per mouse, thick line + points for the group mean
plot_lines <- function(dat, ncol) {
  means <- dat %>%
    group_by(taxon, Group, Age_weeks) %>%
    summarise(abundance = mean(abundance), .groups = "drop")
  ggplot(dat, aes(x = Age_weeks, y = abundance, color = Group)) +
    geom_line(aes(group = MouseID), alpha = 0.35, linewidth = 0.5) +
    geom_point(alpha = 0.35, size = 1.2) +
    geom_line(data = means, linewidth = 1.3) +
    geom_point(data = means, size = 2.5) +
    facet_wrap(~ taxon, scales = "free_y", ncol = ncol) +
    scale_x_continuous(breaks = c(5, 14, 21, 28)) +
    scale_color_manual(values = group_colors, labels = group_labels, name = NULL) +
    labs(x = "Age (weeks)", y = "Relative abundance (%)") +
    theme_Publication() +
    theme(axis.text = element_text(size = 11),
          axis.title = element_text(size = 12),
          strip.text = element_text(size = 11),
          legend.text = element_text(size = 13))
}

# Genus total
p_total <- plot_lines(filter(abund, taxon == "Bacteroides (total)"), ncol = 1) +
  theme(strip.text = element_text(face = "bold"))
print(p_total)
ggsave(file.path(out_dir, "bacteroides_total_lineplot.png"), p_total,
       width = 5, height = 5, dpi = 300, bg = "white")

# Individual species
p_species <- abund %>%
  filter(taxon %in% species_order) %>%
  mutate(taxon = factor(taxon, levels = species_order)) %>%
  plot_lines(ncol = 4)
print(p_species)
ggsave(file.path(out_dir, "bacteroides_species_lineplot.png"), p_species,
       width = 13, height = 3 * ceiling(length(species_order) / 4) + 1, dpi = 300, bg = "white")

# Group means and SDs per time point
abund %>%
  filter(taxon %in% c("Bacteroides (total)", species_order)) %>%
  group_by(taxon, Group, Age_weeks) %>%
  summarise(n = n(), mean = mean(abundance), sd = sd(abundance), .groups = "drop") %>%
  write.csv(file.path(out_dir, "bacteroides_abundance_summary.csv"), row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
