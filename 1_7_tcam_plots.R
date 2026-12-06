# TCAM plots HA-114 project
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Libraries
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(vegan)
library(ggsci)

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
            axis.title = element_text(face = "bold",size = rel(0.8)),
            axis.title.y = element_text(angle=90, vjust =2),
            axis.title.x = element_text(vjust = -0.2),
            axis.text = element_text(size = rel(0.7)),
            axis.text.x = element_text(angle = 0), 
            axis.line = element_line(colour="black"),
            axis.ticks = element_line(),
            panel.grid.major = element_line(colour="#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key = element_rect(colour = NA),
            legend.position = "bottom",
            # legend.direction = "horizontal",
            legend.key.size= unit(0.5, "cm"),
            legend.spacing  = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold"),
            plot.caption = element_text(size = rel(0.5), face = "italic")
    ))
} 


plot_loadings <- function(data, title) {
  data$comp <- data[[2]]
  ggplot(data, aes(x = reorder(X, comp), y = comp)) +
    geom_bar(stat = "identity", 
             fill = c(rep("#E5C494", 10), rep("#E78AC3",10))) +
    coord_flip() +
    labs(title = title, x = "", y = "Loading") +
    theme_Publication() +
    theme(axis.text = element_text(size = 12))
}

## Load data
tcam <- read.csv("r_out/tcam/pythonoutput/df_plot.csv") %>% 
  select(1:17) %>% 
  mutate(Group = fct_relevel(Group, "Control"))
head(tcam)
load <- read.csv("r_out/tcam/pythonoutput/df_loadings.csv")
head(load)
mb <- readRDS("r_out/imputed_microbiome_data.RDS")
meta <- readRDS("r_out/meta_microbiome.RDS")

## PERMANOVAs ##
tcam <- tcam %>% filter(Age_weeks == 5) 
f1n <- names(tcam)[7]
f2n <- names(tcam)[8]

set.seed(1234)
# PERMANOVA for overall group effect
tcam_dist <- tcam %>% select(all_of(c(f1n, f2n))) %>% dist(method = "euclidean")
(permanova_group <- adonis2(tcam_dist ~ Group, data = tcam, permutations = 999, method = "euclidean", by = "term"))

annotation_text <- str_c("p = ", permanova_group$`Pr(>F)`[1])

### TCAM plot ###
plot_tcam <- ggplot(data = tcam, aes(x = .data[[f1n]], y = .data[[f2n]], 
                                     color = Group, fill = Group)) +
  #stat_ellipse(geom = "polygon", alpha = 0.3) +
  geom_point(size = 5) +
  ggtitle('TCAM') +
  scale_color_manual(name = "Group",
                     values = c("Control" = "#E5C494", "HA114" = "#E78AC3"),
                     labels = c("Control" = "Water-treated", "HA114" = "HA114-treated")) +
  scale_fill_manual(name = "Group",
                    values = c("Control" = "#E5C494", "HA114" = "#E78AC3"),
                    labels = c("Control" = "Water-treated", "HA114" = "HA114-treated")) +
  labs(x=str_c(str_replace(f1n, "[.]", " "), "%"),
       y=str_c(str_replace(f2n, "[.]", " "), "%")) +
  annotate("text", x = -Inf, y = Inf, 
           label = annotation_text,
           hjust = -0.1, vjust = 1, 
           size = 5) +
  theme_Publication() +
  theme(axis.title = element_text(size = 12),
        axis.text = element_text(size = 12),
        legend.text = element_text(size = 14))

print(plot_tcam)

ggsave("r_out/tcam/f1f2_scatter.png", plot_tcam, device = "png",bg = "white", 
       height = 6, width = 5, units = "in", dpi = 300)


## Loading of component plots ##
head(load)
names(load)[1:10]
last <- nrow(load)
min10 <- last - 9
f1 <- load %>% select(X, all_of(f1n)) %>% arrange(-.data[[f1n]])
f1 <- f1[c(1:10, min10:last),]
f2 <- load %>% select(X, all_of(f2n)) %>% arrange(-.data[[f2n]])
f2 <- f2[c(1:10, min10:last),]

(f1plot <- plot_loadings(f1, "TCAM F1"))
ggsave("r_out/tcam/loading_pc1.png", f1plot, device = "png",bg = "white", 
       height = 6, width = 5, units = "in", dpi = 300)

(f2plot <- plot_loadings(f2, "TCAM F2"))
ggsave("r_out/tcam/loading_pc2.png", f2plot, device = "png",bg = "white", 
       height = 7, width = 8, units = "in", dpi = 300)

## Lineplots ##
f1 <- load %>% select(X, all_of(f1n)) %>% arrange(-.data[[f1n]])
f1 <- f1[c(1:6, (last-5):last),]
pseudocounts <- mb %>%  select(any_of(f1$X)) %>%
  summarise(across(everything(), ~ min(.x[.x > 0], na.rm = TRUE) / 2))
mbsel <- mb %>% ungroup(.) %>% select(any_of(f1$X), ID, Group, Age_weeks) %>%
  mutate( across(f1$X, ~log10(.x + pseudocounts[[cur_column()]]))
  ) %>%
  rename_at(c(f1$X), ~str_remove(.x, " \\(.*\\)$"))

means_ses <- mbsel %>% # Calculate means and standard deviations per Genotype
  group_by(Group, Age_weeks) %>%
  summarise(across(1:12, list(mean = ~mean(.x, na.rm = TRUE), 
                              se = ~(sd(.x, na.rm = TRUE) / sqrt(n())))))
means_ses

means_ses_long <- means_ses %>% # to long format for plotting
  pivot_longer(cols = c(-Group, -Age_weeks), 
               names_to = c("microbe", ".value"), names_sep = "_")
mbsel_long <- mbsel %>%
  pivot_longer(cols = c(-ID, -Group, -Age_weeks), 
               names_to = "microbe", values_to = "value")

order <- c("Mucispirillum schaedleri", "Helicobacter hepaticus", "Clostridium sp. C45",
           "Blautia coccoides", "Enterocloster bolteae", "Blautia pseudococcoides",
           "Duncaniella sp. C9", "Turicibacter faecis",
           "Leptogranulimonas caecicola", "Akkermansia muciniphila", "Ligilactobacillus murinus",
           "Lacticaseibacillus rhamnosus")

means_ses_long$microbe <- factor(means_ses_long$microbe, levels = order)
mbsel_long$microbe <- factor(mbsel_long$microbe, levels = order)

group_lineplots <- ggplot(means_ses_long, aes(x = Age_weeks, y = mean, 
                                              group = Group, color = Group)) +
  geom_line() +
  geom_point(size = 0.5) +
  geom_jitter(data = mbsel_long, aes(x = Age_weeks, y = value, color = Group),
              width = 0.1, alpha = 0.7) +
  scale_color_manual(values = c("Control" = "#E5C494", "HA114" = "#E78AC3"),
                     labels = c("Control" = "Water-treated", "HA114" = "HA114-treated")) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  labs(title = "Abundance over time: Water-treated vs HA114-treated",
       x = "Age (weeks)",
       y = "log10(relative abundance)") +
  facet_wrap(~ microbe, scales = "free", nrow = 5) +
  theme_Publication() +
  theme(strip.text = element_text(size = 10))

print(group_lineplots)

ggsave("r_out/tcam/lineplots_abundance.png", group_lineplots, device = "png",bg = "white", 
       height = 11, width = 8, units = "in", dpi = 300)

# for A mucin, L. rham, and L murinus only as supp

selected_microbes <- c(
  "Akkermansia muciniphila", 
  "Ligilactobacillus murinus",
  "Lacticaseibacillus rhamnosus"
)

means_filtered <- means_ses_long %>%
  dplyr::filter(microbe %in% selected_microbes)

raw_filtered <- mbsel_long %>%
  dplyr::filter(microbe %in% selected_microbes)

group_lineplots_2 <- ggplot(means_filtered, aes(x = Age_weeks, y = mean, group = Group, color = Group)) +
  geom_jitter(
    data = raw_filtered, 
    aes(x = Age_weeks, y = value, color = Group),
    width = 0.1, alpha = 0.7, inherit.aes = FALSE
  ) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_point(size = 1.5) +
  scale_color_manual(
    values = c("Control" = "#E5C494", "HA114" = "#E78AC3"),
    labels = c("Control" = "Water-treated", "HA114" = "HA114-treated")
  ) +
  labs(
    title = "Abundance over time: HA114-treated vs Water-treated",
    x = "Age (weeks)",
    y = expression(log[10]*"(relative abundance)")
  ) +
  facet_wrap(~ microbe, scales = "free_y", ncol = 3) +
  theme_Publication() +
  theme(strip.text = element_text(size = 12, face = "italic"),
        legend.text = element_text(size = 14))

print(group_lineplots_2)

ggsave("r_out/tcam/lineplots_abundance_sel.png", group_lineplots_2, device = "png",bg = "white", 
       height = 5, width = 10, units = "in", dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------