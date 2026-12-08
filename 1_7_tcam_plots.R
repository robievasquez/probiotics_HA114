# TCAM plots HA-114 project - Figure 5F-G, Supplementary Fig. 15
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Libraries
library(tidyverse)
library(vegan)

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

## Load data (TCAM output of 1_6_tcam.py; column names like "F1:16.31%")
tcam <- read.csv("r_out/tcam/pythonoutput/df_plot.csv", check.names = FALSE) %>%
  mutate(Group = fct_relevel(Group, "Control"))
load <- read.csv("r_out/tcam/pythonoutput/df_loadings.csv", check.names = FALSE)
names(load)[1] <- "X"
mb <- readRDS("r_out/tcam_input.RDS")

f1n <- grep("^F1:", names(tcam), value = TRUE)
f2n <- grep("^F2:", names(tcam), value = TRUE)

## PERMANOVA on the first two TCAM factors (one row per mouse) ##
tcam <- tcam %>% filter(Age_weeks == 5)
set.seed(1234)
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
  labs(x = str_replace(f1n, ":", " "),
       y = str_replace(f2n, ":", " ")) +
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


## Loadings of TCAM factor 1: top 10 highest and lowest (Figure 5G) ##
last <- nrow(load)
f1 <- load %>% select(X, all_of(f1n)) %>% arrange(-.data[[f1n]])
f1 <- f1[c(1:10, (last - 9):last), ]

(f1plot <- plot_loadings(f1, "TCAM F1"))
ggsave("r_out/tcam/loading_pc1.png", f1plot, device = "png", bg = "white",
       height = 6, width = 5, units = "in", dpi = 300)

## Abundance over time of selected F1 species (Supplementary Fig. 15) ##
selected_microbes <- c(
  "Akkermansia muciniphila",
  "Ligilactobacillus murinus",
  "Lacticaseibacillus rhamnosus"
)

# log10 relative abundance with half-minimum pseudocount per species
pseudocounts <- mb %>% select(all_of(selected_microbes)) %>%
  summarise(across(everything(), ~ min(.x[.x > 0], na.rm = TRUE) / 2))
mbsel <- mb %>% ungroup() %>% select(all_of(selected_microbes), ID, Group, Age_weeks) %>%
  mutate(across(all_of(selected_microbes), ~ log10(.x + pseudocounts[[cur_column()]])))

raw_filtered <- mbsel %>%
  pivot_longer(cols = all_of(selected_microbes), names_to = "microbe", values_to = "value")
means_filtered <- raw_filtered %>%
  group_by(Group, Age_weeks, microbe) %>%
  summarise(mean = mean(value, na.rm = TRUE),
            se = sd(value, na.rm = TRUE) / sqrt(n()), .groups = "drop")

set.seed(1234)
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
