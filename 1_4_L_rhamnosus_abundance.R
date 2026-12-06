## Boxplots for L. rhamnosus abundance over time

# Load libraries
library(tidyverse)
library(ggpubr)
library(ggtext)
library(ggsci)
library(rstatix)
library(rmarkdown)

# Set seeds
set.seed(1234)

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
            axis.text.x = element_text(angle = 0),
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
            strip.text = element_text(face = "bold"),
            plot.caption = element_text(size = rel(0.5), face = "italic")
    ))
}

# Set wd
# Set to project dir

# Get data
mb <- readRDS("r_out/microbiome_run.RDS")
head(mb)[1:5,1:5]

df <- readRDS("r_out/meta_microbiome.RDS") %>%
  {
    if ("sample" %in% names(.)) rename(., ID = sample) else .
  }
head(df)

# Prepare the data for plotting
mb.lr <- mb %>%
  rownames_to_column("ID") %>%
  select(ID, `Lacticaseibacillus rhamnosus`) %>%
  left_join(df, by = "ID") 
dim(mb.lr)

# Keep the three study time points
mb.lr <- mb.lr %>%
  filter(Age_weeks %in% c(5, 14, 21)) 
dim(mb.lr)

# Plot the data
facet_lab <- as_labeller(c("5" = "Week 5", "14" = "Week 14", "21" = "Week 21"))

plot_box_lr <- ggplot(mb.lr, aes(x = Group, y = `Lacticaseibacillus rhamnosus`, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.4) +
  geom_jitter(width = 0.2, alpha = 0.5, height = 0) +
  facet_wrap(~Age_weeks, labeller=facet_lab, nrow = 1) +
  theme_Publication() +
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_blank(),
        axis.title = element_text(size = 12, face = "bold"),
        strip.text = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 14),
        plot.title = element_text(face = "bold.italic"),
        legend.position = "bottom") +
  labs(title = "Lacticaseibacillus rhamnosus",
      y = "relative abundance",
       x = "Group") +
  scale_fill_manual(values = c("Control" = "#E5C494",
                                "HA114" = "#E78AC3"),
                     labels = c("Control" = "Water-treated", "HA114" = "HA-114-treated"))

print(plot_box_lr)

# Save the plot
ggsave("r_out/lrhamnosus.png", plot_box_lr, device = "png", units = "in", bg = "white",
       height = 5, width = 5, dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
