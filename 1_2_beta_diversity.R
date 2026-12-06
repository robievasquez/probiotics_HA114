# Beta diversity plots ALS project
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Libraries
library(phyloseq)
library(vegan)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(ggsci)
library(doParallel)
registerDoParallel(8)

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
            legend.spacing = unit(0, "cm"),
            # legend.title = element_text(face="italic"),
            plot.margin=unit(c(10,5,5,5),"mm"),
            strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
            strip.text = element_text(face="bold"),
            plot.caption = element_text(size = rel(0.5), face = "italic")
    ))
}

pairwise_adonis2 <- function(distance_matrix, grouping, permutations = 999) {
  group_factor <- as.factor(grouping)
  group_levels <- levels(group_factor)
  comparisons <- combn(group_levels, 2, simplify = FALSE)
  
  bind_rows(lapply(comparisons, function(comp) {
    keep <- group_factor %in% comp
    dsub <- as.dist(as.matrix(distance_matrix)[keep, keep])
    dfsub <- data.frame(group = droplevels(group_factor[keep]))
    
    set.seed(12345)
    ad <- adonis2(dsub ~ group, data = dfsub, permutations = permutations)
    
    tibble(
      Comparison = paste(comp, collapse = "_"),
      Df = as.numeric(ad$Df[1]),
      SumOfSqs = as.numeric(ad$SumOfSqs[1]),
      R2 = as.numeric(ad$R2[1]),
      F = as.numeric(ad$F[1]),
      pvalue = as.numeric(ad$`Pr(>F)`[1])
    )
  }))
}

## Load data
mb <- readRDS("r_out/microbiome_run.RDS")
df <- readRDS("r_out/meta_microbiome.RDS") %>%
  {
    if ("sample" %in% names(.)) rename(., ID = sample) else .
  }
head(mb)[1:5,1:5]
rowSums(mb)

bray <- vegan::vegdist(mb, method = 'bray')
pcoord <- ape::pcoa(bray, correction = "cailliez")
str(pcoord$values)
expl_variance_bray <- pcoord$values$Rel_corr_eig * 100
head(expl_variance_bray)
dbray <- pcoord$vectors[, c('Axis.1', 'Axis.2')]
dbray <- as.data.frame(dbray)
dbray$ID <- rownames(dbray)
dbray <- left_join(dbray, df, by = 'ID') # add metadata / covariates

braypertimepoint_mice <- function(timepoint, df = dbray, tab = mb) {
  set.seed(12345)
  dfsel <- df %>% filter(Age_weeks == timepoint)
  bray <- vegan::vegdist(tab[rownames(tab) %in% dfsel$ID,], method = 'bray')
  return(adonis2(bray ~ Group, data = dfsel, , by = "term"))
}

extract_bray_stats <- function(timepoint) {
  ad <- braypertimepoint_mice(timepoint = timepoint)
  tibble(
    Age_weeks = timepoint,
    R2 = ad$R2[1],
    pvalue = ad$`Pr(>F)`[1]
  )
}

res <- bind_rows(
  extract_bray_stats(5),
  extract_bray_stats(14),
  extract_bray_stats(21)
)
print(res)

fac_lab <- as_labeller(c("5" = "Week 5", "14" = "Week 14", "21" = "Week 21"))

# Week 14 and 21 only
plot_bray <- dbray %>%
  filter(Age_weeks %in% c(5, 14, 21)) %>%
  ggplot(aes(Axis.1, Axis.2)) +
  geom_point(aes(color = Group), size = 3, alpha = 0.7) + 
  xlab(paste0('PCo1 (', round(expl_variance_bray[1], digits = 1),'%)')) +
  ylab(paste0('PCo2 (', round(expl_variance_bray[2], digits = 1),'%)')) +
  facet_wrap(~Age_weeks, nrow=1, ncol=3, labeller=fac_lab) +
  stat_ellipse(geom = "polygon", aes(color = Group, fill = Group), type = "norm",
               alpha = 0.1, linewidth = 1.0) +   
  scale_color_manual(values = c("Control" = "#E5C494",
                                "HA114" = "#E78AC3"),
                     labels = c("Control" = "Water-treated", "HA114" = "HA-114-treated")) +
  scale_fill_manual(values = c("Control" = "#E5C494",
                               "HA114" = "#E78AC3"), guide = "none") +
  theme_Publication() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 14),
        strip.text = element_text(size = 12),
        legend.position = "bottom") +
  labs(color = "", fill = "", title = "Beta diversity: HA-114 vs Water") +
  geom_text(data = res %>% filter(Age_weeks %in% c(5, 14, 21)),
            aes(x = -Inf, y = 0.50,
          label = paste0("R\u00b2 = ", round(R2, 3),
                   ", p = ", round(pvalue, 3))),
            hjust = -0.1, vjust = 1.1, size = 5, inherit.aes = FALSE)

print(plot_bray)

## Save the plot
ggsave("r_out/bdiv_bray_5_14_21.png", plot = plot_bray, device = "png", bg = "white", create.dir = TRUE,
       height = 5, width = 10, units = "in", dpi = 300)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------