# Clean microbiome data ALS project
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Load libraries
library(tidyverse)
library(rio)
library(forcats)

# Function for plots
theme_Publication <- function(base_size=14, base_family="sans") {
  library(grid)
  library(ggthemes)
  library(stringr)
  (theme_foundation(base_size=base_size, base_family=base_family)
    + theme(plot.title = element_text(face = "bold",
                                      size = rel(1.0), hjust = 0.5),
            text = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background = element_rect(colour = NA),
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

# Function to add GenotypePerSex, Sex, and Genotype to the missing samples
add_metadata <- function(mbdata, metadata, metadata_cols) {
  # Keep one metadata row per mouse from the baseline timepoint.
  metadata_subset <- metadata %>%
    filter(Age_weeks == "6 weeks") %>%
    select(MouseID, all_of(metadata_cols)) %>%
    filter(!duplicated(MouseID))
  
  mbdata %>%
    select(-Sex, -Genotype, -GenotypePerSex) %>%
    left_join(metadata_subset, by = "MouseID")
}

# Metadata table
meta <- rio::import("metadata.csv") %>% 
  rename(ID = sample) %>%
  mutate(LowCount = case_when(Final_reads < 1000000 ~ TRUE,
                              .default = FALSE))
lowcountids <- meta$MouseID[which(meta$LowCount == TRUE)]

saveRDS(meta, "r_out/meta_microbiome.RDS")
write.csv(meta, "r_out/meta_microbiome.csv")

# Tidy bracken table
tab <- rio::import("combined_brackenoutput.txt")
tab <- tab %>% 
  dplyr::select(name, taxonomy_lvl, contains("_frac")) %>% 
  filter(taxonomy_lvl == "S") %>% 
  filter(!name %in% c("Homo sapiens", "Mus musculus")) %>% 
  dplyr::select(-taxonomy_lvl) %>% 
  mutate(across(contains("_frac"), ~ (.x / sum(.x)) * 100)) %>% 
  rename_with(~ str_remove(., ".tsv_frac"), 2:ncol(.))
dim(tab) # 56 samples
tab <- tab %>% dplyr::select(-all_of(lowcountids))
names(tab)
dim(tab) # 56 samples
rownames(tab) <- tab$name
tab$name <- NULL
df <- as.data.frame(t(as.matrix(tab)))
head(df)[1:5,1:5]

saveRDS(df, "r_out/microbiome_run.RDS")
write.csv(df, "r_out/microbiome_run.csv")

# Pruning of species
threshold <- 0.05 # 0.05% threshold
min_samples <- 0.1 * nrow(df) # in 10% of samples
species_filter <- apply(df, 2, function(x) sum(x >= threshold) >= min_samples)
df_filtered <- df[, species_filter]
dim(df_filtered) # 189 species and 56 samples

saveRDS(df_filtered, "r_out/microbiome_filtered.RDS")
write.csv(df_filtered, "r_out/microbiome_filtered.csv")

# Plot a bar plot of available samples
## In total per timepoint per group
sample_counts <- meta %>%
  group_by(Group, Age_weeks) %>%
  summarise(count = n()) %>%
  ungroup()
ggplot(sample_counts, aes(x = Age_weeks, y = count, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Number of samples",
       x = "Age (weeks)",
       y = "Number of samples") +
  ggsci::scale_fill_nejm() +
  scale_x_continuous(n.breaks = 8) +
  theme_Publication() +
  theme(legend.title = element_blank())

ggsave("r_out/sample_counts_barplot_run.pdf", width = 10, height = 6)

## Per mouse
sample_counts <- meta %>%
  group_by(MouseID, Age_weeks) %>%
  summarise(count = n(), Group = Group) %>%
  ungroup()
ggplot(sample_counts, aes(x = Age_weeks, y = count, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Number of samples",
       x = "Age (weeks)",
       y = "Number of samples") +
  ggsci::scale_fill_nejm() +
  facet_wrap(~MouseID) +
  theme_Publication() +
  theme(legend.title = element_blank())

ggsave("r_out/sample_counts_barplot_id_run.pdf", width = 15, height = 15)

# Filter mice that are missing more than 2 timepoints
## First make a complete dataset: microbiome and metadata
df_filtered$ID <- rownames(df_filtered)
meta <- meta %>% filter(Age_weeks < 28) %>% droplevels(.) # exclude week 28 as control dont have week 28
all_levels <- levels(meta$Age_weeks)
table(meta$Age_weeks)
dftot <- left_join(meta, df_filtered, by = "ID") # merge metadata with abundance table

## Save the filtered data (no mice with > 2 missing timepoints, ignoring week 28)
saveRDS(dftot, "r_out/filtered_microbiome_data.RDS")
write.csv(dftot, "r_out/filtered_microbiome_data.csv", row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------