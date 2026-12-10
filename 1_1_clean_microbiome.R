# Clean metadata and species abundance data (HA-114 study)

## Load libraries
library(tidyverse)
library(rio)

dir.create("r_out", showWarnings = FALSE)

# Metadata table
meta <- rio::import("data/metadata.csv") %>%
  rename(ID = sample) %>%
  mutate(LowCount = case_when(Final_reads < 1000000 ~ TRUE,
                              .default = FALSE))
lowcountids <- meta$ID[which(meta$LowCount == TRUE)]

saveRDS(meta, "r_out/meta_microbiome.RDS")
write.csv(meta, "r_out/meta_microbiome.csv")

# Tidy bracken table: species level, host reads and contaminants removed,
# relative abundance in %. Ralstonia is a common reagent/kit contaminant; here it
# is found only in samples L9-L24 (one processing batch).
tab <- rio::import("data/combined_brackenoutput.txt")
tab <- tab %>%
  dplyr::select(name, taxonomy_lvl, contains("_frac")) %>%
  filter(taxonomy_lvl == "S") %>%
  filter(!name %in% c("Homo sapiens", "Mus musculus")) %>%
  filter(!str_detect(name, "^Ralstonia ")) %>%
  dplyr::select(-taxonomy_lvl) %>%
  mutate(across(contains("_frac"), ~ (.x / sum(.x)) * 100)) %>%
  rename_with(~ str_remove(., ".tsv_frac"), 2:ncol(.))
tab <- tab %>% dplyr::select(-all_of(lowcountids))
dim(tab) # 56 samples
rownames(tab) <- tab$name
tab$name <- NULL
df <- as.data.frame(t(as.matrix(tab)))

saveRDS(df, "r_out/microbiome_run.RDS")
write.csv(df, "r_out/microbiome_run.csv")

# Pruning of species: >= 0.05% abundance in >= 10% of samples
threshold <- 0.05
min_samples <- 0.1 * nrow(df)
species_filter <- apply(df, 2, function(x) sum(x >= threshold) >= min_samples)
df_filtered <- df[, species_filter]
dim(df_filtered) # 56 samples

saveRDS(df_filtered, "r_out/microbiome_filtered.RDS")
write.csv(df_filtered, "r_out/microbiome_filtered.csv")

# Merge metadata and filtered abundances for TCAM (weeks 5, 14, 21;
# week 28 is excluded because water-treated mice have no week 28 samples)
df_filtered$ID <- rownames(df_filtered)
meta <- meta %>% filter(Age_weeks < 28)
dftot <- left_join(meta, df_filtered, by = "ID")

saveRDS(dftot, "r_out/filtered_microbiome_data.RDS")
write.csv(dftot, "r_out/filtered_microbiome_data.csv", row.names = FALSE)

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
