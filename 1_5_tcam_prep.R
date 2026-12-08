# Prepare species abundance table for TCAM (weeks 5, 14, 21)
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Load libraries
library(tidyverse)

# Open data (output of 1_1: metadata merged with filtered species, weeks 5-21)
df <- readRDS("r_out/filtered_microbiome_data.RDS")
microbiome_cols <- names(df)[11:ncol(df)] # first 10 columns are metadata
stopifnot("Akkermansia muciniphila" %in% microbiome_cols)

# One row per mouse per week, ordered by mouse and week
df_tcam <- df %>%
  filter(Age_weeks %in% c(5, 14, 21)) %>%
  arrange(MouseID, Age_weeks) %>%
  mutate(Age_weeks = fct_inorder(as.factor(Age_weeks)),
         MouseID = fct_inorder(as.factor(MouseID))) %>%
  select(ID, MouseID, Age_weeks, Group, all_of(microbiome_cols))

# TCAM needs complete trajectories: every mouse has all three weeks
stopifnot(all(table(df_tcam$MouseID) == 3))
if (any(is.na(df_tcam))) stop("Missing values in TCAM input.")

write.csv(df_tcam, "r_out/tcam_input.csv", row.names = FALSE)
saveRDS(df_tcam, "r_out/tcam_input.RDS")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
