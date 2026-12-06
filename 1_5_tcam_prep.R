# Impute microbiome data
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

## Load libraries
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

# Function to impute missing values using the average of the week before and after
impute_missing <- function(x) {
  n <- length(x)
  if (n < 3) return(x)  # If there are less than 3 elements, return as is
  
  for (i in 2:(n - 1)) {
    if (is.na(x[i]) & !is.na(x[i - 1]) & !is.na(x[i + 1])) {
      x[i] <- mean(c(x[i - 1], x[i + 1]), na.rm = TRUE)
    } else if (is.na(x[i]) & !is.na(x[i - 1])){
      x[i] <- x[i - 1] + (x[i - 1] - x[i - 2])
      if(x[i] < 0) x[i] <- x[i - 1]
    }
  }
  return(x)
}

# Open data
df <- readRDS("r_out/filtered_microbiome_data.RDS")
names(df)
microbiome_cols <- names(df)[11:(ncol(df))]
microbiome_var <- "Akkermansia muciniphila"
if (!(microbiome_var %in% microbiome_cols)) stop("Akkermansia muciniphila not found in microbiome columns.")
head(microbiome_cols); tail(microbiome_cols)

# Pivot to long format for imputation
dftot_long <- df %>%
  pivot_longer(., cols = all_of(microbiome_cols), names_to = "microbe", values_to = "abundance") %>%
  arrange(MouseID, Age_weeks, microbe) %>%
  mutate(Age_weeks = fct_inorder(as.factor(Age_weeks)), 
         MouseID = fct_inorder(as.factor(MouseID))) 

# Apply the imputation function to each microbiome variable
dftot_long_imputed <- dftot_long %>%
  group_by(MouseID, microbe) %>%
  # Fix #2: order within each MouseID-microbe group before imputation.
  arrange(Age_weeks, .by_group = TRUE) %>%
  mutate(abundance = impute_missing(abundance)) %>%
  ungroup()

# And pivot back to wide format
df_imputed_wide <- dftot_long_imputed %>%
  pivot_wider(names_from = microbe, values_from = abundance) %>%
  select(ID, MouseID, Age_weeks, Group, all_of(microbiome_cols)) %>%
  mutate(ID = case_when(is.na(ID) ~ str_c("I", row_number()), 
                        .default = ID))

# Filter out timepoint 28 weeks
df_imputed_wide <- df_imputed_wide %>% filter(Age_weeks %in% c(5, 14, 21))
## This filter is applied last so that the timepoints could still be used to impute neigbouring timepoints ##
if (any(is.na(df_imputed_wide))) stop("Missing values remain after imputation.")

# Print the resulting data frame and check for 2 mice
df %>% # BEFORE IMPUTATION, including week 28
  filter(MouseID == "2115") %>% 
  select(all_of(microbiome_var), Age_weeks) %>% head(n = 30)
df_imputed_wide %>% # AFTER IMPUTATION
  filter(MouseID == "2115") %>% 
  select(all_of(microbiome_var), Age_weeks, Group) %>% 
  head(n = 8)

df %>% # BEFORE IMPUTATION, including week 28
  filter(MouseID == "1587") %>% 
  select(all_of(microbiome_var), Age_weeks) %>% head(n = 30)
df_imputed_wide %>% # AFTER IMPUTATION
  filter(MouseID == "1587") %>% 
  select(all_of(microbiome_var), Age_weeks, Group) %>% 
  head(n = 8)

# Save the imputed df
write.csv(df_imputed_wide, "r_out/imputed_microbiome_data.csv", row.names = FALSE)
saveRDS(df_imputed_wide, "r_out/imputed_microbiome_data.RDS")

#----------------------------------------------------------------------------
# END
#----------------------------------------------------------------------------
