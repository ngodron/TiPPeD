library(tidyverse)

input_dir <- "/home/nicolas/Work/Kevin_These/2024_Final/GWAS_407_PanSensitive/input/"

data_df <-
  read_tsv("/home/nicolas/Work/Kevin_These/2024_Final/NG_allQC/databases/29112024_database_407.tsv")

pheno_df <- data_df |>
  select(c(sample, Disease)) |>
  mutate(Disease = case_when(Disease == "pulmonary_TB" ~ 0,
                             Disease == "meningitis_TB" ~ 1))

write_tsv(pheno_df,
          file = "/home/nicolas/Work/Kevin_These/2024_Final/GWAS_407_PanSensitive/input/phenotype.tsv",
          col_names = FALSE)

# Checking consistency between map and matrix of variants

variant_map_path <- 
  paste0(input_dir, "variant_map.tsv")

variant_matrix_path <- 
  paste0(input_dir, "variant_matrix.tsv")

map_df <- read_tsv(variant_map_path,
                   col_names = FALSE)

snp_df <- read_tsv(variant_matrix_path,
                   col_names = TRUE)

map_df <-
  map_df[! duplicated(map_df$X1), ]

write_tsv(map_df,
          file = paste0(input_dir, "variant_map2.tsv"))
