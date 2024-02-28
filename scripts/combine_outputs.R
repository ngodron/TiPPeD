# treeWAS counts as three different tools with this method.

library(tidyverse)

Arguments <-
  commandArgs(trailingOnly = TRUE)

output_folder <- Arguments[1]
tag <- Arguments[2]
gff_file <- Arguments[3]

parsed_dir <- capture.output(cat(output_folder, '/parsed/', sep = ''))

parsed_paths <- 
  list.files(path = parsed_dir, pattern = '.*parsed', full.names = TRUE)

parsed_list <- sapply(parsed_paths, 
                      read_tsv, 
                      show_col_types = FALSE,
                      simplify = FALSE)

parsed_df <- do.call(what = rbind, args = parsed_list)
rm(list = c('parsed_list', 'parsed_paths', 'parsed_dir'))

parsed_df |>
  group_by(Tool) |> 
  mutate(Rank = rank(x = Pvalue, ties.method = 'max')) |> 
  group_by(Feature) |>
  mutate(N_tool = n()) |>
  mutate(Tools = paste0(Tool, collapse = '|')) |> 
  mutate(Combn_Rank = median(Rank) / N_tool) |> 
  ungroup() |> 
  identity() -> parsed_df

parsed_df |> 
  group_by(Feature) |> 
  slice(1) |> 
  select(Feature, Combn_Rank, N_tool, Tools) |>
  arrange(Combn_Rank) |>
  mutate(tag = tag) |>
  identity() -> reduced_df 

out_file <- paste0(output_folder, '/parsed/combined_out.tsv', collapse = '')
write_tsv(x = reduced_df, file = out_file, col_names = TRUE)
