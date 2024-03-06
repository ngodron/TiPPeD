

library(tidyverse)

Arguments <-
  commandArgs(trailingOnly = TRUE)
print(Arguments)
output_folder <- Arguments[1]
tag <- Arguments[2]
gff_file <- Arguments[3]

parsed_dir <- capture.output(cat(output_folder, '/parsed/', sep = ''))

parsed_paths <- 
  list.files(path = parsed_dir, pattern = '.*parsed', full.names = TRUE)

cat("\nFound ", parsed_paths, '\n')

parsed_list <- sapply(parsed_paths, 
                      read_tsv, 
                      show_col_types = FALSE,
                      simplify = FALSE)

parsed_df <- do.call(what = rbind, args = parsed_list)
rm(list = c('parsed_list', 'parsed_paths', 'parsed_dir'))

max_P <- 0.1
# Combining treeWAS pvalues using their median
print('Combining treeWAS result using their ...')
parsed_df |>
  mutate(Tool = if_else(condition = startsWith(Tool, prefix = 'treeWAS'), true = 'treeWAS', false = Tool)) |> 
  group_by(Feature, Tool) |> 
  mutate(Pvalue = median(Pvalue)) |> 
  dplyr::slice(1) |> 
  identity() -> parsed_df

print('Ranking ...')
parsed_df |>
  filter(Pvalue <= max_P) |> 
  group_by(Tool) |> 
  mutate(Rank = rank(x = Pvalue, ties.method = 'average')) |> 
  group_by(Feature) |>
  mutate(N_tool = n()) |>
  filter(N_tool > 2) |> 
  mutate(Tools = paste0(Tool, collapse = '|')) |>
  mutate(Combn_Rank = mean(Rank) / N_tool) |>
  ungroup() |> 
  identity() -> parsed_df

print('Finalizing')
parsed_df |> 
  group_by(Feature) |> 
  arrange(Pvalue) |>
  slice(1) |> 
  select(Feature, Combn_Rank, Pvalue, N_tool, Tools) |>
  mutate(tag = tag) |>
  identity() -> reduced_df 

out_file <- paste0(output_folder, '/parsed/combined_out.tsv', collapse = '')
write_tsv(x = reduced_df, file = out_file, col_names = TRUE)

out_intermediate_file <- paste0(output_folder, '/temp/combined_full.tsv', collapse = '')
write_tsv(x = parsed_df, file = out_intermediate_file, col_names = TRUE)
