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


full_df <- do.call(what = rbind, args = parsed_list)
# rm(list = c('parsed_list', 'parsed_paths', 'parsed_dir'))
full_df

max_P <- 0.5
min_Tools <- 2

# Combining treeWAS pvalues using their median, filtering out NA feature
print('Combining treeWAS result using their ...')
full_df[! is.na(full_df$Feature), ] |>
  mutate(Tool = if_else(condition = startsWith(Tool, prefix = 'treeWAS'), true = 'treeWAS', false = Tool)) |> 
  group_by(Feature, Tool) |> 
  mutate(Pvalue = median(Pvalue)) |> 
  dplyr::slice(1) |> 
  identity() -> full_df

print('Ranking ...')
full_df |>
  group_by(Tool) |> 
  mutate(Rank = rank(x = Pvalue, ties.method = 'average')) |> 
  mutate(Quantile = Rank/(max(Rank, na.rm = TRUE))) |>
  group_by(Feature) |>
  mutate(N_tool = n()) |>
  mutate(Tools = paste0(Tool, collapse = '|')) |>
  mutate(Prod_Quantiles = prod(Quantile) / N_tool) |>
  filter(Pvalue <= max_P) |> 
  arrange(Pvalue) |>
  slice(1) |>
  ungroup() |>
  identity() -> parsed_df


print('Finalizing')
parsed_df |> 
  group_by(Feature) |>
  filter(Pvalue <= max_P) |> 
  filter(N_tool >= min_Tools) |>
  ungroup() |>
  mutate(Consensus_Rank = rank(x = Prod_Quantiles, ties.method = 'average')) |>
  mutate(Consensus_Quantile = Consensus_Rank/(max(Consensus_Rank, na.rm = TRUE))) |>
  select(Feature, Consensus_Quantile, Consensus_Rank, Prod_Quantiles, Pvalue, N_tool, Tools) |>
  mutate(tag = tag) |>
  arrange(Consensus_Quantile) |>
  identity() -> reduced_df

out_file <- paste0(output_folder, '/parsed/combined_out.tsv', collapse = '')
write_tsv(x = reduced_df, file = out_file, col_names = TRUE)

out_intermediate_file <- paste0(output_folder, '/temp/combined_parsed.tsv', collapse = '')
write_tsv(x = full_df, file = out_intermediate_file, col_names = TRUE)

out_early_file <- paste0(output_folder, '/temp/combined_full.tsv', collapse = '')
write_tsv(x = full_df, file = out_early_file, col_names = TRUE)
