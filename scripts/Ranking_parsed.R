library("tidyverse")
# library("GenomicRanges")

Arguments <-
  commandArgs(trailingOnly = TRUE)

# This script adds information to result tables according to their gene information and sums up results (raw)

tag <- "545_Men-Spu"
output_folder <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/",tag,"/parsed/")
# output_folder <- "D:/RIF_parsed/"

# Gene names
path_ref_H37Rv <- '~/Kevin_These/Current_File/230828_H37Rv_promotor.gff'
ref_H37Rv <- 
  read_tsv(file = path_ref_H37Rv, col_names = FALSE)

ref_H37Rv %>%
  select('X9') %>% 
  mutate(X9 = str_replace(string = X9, 
                     pattern = '^(Locus=Inter_.*?;)(Down|Up)stream(=.*?:)(Down|Up)stream(=.*)', 
                     replacement = '\\1Name=\\2\\3\\4\\5;'))  %>% 
  mutate(locus = str_replace(pattern = '.*Locus=(.*?);.*', replacement = '\\1', string = X9)) %>%
  mutate(Name = str_replace(pattern = '.*Name=(.*?);.*', replacement = '\\1', string = X9)) %>%
  select(-X9) %>%
  identity() -> ref_H37Rv

ref_H37Rv <-
  ref_H37Rv[! duplicated(ref_H37Rv), ]

DBGWAS <- read_tsv(paste0(output_folder, "/parsed_DBGWAS.tsv") )
POUTINE <- read_tsv(paste0(output_folder, "/parsed_POUTINE.tsv"))
pyseer <- read_tsv(paste0(output_folder, "/parsed_pyseer.tsv"))
treeWAS_terminal <- read_tsv(paste0(output_folder, "/parsed_treeWAS_terminal.tsv"))
treeWAS_simultaneous <- read_tsv(paste0(output_folder, "/parsed_treeWAS_simultaneous.tsv"))
treeWAS_subsequent <- read_tsv(paste0(output_folder, "/parsed_treeWAS_subsequent.tsv"))

### Functions

All_together_now <- function() {
  POUTINE$Variant_ID <- as.character(POUTINE$Variant_ID)
  all <- bind_rows(DBGWAS, POUTINE, pyseer, treeWAS_terminal, treeWAS_subsequent, treeWAS_simultaneous)
  return(all)
}

# Adding 'Human-friendly' gene names
Gene_naming <- function(df) {
  df %>% 
    left_join(ref_H37Rv, by = c('Gene' = 'locus')) %>% 
    identity() -> df
  return(df)
}


Gene_ranking <- function(df) { 
  # This function extracts results as 1 rank/gene/tool
  rank_df <- distinct(df, Gene, Gene_Rank, .keep_all = TRUE)[, c("Gene","Gene_Rank","Pvalue","Tool")]
  return(rank_df)
}

Geom_mean <- function(vector) {
  vector <- vector[!is.na(vector)]
  return(exp(mean(log(vector))))
}

Quantile_rank_max <- function(rank_column) {
  return(rank_column/(max(rank_column, na.rm = TRUE)))
}

Geom_treeWAS_ranks <- function() {
  # This function is to be used after Gene_ranking. It sums up all results into one comparative table with gene, rank and tool used.
  
  # First step is to sum up the tree ranks from treeWAS into one before comparing tools with one another
  
  joined_treeWAS <- merge(tree_ter_ranks, tree_sim_ranks, by="Gene") |>
    merge(tree_sub_ranks, by="Gene") #Not the most elegant way. Merges the three dataframes in two steps : 2 then 1
  
  joined_treeWAS <- joined_treeWAS |>
    rowwise() |>
    mutate(Geom_tree_ranks = exp(mean(log(c(Gene_Rank.x, Gene_Rank.y, Gene_Rank))))) |>
    # Corresponding to: Gene_Rank.x = Terminal ; Gene_Rank.y = Simultaneous ; Gene_Rank = Subsequent
    # exp(mean(log(vector))) corresponds to the geometric mean of values in vector
    mutate(Geom_tree_ranks = round(Geom_tree_ranks, digits = 2)) |> 
    rename(Term_Rank = Gene_Rank.x, Simu_Rank = Gene_Rank.y, Subs_Rank = Gene_Rank) |>
    rename(Term_Pvalue = Pvalue.x, Simu_Pvalue = Pvalue.y, Subs_Pvalue = Pvalue) |> 
    ungroup() |> 
    mutate(Tool = "treeWAS_joined") |>
    arrange(Geom_tree_ranks) |>
    mutate(Gene_Rank = rank(Geom_tree_ranks, ties.method = 'min', na.last = "keep")) |> 
    select(Gene, Gene_Rank, Geom_tree_ranks, Tool, Term_Rank, Term_Pvalue, Simu_Rank, Simu_Pvalue, Subs_Rank, Subs_Pvalue) |> 
    filter(! is.na(Gene))
  
  return(joined_treeWAS)
}


Summary_ranks <- function() {
  # Making a function to sum up all scores, taking first 10/15 hits of each
  all_ranks <- DBGWAS_ranks |> 
    full_join(POUTINE_ranks, by = "Gene") |>
    full_join(pyseer_ranks, by = "Gene") |>
    full_join(treeWAS_ranks, by = "Gene") |> 
    select(Gene, Gene_Rank.x, Gene_Rank.y, Gene_Rank.x.x, Gene_Rank.y.y)
  
  all_ranks <- Gene_naming(all_ranks)
  
  all_ranks <- Res_columns(all_ranks)
  
  all_ranks <- all_ranks |>
    ungroup() |> 
    rename(Gene_Rank_DBGWAS = Gene_Rank.x, Gene_Rank_POUTINE = Gene_Rank.y, Gene_Rank_pyseer = Gene_Rank.x.x, Gene_Rank_treeWAS = Gene_Rank.y.y) |>
    mutate(Quantile_DBGWAS = Quantile_rank_max(Gene_Rank_DBGWAS)) |> 
    mutate(Quantile_POUTINE = Quantile_rank_max(Gene_Rank_POUTINE)) |>
    mutate(Quantile_pyseer = Quantile_rank_max(Gene_Rank_pyseer)) |>
    mutate(Quantile_treeWAS = Quantile_rank_max(Gene_Rank_treeWAS)) |>
    
    rowwise() |>
    mutate(Geom_rank = Geom_mean(c(Gene_Rank_DBGWAS, Gene_Rank_POUTINE, Gene_Rank_pyseer, Gene_Rank_treeWAS))) |>
    mutate(Geom_rank = round(Geom_rank, digits = 1)) |>
    mutate(Geom_quantile = Geom_mean(c(Quantile_DBGWAS, Quantile_POUTINE, Quantile_pyseer, Quantile_treeWAS))) |> 
  
    mutate(Number_of_tools = sum(!is.na(c(Gene_Rank_DBGWAS, Gene_Rank_POUTINE, Gene_Rank_pyseer, Gene_Rank_treeWAS)))) |>
    mutate(Consensus_div = Geom_quantile / Number_of_tools) |>
    mutate(Consensus_pow = Geom_quantile ^ Number_of_tools) |>
    arrange(Consensus_pow) |>
    select(! c(RifR, MDR, XDR, AllR)) |>
    # select(Gene, Number_of_tools, Geom_rank, Gene_Rank_DBGWAS, Gene_Rank_POUTINE, Gene_Rank_pyseer, Gene_Rank_treeWAS, Res, Res_Odd) |> 
    identity()
    
    all_ranks <- all_ranks[all_ranks$Number_of_tools != 0, ]
    all_ranks$Consensus_Rank = rank(all_ranks$Consensus_pow, ties.method = 'min')
    return(all_ranks)
}

Copy_good_ranks <- function(df) {
  df <- df |>
    mutate(Gene_Rank.x = Gene_Rank.y) |> 
    select(-c(Gene_Rank.y, Pvalue.y, Tool.y)) |> 
    rename(Gene_Rank=Gene_Rank.x, Pvalue=Pvalue.x, Tool=Tool.x)
  return(df)
}



### Correlation score (Kendall's Tau-b) between Consensus and individual tools for 906_RIF
### Command : cor.test(Output_ranks$Consensus_Rank, Output_ranks$Gene_Rank_TOOL, method="kendall")
### Kendall's rank correlation tau
### alternative hypothesis: true tau is not equal to 0


DBGWAS_ranks <- Gene_ranking(DBGWAS)
DBGWAS_ranks$Gene_Rank <- rank(DBGWAS_ranks$Pvalue, ties.method = 'min', na.last = "keep")
DBGWAS <- merge(DBGWAS,DBGWAS_ranks, by = "Gene")
DBGWAS <- Copy_good_ranks(DBGWAS)
  
# data:  Output_ranks$Consensus_Rank and Output_ranks$Gene_Rank_DBGWAS
# T = 87, p-value = 0.4543
# sample estimates:
#       tau 
# 0.1372549


POUTINE <- rename(POUTINE, Pvalue = Pvalue_binomial)

POUTINE_ranks <- Gene_ranking(POUTINE)
POUTINE_ranks$Gene_Rank <- rank(POUTINE_ranks$Pvalue, ties.method = 'min', na.last = "keep")
POUTINE <- merge(POUTINE,POUTINE_ranks, by = "Gene")
POUTINE <- Copy_good_ranks(POUTINE)

# data:  Output_ranks$Consensus_Rank and Output_ranks$Gene_Rank_POUTINE
# z = 45.193, p-value < 2.2e-16
# sample estimates:
#       tau 
# 0.5781665


pyseer_ranks <- Gene_ranking(pyseer)
pyseer_ranks$Gene_Rank <- rank(pyseer_ranks$Pvalue, ties.method = 'min', na.last = "keep")
pyseer <- merge(pyseer,pyseer_ranks, by = "Gene")
pyseer <- Copy_good_ranks(pyseer)

# data:  Output_ranks$Consensus_Rank and Output_ranks$Gene_Rank_pyseer
# z = 44.301, p-value < 2.2e-16
# sample estimates:
#      tau 
# 0.536939


tree_sim_ranks <- Gene_ranking(treeWAS_simultaneous)
tree_sim_ranks$Gene_Rank <- rank(tree_sim_ranks$Pvalue, ties.method = 'min', na.last = "keep")
treeWAS_simultaneous <- merge(treeWAS_simultaneous,tree_sim_ranks, by = "Gene")
treeWAS_simultaneous <- Copy_good_ranks(treeWAS_simultaneous)

tree_sub_ranks <- Gene_ranking(treeWAS_subsequent)
tree_sub_ranks$Gene_Rank <- rank(tree_sub_ranks$Pvalue, ties.method = 'min', na.last = "keep")
treeWAS_subsequent <- merge(treeWAS_subsequent,tree_sub_ranks, by = "Gene")
treeWAS_subsequent <- Copy_good_ranks(treeWAS_subsequent)

tree_ter_ranks <- Gene_ranking(treeWAS_terminal)
tree_ter_ranks$Gene_Rank <- rank(tree_ter_ranks$Pvalue, ties.method = 'min', na.last = "keep")
treeWAS_terminal <- merge(treeWAS_terminal,tree_ter_ranks, by = "Gene")
treeWAS_terminal <- Copy_good_ranks(treeWAS_terminal)

treeWAS_ranks <- Geom_treeWAS_ranks()

# data:  Output_ranks$Consensus_Rank and Output_ranks$Gene_Rank_treeWAS
# z = 51.831, p-value < 2.2e-16
# sample estimates:
#       tau 
# 0.6544751


treeWAS <- rbind(treeWAS_simultaneous, treeWAS_subsequent, treeWAS_terminal)

Output_all <- All_together_now()
Output_all
Output_ranks <- Summary_ranks()
Output_ranks

Output_ranks %>%
  select(Consensus_Rank, Consensus_pow, Name, Gene, Number_of_tools, everything()) %>% 
  identity() -> Output_ranks

plot(Output_ranks$Consensus_div, 
     Output_ranks$Consensus_pow, 
     col = Output_ranks$Number_of_tools)
plot(Output_ranks$Consensus_div, 
     Output_ranks$Consensus_pow, 
     xlim = c(0,0.1), ylim = c(0,0.1), 
     col = Output_ranks$Number_of_tools)


write_tsv(DBGWAS, paste0(output_folder,"DBGWAS_ranked.tsv"))
write_tsv(POUTINE, paste0(output_folder,"POUTINE_ranked.tsv"))
write_tsv(pyseer, paste0(output_folder,"pyseer_ranked.tsv"))
write_tsv(treeWAS, paste0(output_folder,"treeWAS_ranked.tsv"))
write_tsv(Output_all, paste0(output_folder,"All_outputs.tsv"))

write_tsv(Output_ranks, paste0(output_folder,"All_ranks.tsv"))
