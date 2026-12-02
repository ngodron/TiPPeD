library(tidyverse)


parsing_DBGWAS <- function(dbgwas_df)
{
  
  # Renaming problematic columns
  names(dbgwas_df)[match('Annotations(sep=~~~)', names(dbgwas_df))] <- 'Annotation' 
  names(dbgwas_df)[match('p-value', names(dbgwas_df))] <- 'Pvalue' 
  
  to_keep <- ! (is.na(dbgwas_df$Annotation)) & !(is.na(dbgwas_df$Pvalue))
  
  dbgwas_df <- dbgwas_df[to_keep, ]
  
  dbgwas_df |> 
    separate_longer_delim(cols = Annotation, delim = '~~~') |> 
    arrange(Pvalue) |> 
    group_by(Annotation) |> 
    dplyr::slice(1) |>
    ungroup() |> 
    identity() -> dbgwas_df_filt
  
  split_annot <- function(str) {
    sapply(str, function(x) str_split(string = x, pattern = '\\|')[[1]][1])
  }
  
  dbgwas_df_filt |> 
    rowwise() |> 
    mutate(Feature = split_annot(Annotation)) |>
    mutate(Tool = 'DBGWAS') |>
    select(Feature, Pvalue, Tool) |> 
    identity() -> dbgwas_out
  
  return(dbgwas_out)
}
