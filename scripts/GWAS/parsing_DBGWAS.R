library(tidyverse)


parsing_DBGWAS <- function(dbgwas_df)
{
  # Check if dataframe is empty (special case for randomised iterations where no q-value is less than 1)
  if (nrow(dbgwas_df) == 0) {
    warning("DBGWAS produced no results, returning placeholder dataframe with NA value")
    dbgwas_out <- data.frame(Feature = NA, Pvalue = NA, Tool = "DBGWAS")
    return(dbgwas_out)
  }
  
  # Renaming problematic columns
  names(dbgwas_df)[match('Annotations(sep=~~~)', names(dbgwas_df))] <- 'Annotation' 
  names(dbgwas_df)[match('p-value', names(dbgwas_df))] <- 'Pvalue' 
  
  to_keep <- ! (is.na(dbgwas_df$Annotation)) & !(is.na(dbgwas_df$Pvalue))
  
  dbgwas_df <- dbgwas_df[to_keep, ]
  
  # Testing if df is empty after to_keep filter
  if(sum(! is.na(dbgwas_df[1,])) == 0) {
    dbgwas_out <- data.frame(Feature = NA, Pvalue = NA, Tool = "DBGWAS")
    return(dbgwas_out)
  }
  else {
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
}}
