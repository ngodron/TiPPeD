parsing_POUTINE <- function(poutine_df, GRanges_ref) {
  
  # Pre-merging feature by position
  poutine_df |>
    rowwise() |> 
    mutate(Pvalue = min(c(pointwise_pvalue_a1, pointwise_pvalue_a2), na.rm = TRUE)) |> 
    arrange(Pvalue) |> 
    ungroup() |> 
    group_by(physical_pos) |> 
    dplyr::slice(1) |>
    ungroup() |> 
    identity() -> poutine_df
  
  curr_seqname <- 
    as.character(seqnames(GRanges_annot)[1])
  
  poutine_GR <- 
    GRanges(seqnames = curr_seqname, 
            ranges = IRanges(start = poutine_df$physical_pos, 
                             end = poutine_df$physical_pos, 
                             names = poutine_df$physical_pos), 
            strand = '*', metadata = poutine_df)
  
  
  poutine_feat <- 
    mergeByOverlaps(query = GRanges_annot, subject = poutine_GR)
  
  out_POUTINE <- 
    data.frame(Feature = poutine_feat$name, 
               Pvalue = poutine_feat$metadata.Pvalue,
               Tool = 'POUTINE') |> 
    arrange(Pvalue) |> 
    group_by(Feature) |> 
    dplyr::slice(1) |> 
    identity() 
  return(out_POUTINE)
}

