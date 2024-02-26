parsing_treeWAS <- function(treeWAS_df, variant_map, GRanges_ref) {
  
  names(variant_map) <- c('Name', 'Pos')
  
  treeWAS_df <- 
    base::merge(treeWAS_df, variant_map, by.x = 'variant', by.y = 'Name')
  
  curr_seqname <- 
    as.character(seqnames(GRanges_ref)[1])
  
  treeWAS_GR <- 
    GRanges(seqnames = curr_seqname, 
            ranges = IRanges(start = treeWAS_df$Pos, 
                             end = treeWAS_df$Pos, 
                             names = treeWAS_df$Pos), 
            strand = '*', metadata = treeWAS_df)
  
  treeWAS_feat <- 
    mergeByOverlaps(query = GRanges_ref, subject = treeWAS_GR)
  
  out_treeWAS <- 
    data.frame(Feature = treeWAS_feat$name, 
               Pvalue = treeWAS_feat$metadata.pvalue,
               Tool = treeWAS_feat$metadata.tool) |> 
    arrange(Pvalue) |> 
    group_by(Feature) |> 
    dplyr::slice(1) |> 
    identity()
  
  return(out_treeWAS)
  
}  