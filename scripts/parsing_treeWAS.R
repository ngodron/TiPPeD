parsing_treeWAS <- function(treeWAS_df, snp_map, GRanges_annot) {

treeWAS_df <- 
  base::merge(treeWAS_df, snp_map, by.x = 'variant', by.y = 'Name')

curr_seqname <- 
  as.character(seqnames(GRanges_annot)[1])

treeWAS_GR <- 
  GRanges(seqnames = curr_seqname, 
          ranges = IRanges(start = treeWAS_df$Pos, 
                           end = treeWAS_df$Pos, 
                           names = treeWAS_df$Pos), 
          strand = '*', metadata = treeWAS_df)

treeWAS_feat <- 
  mergeByOverlaps(query = GRanges_annot, subject = treeWAS_GR)

out_treeWAS <- 
  data.frame(Feature = treeWAS_feat$name, 
             Pvalue = treeWAS_feat$metadata.pvalue,
             Tool = treeWAS_feat$metadata.tool)
return(out_treeWAS)

}  