parsing_pyseer <- function(output_dir, 
                           run_tag, 
                           GRanges_ref) {
  
# Parsing GRanges_ref ----
GRanges_ref <- GRanges_ref$value
GRanges_seqname <- as.character(seqnames(GRanges_ref))[[1]]

### Parsing pyseer results ----
inputfile <- paste0(output_dir, run_tag,"/pyseer/annotated_",run_tag,"_kmers.txt")

# At the moment two issues when running as a function:^
# - impossible to retrieve "problems()" info column 
# - no column renaming of pyseer_out
#parsing_pyseer <- function(inputfile, outputfile) {
pyseer_col_types <-
  c('c',rep('d', 6), 'c')

pyseer_df <- 
  read_tsv(file = inputfile, col_names = FALSE, col_types = pyseer_col_types)

pyseer_names <-
  c("variant", "af", "filter_pvalue", "lrt_pvalue", "beta", "beta_stderr", "variant_h2", "notes_annotation")
names(pyseer_df) <- pyseer_names

pyseer_df$info <-
  str_replace(
    pattern = '^(.*)\t.*',
    replacement = '\\1',
    string = pyseer_df$notes_annotation
  )

pyseer_df$info <-
  if_else(
    condition = str_detect(string = pyseer_df$info, pattern = ';'),
    true = NA_character_,
    false = pyseer_df$info
  )

pyseer_df <-
  pyseer_df |> 
    mutate(annot = str_replace(string = notes_annotation, 
                             pattern = '.*\t', 
                             replacement = ''))
pyseer_df$notes_annotation <- NULL

multiple_map <-
 str_count(string = pyseer_df$annot, 
            pattern = ',') > 0 # each hit is sep by a comma ','

# K-mer with multiple mapping are culled 
pyseer_df <- 
  pyseer_df[! multiple_map, ]

pyseer_df <- 
  pyseer_df[order(pyseer_df$lrt_pvalue), ] # Sorting by ascending lrt_pvalue

##
all_genes <- str_split(string = pyseer_df$annot, pattern = ':|;')
# from pyseer doc: "Chromosome:pos-pos;upstream;in;downstream" 4 is "in"
pyseer_df$gene <- sapply(all_genes, function(x) x[[4]]) 


# keep the best k-mer per gene
pyseer_df |> 
  group_by(gene) |> 
  mutate(n_kmer = n()) |> 
  dplyr::slice(1) |> # keeping the smallest lrt p-value for each gene
  ungroup() |> 
  mutate(Tool = 'pyseer') |> 
  select(Gene, lrt_pvalue, Tool) |>
  identity() -> pyseer_df_out

names(pyseer_df_out) <- c('Feature', 'Pvalue', 'Tool')

return(pyseer_df_out)
}
