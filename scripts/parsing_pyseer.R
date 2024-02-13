library("tidyverse")
library("GenomicRanges")

#General parsing script, used after running tools in Docker and before Interpreting_parsed.R

# Arguments ----
Arguments <-
  commandArgs(trailingOnly = TRUE)

output_dir = Arguments[1]
tag = Arguments[2]
GRanges_dump_file = Arguments[3]
map_file = Arguments[4]

# Testing arguments ----
output_dir <- "./GWAS_Auto/231120_GWAS_594/output/"
tag <- "23-11_Men_Spu"
GRanges_dump_file <- "./GWAS_Auto/231120_GWAS_594/ref/GRanges_H37Rv_inter.dump"
map_file <- paste0("./GWAS_Auto/231120_GWAS_594/data/", tag, ".pseudo.map")

# Reading input files ----
GRanges_ref <- source(GRanges_dump_file)
GRanges_ref <- GRanges_ref$value

GRanges_seqname <- as.character(seqnames(GRanges_ref))[[1]]
map_positions <- read.table(map_file)[, 2]

### Parsing pyseer results ----

inputfile <- paste0(output_dir, tag,"/pyseer/annotated_",tag,"_kmers.txt")
outputfile <- paste0(output_dir, tag,"/pyseer/parsed_pyseer.tsv")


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

pyseer_df <- 
  pyseer_df |>
  mutate(kmer_rank = base::rank(x = pyseer_df$lrt_pvalue, ties.method = "average")) # Indexing kmers by rank


# pyseer_df$gene <-
  # pyseer_df$annot
##
all_genes <- str_split(string = pyseer_df$annot, pattern = ':|;')
pyseer_df$gene <- sapply(all_genes, function(x) x[[3]]) # 3 is first annot, check what this ;;; bs is
pyseer_df$bounds <- sapply(all_genes, function(x) x[[2]])

# keep the best k-mer per gene
pyseer_df |> 
  group_by(gene) |> 
  mutate(n_kmer = n()) |> 
  dplyr::slice(1) |>
  ungroup() |> 
  identity() -> pyseer_df_
##

unique_genes <-
  unique(pyseer_df$gene)

pyseer_df$gene_rank <-
  unlist(lapply(pyseer_df$gene, function(x) {match(x, unique_genes)} ) )

pyseer_df$gene_bounds <- 
  unlist(lapply(pyseer_df$annot, function(x) {str_split(x, pattern = "\\|")[[1]][4]}))

pyseer_df$position_in_gene <- 
  unlist(lapply(pyseer_df$annot, function(x) {str_split(x, pattern = ":")[[1]][2]}))


# This block solves a rare bug : some annotations have multiple ":" characters e.g. "Rv3106|fprA|CDS|3474007-3475377|+|NADPH:adrenodoxin:917-951"
pyseer_df$kmer_start <-
  lapply(pyseer_df$position_in_gene, function(x) {as.integer(str_split(x, pattern = "-")[[1]][1])})
pyseer_df$position_in_gene[which(is.na(pyseer_df$kmer_start))] <- 
  unlist(lapply(pyseer_df$annot[which(is.na(pyseer_df$kmer_start))], function(x) {str_split(x, pattern = ":")[[1]][3]}))

pyseer_df$gene_start <-
  unlist(lapply(pyseer_df$gene_bounds, function(x) {as.integer(str_split(x, pattern = "-")[[1]][1])}))

pyseer_df$kmer_start <-
  unlist(lapply(pyseer_df$position_in_gene, function(x) {as.integer(str_split(x, pattern = "-")[[1]][1])}))
pyseer_df$kmer_end <-
  unlist(lapply(pyseer_df$position_in_gene, function(x) {as.integer(str_split(x, pattern = "-")[[1]][2])}))
if (sum(is.na(pyseer_df$kmer_start)) + sum(is.na(pyseer_df$kmer_end)) == 0) {
  print("No missing data in pyseer kmers' bounds")
}

pyseer_df <- 
  pyseer_df |>
  mutate(kmer_start = kmer_start + gene_start) |>
  mutate(kmer_end = kmer_end + gene_start) |>
  mutate(kmer_position = paste0(kmer_start, "-", kmer_end))

# out_names <-
# c("Kmer_Rank", "Times_mapped", "Sequence", "Gene", "Gene_Rank", "Pvalue", "Effect", "Effect_StdErr", "h2", "Kmer_Position", "Gene_Bounds", "Kmer_in_Gene", "Info", "Tool")

pyseer_out <- 
  pyseer_df[,c("kmer_rank","times_mapped","variant","gene", "gene_rank","lrt_pvalue","beta","beta_stderr","variant_h2","kmer_position", "gene_bounds","position_in_gene","info")]
pyseer_out$Tool <- "pyseer"
names(pyseer_out) <- out_names




# Unlisting columns (Otherwise gene and position_in_gene columns are empty in output .tsv file)
for (col_name in names(pyseer_out)) {
  pyseer_out[,col_name] <- unlist(pyseer_out[,col_name])
}

write_tsv(pyseer_out, file = outputfile)



#return(pyseer_out)
#}