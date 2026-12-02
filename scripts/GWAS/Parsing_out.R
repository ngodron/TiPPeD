library("tidyverse")
library("GenomicRanges")

#General parsing script, used after running tools in Docker and before Interpreting_parsed.R
## WORK IN PROGRESS: Simplification 'from scratch' of parsing_output.R script.

# Argument parsing ----

Arguments <-
  commandArgs(trailingOnly = TRUE)

output_folder <- Arguments[1]
tag <- Arguments[2]
gff_file <- Arguments[3]
map_file <- Arguments[4]

# Sourcing parsing functions ----

source('parsing_DBGWAS.R')
source('parsing_POUTINE.R')
source('parsing_pyseer.R')
source('parsing_treeWAS.R')

## Making GRanges object ----

if (! file.exists(gff_file)) {
  stop("The path to GFF file is not correct, could not create GRanges object.")
}
# call system remove_seq_from_gff.py
gff_df <- read_delim(file = gff_file,
                     delim = "\t",
                     escape_double = FALSE,
                     col_names = FALSE,
                     trim_ws = TRUE, comment = '#')

names(gff_df) <- c('genome','seqnames','type','start','end', 
                   'score', 'strand', 'frame', 'info')

# /!\ Annotation is field 1 of the info column /!\
split_info <- function(str) {
  sapply(str, function(x) str_split(string = x, pattern = '=|;', n = 3)[[1]][2])
}
gff_df$info <- 
  split_info(str = gff_df$info)

Ranges <- 
  IRanges(start = gff_df$start, end = gff_df$end)

GRanges_annot <- 
  GenomicRanges::GRanges(
    seqnames = "TiPPeD",
    ranges = Ranges,
    strand = gff_df$strand,
    genome = gff_df$genome,
    type = gff_df$type,
    name = gff_df$info)

# Loading files ----
map <- read_tsv(map_file, col_names = FALSE)

DBGWAS_df <- read_tsv(file = paste0(output_folder, "/DBGWAS/textualOutput/all_comps_nodes_info.tsv"))
POUTINE_df <- read_tsv(file = paste0(output_folder, "/POUTINE/POUTINE_out"))
pyseer_df <- read_tsv(file = paste0(output_folder, "/pyseer/annotated_", tag, "_kmers.txt"), col_names = FALSE)
treeWAS_term <- read_tsv(file = paste0(output_folder, "/treeWAS/treeWAS_Terminal.tsv"))
treeWAS_simu <- read_tsv(file = paste0(output_folder, "/treeWAS/treeWAS_Simultaneous.tsv"))
treeWAS_subs <- read_tsv(file = paste0(output_folder, "/treeWAS/treeWAS_Subsequent.tsv"))

# Parsing ----

DBGWAS_df <- parsing_DBGWAS(dbgwas_df = DBGWAS_df)

POUTINE_df <- parsing_POUTINE(poutine_df = POUTINE_df,
                              GRanges_ref = GRanges_annot)

pyseer_df <- parsing_pyseer(pyseer_df = pyseer_df,
                            GRanges_ref = GRanges_annot)

treeWAS_term <- parsing_treeWAS(treeWAS_df = treeWAS_term,
                                variant_map = map,
                                GRanges_ref = GRanges_annot)
treeWAS_simu <- parsing_treeWAS(treeWAS_df = treeWAS_simu,
                                variant_map = map,
                                GRanges_ref = GRanges_annot)
treeWAS_subs <- parsing_treeWAS(treeWAS_df = treeWAS_subs,
                                variant_map = map,
                                GRanges_ref = GRanges_annot)

write_tsv(DBGWAS_df,
          file = paste0(output_folder, "/parsed/DBGWAS.parsed"))
write_tsv(POUTINE_df,
          file = paste0(output_folder, "/parsed/POUTINE.parsed"))
write_tsv(pyseer_df,
          file = paste0(output_folder, "/parsed/pyseer.parsed"))
write_tsv(treeWAS_term,
          file = paste0(output_folder, "/parsed/treeWAS_term.parsed"))
write_tsv(treeWAS_simu,
          file = paste0(output_folder, "/parsed/treeWAS_simu.parsed"))
write_tsv(treeWAS_subs,
          file = paste0(output_folder, "/parsed/treeWAS_subs.parsed"))
