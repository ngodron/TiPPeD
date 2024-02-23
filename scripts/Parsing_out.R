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

# Sourcing parsing functions ----

source('parsing_DBGWAS.R')
source('parsing_POUTINE.R')
source('parsing_pyseer.R')
source('parsing_treeWAS.R')

## Making GRanges object ----

if (! file.exists(gff_file)) {
  stop("The path to GFF file is not correct, could not create GRanges object.")
}

gff_df <- read_delim(file = gff_file,
                     delim = "\t",
                     escape_double = FALSE,
                     col_names = FALSE,
                     trim_ws = TRUE)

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

# Parsing ----

DBGWAS_df <- parsing_DBGWAS()

POUTINE_df <- parsing_POUTINE()

pyseer_df <- parsing_pyseer(output_dir = output_folder,
                            GRanges_ref = GRanges_annot)

treeWAS_df <- parsing_treeWAS()