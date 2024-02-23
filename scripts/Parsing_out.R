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

source(parsing_DBGWAS.R)
source(parsing_POUTINE.R)
source(parsing_pyseer.R)
source(parsing_treeWAS.R)

## Making GRanges object ----

if (! file.exists(gff_file)) {
  stop("The path to GFF file is not correct, could not create GRanges object.")
}

gff_df <- read_delim(file = gff_file,
                     delim = "\t",
                     escape_double = FALSE,
                     col_names = FALSE,
                     trim_ws = TRUE)

names(gff_df) <- c('genome','seqnames','type','start','end', 'score', 'strand','frame','info')

# /!\ User should pay caution to use the name "gene=" for the corresponding field in info column /!\
gff_df$info <- str_remove(gff_df$info, pattern = "(gene=)")
gff_df$info <- str_remove(gff_df$info, pattern = "(;.*)")
names(gff_df)[9] <- "gene"

gff_df <- as.data.frame(gff_df)

Ranges <- IRanges(start = gff_df[,'start'], end = gff_df[,'end'])

GRanges_annot <- 
  GenomicRanges::GRanges(
    seqnames = "TiPPeD",
    ranges = Ranges,
    strand = gff_df[,'strand'],
    genome = gff_df[,'genome'],
    type = gff_df[,'type'],
    name = gff_df[,'gene'])

# Parsing ----

# DBGWAS_df <- parsing_DBGWAS()

# POUTINE_df <- parsing_POUTINE()

pyseer_df <- parsing_pyseer(output_dir = output_folder,
                            run_tag = tag,
                            GRanges_ref = GRanges_annot)

# treeWAS_df <- parsing_treeWAS()