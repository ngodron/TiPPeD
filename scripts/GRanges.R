# Script to turn a .gff annotation file into a GRanges object

library("tidyverse")
library("GenomicRanges")

Arguments <-
  commandArgs(trailingOnly = TRUE)

input_dir <- Arguments[1]
gff_file <- paste0(input_dir, Arguments[2])
GRanges_dump_output <- Arguments[3]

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

GRanges_to_dump <- 
  GenomicRanges::GRanges(
  seqnames = "TiPPeD",
  ranges = Ranges,
  strand = gff_df[,'strand'],
  genome = gff_df[,'genome'],
  type = gff_df[,'type'],
  name = gff_df[,'gene']
)

dump(c("GRanges_to_dump"),
     file = GRanges_dump_output)
