# Script to turn a .gff annotation file into a GRanges object

library("tidyverse")
library("GenomicRanges")

Arguments <-
  commandArgs(trailingOnly = TRUE)

input_dir <- Arguments[1]
gff_file <- Arguments[2]
GRanges_dump_output <- Arguments[3]

# gff_file <- "/home/nicolas/2023/GWAS_594_23-08/Xtra-One_Time_Things/230828_H37Rv_promotor.gff"

gff_df <- read_delim(file = gff_file, delim = "\t", escape_double = FALSE, col_names = FALSE, trim_ws = TRUE)

names(gff_df) <- c('genome','seqnames','type','start','end', 'score', 'strand','frame','info')

# /!\ This part retieves name of gene, works for Mycobrowser H37Rv v4, this method is not universal /!\
gff_df$info <- str_remove(gff_df$info, pattern = "(Locus=)")
gff_df$info <- str_remove(gff_df$info, pattern = "(;.*)")
names(gff_df)[9] <- "locus"

gff_df <- as.data.frame(gff_df)

Ranges <- IRanges(start = gff_df[,'start'], end = gff_df[,'end'])

GRanges_to_dump <- 
  GenomicRanges::GRanges(
  seqnames = "Mycobrowser_v4",
  ranges = Ranges,
  strand = gff_df[,'strand'],
  genome = gff_df[,'genome'],
  type = gff_df[,'type'],
  name = gff_df[,'locus']
)

dump(c("GRanges_to_dump"), file = GRanges_dump_file)
