library("tidyverse")
library("GenomicRanges")

#General parsing script, used after running tools in Docker and before Interpreting_parsed.R
## WORK IN PROGRESS: Simplification 'from scratch' of parsing_output.R script.

# Argument parsing ----

Arguments <-
  commandArgs(trailingOnly = TRUE)

output_dir <- Arguments[1]
tag <- Arguments[2]
GRanges_dump_file <- Arguments[3]
map <- Arguments[4]

# Test arguments ----

output_dir <- "~/Kevin_These/NICOLAS/GWAS_Runs/231120_GWAS_594/output/"
tag <- "23-11_Men_Spu"
GRanges_dump_file <-
  paste0(output_dir, "../ref/GRanges_H37Rv_inter.dump")
map <-
  paste0(output_dir, "../data/", "tag", ".pseudo.map")

# Functions ----

parsing_treeWAS <- function(dump, test_name) {
  # TODO
}

## Loading GRanges and treeWAS dumps ----

GRanges_ref <- source(GRanges_dump_file)
GRanges_ref <- GRanges_ref$value

GRanges_seqname <- as.character(seqnames(GRanges_ref))[[1]]

### Parsing treeWAS results ----
# Loading dumps

to_parse_treeWAS <- paste0(output_dir, tag, "/treeWAS/")
source(paste0(to_parse_treeWAS, "TREEWAS_terminal.dump"))
source(paste0(to_parse_treeWAS, "TREEWAS_subsequent.dump"))
source(paste0(to_parse_treeWAS, "TREEWAS_simultaneous.dump"))

# Main ----
parsing_treeWAS(dump = Term, test_name = 'terminal')

