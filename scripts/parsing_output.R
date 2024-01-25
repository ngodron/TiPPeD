library("tidyverse")
library("GenomicRanges")

#General parsing script, used after running tools in Docker and before Interpreting_parsed.R

tag <- "545_Men-Spu"

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
#   BiocManager::install("GenomicRanges", force = TRUE)

GRanges_dump_file <- "/home/nicolas/2023/GWAS_594_23-08/Xtra-One_Time_Things/GRanges_H37Rv_inter.dump"
GRanges_H37Rv <- source(GRanges_dump_file)
GRanges_H37Rv <- GRanges_H37Rv$value

GRanges_seqname <- as.character(seqnames(GRanges_H37Rv))[[1]]


# This script is used to parse outputs from 4 microbial GWAS tools : DBGWAS, POUTINE, pyseer, treeWAS
# into a table with following columns :
# | Gene | Variant_ID | Position | Tool             | p-value | Effect_size |   Info   |
# |------|------------|----------|------------------|---------|-------------|----------|
# | katG | SNP_XXX    | XXX      | treeWAS_terminal | 2e-5    | .0215       | badchisq |
# | rpoB | SNP_YYY    | YYY      | POUTINE          | 6e-5    | .142        |  Firth   |


### Parsing treeWAS results ----
# Loading dumps

to_parse_treeWAS <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag, "/treeWAS/")
system.time({
  source(paste0(to_parse_treeWAS, "TREEWAS_terminal.dump"))
  source(paste0(to_parse_treeWAS, "TREEWAS_subsequent.dump"))
  source(paste0(to_parse_treeWAS, "TREEWAS_simultaneous.dump"))
})

output_treeWAS <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/",tag, "/treeWAS/")

columns_names <-  c("Variant_ID", "Position", "Pvalue", "Effect", "Gene", "Info", "Tool")


## Parsing each test
# Terminal test

Variant_ID <- tibble(names(Term$p.vals))
Position <- sapply(Variant_ID, FUN = function(x) stringr::str_sub(x, 5, -1))
Position <- Position[,1]
Position <- str_remove(string = Position, pattern = "inter_") # To get positions of intergenic SNPs
Position <- str_remove(string = Position, pattern = "_[a-z]*[0-9]*") # To trim "_xxx" from positions when they appear
Position <- as.integer(Position)
# Parses SNP_XXX from fifth character onwards (first number)
Pvalue <- tibble(as.numeric(Term$p.vals))
Effect <- tibble(as.numeric(Term$corr.dat))

treeWAS_terminal <- data.frame(Variant_ID, Position, Pvalue, Effect)

treeWAS_terminal$Gene <- "TBDefined"
treeWAS_terminal$Info <- "None"
treeWAS_terminal$Tool <- "treeWAS_terminal"

names(treeWAS_terminal) <- columns_names

treeWAS_terminal$Pvalue <- replace(treeWAS_terminal$Pvalue,treeWAS_terminal$Pvalue == 0, Term$min.p.value)

Tterm_GRang <- 
  GenomicRanges::GRanges(
  seqnames = GRanges_seqname,
  ranges = IRanges(start = treeWAS_terminal$Position, width = 1),
  strand = "*"
)

Tterm_GRang$Pvalue <- treeWAS_terminal$Pvalue # Adding Pvalues to the GRanges object as metadata

Tterm_merge <- mergeByOverlaps(query = Tterm_GRang, subject = GRanges_H37Rv, ignore.strand = TRUE)

Tterm_nomerge <- subsetByOverlaps(Tterm_GRang, GRanges_H37Rv, invert = TRUE)
Tterm_nomerge_df <- as.data.frame(Tterm_nomerge)

Tterm_gene <- data.frame(as.data.frame(Tterm_merge$Tterm_GRang), Tterm_merge$name)[,c("start","Tterm_merge.name")]
names(Tterm_gene)[1] <- "Position"

# Deletes duplicates, in order not to have repeat lines upon merging with treeWAS_test dataframe
Tterm_gene <- Tterm_gene[! base::duplicated(Tterm_gene$Position),]

treeWAS_terminal <- merge(x = treeWAS_terminal, y = Tterm_gene, by = "Position", all.x=TRUE)
treeWAS_terminal$Gene <- treeWAS_terminal$Tterm_merge.name
treeWAS_terminal <- treeWAS_terminal[order(treeWAS_terminal$Pvalue), 1:7]
treeWAS_terminal$Gene[treeWAS_terminal$Gene == "<NA>"] <- "NA" # Don't know if this is useful
unique_genes <- unique(treeWAS_terminal$Gene)[is.na(unique(treeWAS_terminal$Gene)) == FALSE]
treeWAS_terminal$Gene_Rank <-
  unlist(lapply(treeWAS_terminal$Gene, function(x) {match(x, unique_genes)} ) )
treeWAS_terminal <- treeWAS_terminal[,c("Variant_ID", "Position", "Pvalue", "Effect", "Gene", "Gene_Rank", "Info", "Tool" )]



# # Plots
# a <- ggplot(Tterm_nomerge_df, aes(x=start, y=1)) + geom_jitter(alpha = 0.2) + ylim(0,2) ; a
# 
# b <- ggplot(Tterm_nomerge_df, aes(x=start)) +
#   geom_histogram(binwidth = 20000) +
#   geom_vline(xintercept = 3845500, linetype = 'dashed', colour = 'blue', alpha = 0.3) ; b
# 
# c <- ggplot(Tterm_nomerge_df, aes(x=start)) +
#   xlim(3800000,3880000) +
#   geom_area(stat = "bin", color = "black", fill = "lightblue", alpha = 0.4) +
#   geom_vline(xintercept = 3845500, linetype = 'dashed', colour = 'blue', alpha = 0.3) +
#   geom_rect(aes(xmin = 3843885, xmax= 3844640, ymin = 28, ymax = 30), fill = 'blue') + #Rv3427c
#   geom_rect(aes(xmin = 3847165, xmax= 3847701, ymin = 28, ymax = 30), fill = 'red') ; c #PPE59
# 
# d <- ggplot(Tterm_nomerge_df, aes(x=start, y = 1)) +
#   scale_x_continuous(limits = c(3800000,3880000), name = "Position") +
#   ylim(0,2) +
#   geom_vline(xintercept = 3845500, linetype = 'dashed', colour = 'blue', alpha = 0.3) +
#   geom_jitter(alpha=0.2) ; d



# Simultaneous test

Variant_ID <- tibble(names(Simu$p.vals))
Position <- sapply(Variant_ID, FUN = function(x) stringr::str_sub(x, 5, -1))
Position <- Position[,1]
Position <- str_remove(string = Position, pattern = "inter_") # To get positions of intergenic SNPs
Position <- str_remove(string = Position, pattern = "_[a-z]*[0-9]*") # To trim "_xxx" from positions when they appear
Position <- as.integer(Position)
# Parses SNP_XXX from fifth character onwards (first number)
Pvalue <- tibble(as.numeric(Simu$p.vals))
Effect <- tibble(as.numeric(Simu$corr.dat))

treeWAS_simultaneous <- data.frame(Variant_ID, Position, Pvalue, Effect)

treeWAS_simultaneous$Gene <- "TBDefined"
treeWAS_simultaneous$Info <- "None"
treeWAS_simultaneous$Tool <- "treeWAS_simultaneous"

names(treeWAS_simultaneous) <- columns_names

treeWAS_simultaneous$Pvalue <- replace(treeWAS_simultaneous$Pvalue,treeWAS_simultaneous$Pvalue == 0, Simu$min.p.value)

Tsimu_GRang <- 
  GenomicRanges::GRanges(
    seqnames = GRanges_seqname,
    ranges = IRanges(start = treeWAS_simultaneous$Position, width = 1),
    strand = "*"
  )

Tsimu_GRang$Pvalue <- treeWAS_simultaneous$Pvalue # Adding Pvalues to the GRanges object as metadata

Tsimu_merge <- mergeByOverlaps(query = Tsimu_GRang, subject = GRanges_H37Rv, ignore.strand = TRUE)

Tsimu_nomerge <- subsetByOverlaps(Tsimu_GRang, GRanges_H37Rv, invert = TRUE)
Tsimu_nomerge_df <- as.data.frame(Tsimu_nomerge)

Tsimu_gene <- data.frame(as.data.frame(Tsimu_merge$Tsimu_GRang), Tsimu_merge$name)[,c("start","Tsimu_merge.name")]
names(Tsimu_gene)[1] <- "Position"

# Deletes duplicates, in order not to have repeat lines upon merging with treeWAS_test dataframe
Tsimu_gene <- Tsimu_gene[! base::duplicated(Tsimu_gene$Position),]

treeWAS_simultaneous <- merge(x = treeWAS_simultaneous, y = Tsimu_gene, by = "Position", all.x=TRUE)
treeWAS_simultaneous$Gene <- treeWAS_simultaneous$Tsimu_merge.name
treeWAS_simultaneous <- treeWAS_simultaneous[order(treeWAS_simultaneous$Pvalue), 1:7]
treeWAS_simultaneous$Gene[treeWAS_simultaneous$Gene == "<NA>"] <- "NA" # Don't know if this is useful
unique_genes <- unique(treeWAS_simultaneous$Gene)[is.na(unique(treeWAS_simultaneous$Gene)) == FALSE]
treeWAS_simultaneous$Gene_Rank <-
  unlist(lapply(treeWAS_simultaneous$Gene, function(x) {match(x, unique_genes)} ) )
treeWAS_simultaneous <- treeWAS_simultaneous[,c("Variant_ID", "Position", "Pvalue", "Effect", "Gene", "Gene_Rank", "Info", "Tool" )]



# Subsequent test
  
Variant_ID <- tibble(names(Subs$p.vals))
Position <- sapply(Variant_ID, FUN = function(x) stringr::str_sub(x, 5, -1))
Position <- Position[,1]
Position <- str_remove(string = Position, pattern = "inter_") # To get positions of intergenic SNPs
Position <- str_remove(string = Position, pattern = "_[a-z]*[0-9]*") # To trim "_xxx" from positions when they appear
Position <- as.integer(Position)
# Parses SNP_XXX from fifth character onwards (first number)
Pvalue <- tibble(as.numeric(Subs$p.vals))
Effect <- tibble(as.numeric(Subs$corr.dat))

treeWAS_subsequent <- data.frame(Variant_ID, Position, Pvalue, Effect)

treeWAS_subsequent$Gene <- "TBDefined"
treeWAS_subsequent$Info <- "None"
treeWAS_subsequent$Tool <- "treeWAS_subsequent"

names(treeWAS_subsequent) <- columns_names

treeWAS_subsequent$Pvalue <- replace(treeWAS_subsequent$Pvalue,treeWAS_subsequent$Pvalue == 0, Subs$min.p.value)

Tsubs_GRang <- 
  GenomicRanges::GRanges(
    seqnames = GRanges_seqname,
    ranges = IRanges(start = treeWAS_subsequent$Position, width = 1),
    strand = "*"
  )

Tsubs_GRang$Pvalue <- treeWAS_subsequent$Pvalue # Adding Pvalues to the GRanges object as metadata

Tsubs_merge <- mergeByOverlaps(query = Tsubs_GRang, subject = GRanges_H37Rv, ignore.strand = TRUE)

Tsubs_nomerge <- subsetByOverlaps(Tsubs_GRang, GRanges_H37Rv, invert = TRUE)
Tsubs_nomerge_df <- as.data.frame(Tsubs_nomerge)

Tsubs_gene <- data.frame(as.data.frame(Tsubs_merge$Tsubs_GRang), Tsubs_merge$name)[,c("start","Tsubs_merge.name")]
names(Tsubs_gene)[1] <- "Position"

# Deletes duplicates, in order not to have repeat lines upon merging with treeWAS_test dataframe
Tsubs_gene <- Tsubs_gene[! base::duplicated(Tsubs_gene$Position),]

treeWAS_subsequent <- merge(x = treeWAS_subsequent, y = Tsubs_gene, by = "Position", all.x=TRUE)
treeWAS_subsequent$Gene <- treeWAS_subsequent$Tsubs_merge.name
treeWAS_subsequent <- treeWAS_subsequent[order(treeWAS_subsequent$Pvalue), 1:7]
treeWAS_subsequent$Gene[treeWAS_subsequent$Gene == "<NA>"] <- "NA" # Don't know if this is useful
unique_genes <- unique(treeWAS_subsequent$Gene)[is.na(unique(treeWAS_subsequent$Gene)) == FALSE]
treeWAS_subsequent$Gene_Rank <-
  unlist(lapply(treeWAS_subsequent$Gene, function(x) {match(x, unique_genes)} ) )
treeWAS_subsequent <- treeWAS_subsequent[,c("Variant_ID", "Position", "Pvalue", "Effect", "Gene", "Gene_Rank", "Info", "Tool" )]



# Cleaning and Exporting treeWAS tables

for (tool_df in c(treeWAS_terminal, treeWAS_subsequent, treeWAS_simultaneous)) {
  for (col_name in names(tool_df)) {
    tool_df[,col_name] <- unlist(tool_df[,col_name])
  }
  names(tool_df)[2] = "Position" # Should be useless now
  tool_df <-
    data.frame(lapply(tool_df, as.character), stringsAsFactors=FALSE)
}

rm(Variant_ID, Position, Pvalue, Effect, Info)

#rm(TREEWAS)

write.table(treeWAS_terminal, file = paste0(output_treeWAS,"parsed_treeWAS_terminal.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
write.table(treeWAS_subsequent, file = paste0(output_treeWAS,"parsed_treeWAS_subsequent.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
write.table(treeWAS_simultaneous, file = paste0(output_treeWAS,"parsed_treeWAS_simultaneous.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)





### Parsing pyseer results ----

inputfile <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag,"/pyseer/annotated_",tag,"_kmers.txt")
outputfile <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag,"/pyseer/parsed_pyseer.tsv")


# At the moment two issues when running as a function:^
  # - impossible to retrieve "problems()" info column 
  # - no column renaming of pyseer_out
#parsing_pyseer <- function(inputfile, outputfile) {
  pyseer_df <- 
    read_tsv(file = inputfile, col_names = FALSE, guess_max = Inf) # Annotated pyseer output is typically stripped from its column names
  #pb_df <- problems() # To deal with warning
  pyseer_names <-
    c("variant", "af", "filter_pvalue", "lrt_pvalue", "beta", "beta_stderr", "variant_h2", "notes_annotation")
  
  names(pyseer_df) <- pyseer_names
  
  #Noteqs & Annotation separated here
  # Info <- rep("NA", nrow(pyseer_df))

  # Annot <- pyseer_df$notes_annotation
  # for (pb_row in pb_df$row){
  #   
  #   Info[pb_row] <- str_split(pyseer_df$notes_annotation[pb_row], pattern = "\t")[[1]][1]
  #   
  #   Annot[pb_row] <- str_split(pyseer_df$notes_annotation[pb_row], pattern = "\t")[[1]][2]
  # }
  # pyseer_df$info <- Info
  # pyseer_df$annot <- Annot
  pyseer_df$info <- 
    str_replace(pattern = '^(.*)\tNC_000962.3.*', replacement = '\\1',
                string = pyseer_df$notes_annotation)
  pyseer_df$info <- 
    str_replace(pattern = '.*NC_000962.3.*', replacement = '',
                                string = pyseer_df$info)
  
  pyseer_df$annot <- 
    str_replace(pattern = '^.*?\t(NC_000962.3.*)', replacement = '\\1',
                string = pyseer_df$notes_annotation)
  
  pyseer_df <- 
    pyseer_df |>
    mutate(times_mapped = str_count(string = pyseer_df$annot, pattern = "NC_000962.3")) # Counting number of genes
  
  # Duplicating rows when multiple mappings are observed on a kmer
  # Pattern is designed to be resilient to random commas in annot
  pyseer_df <- separate_rows(pyseer_df, annot, sep = ",NC_000962.3") 
  pyseer_df$annot <-
    str_replace(pattern = '.*;.*;(.*);.*', replacement = '\\1',
              string = pyseer_df$annot)
  pyseer_df <- separate_rows(pyseer_df, annot, sep = "\\|")
  pyseer_df$annot <- gsub(";;;", "", pyseer_df$annot) # Getting rid of (potential) ";;;" trailing
  
  pyseer_df$notes_annotation <- NULL
  
  pyseer_df <- pyseer_df[order(pyseer_df$lrt_pvalue),] # Sorting by ascending lrt_pvalue
  
  pyseer_df <- 
    pyseer_df |>
    mutate(kmer_rank = base::rank(x = pyseer_df$lrt_pvalue, ties.method = "min")) # Indexing kmers by rank
  
#   pyseer_df_granges <- 
#     GRanges(seqnames = seqnames(GRanges_H37Rv)@values,
#             strand = '*', 
#             ranges = IRanges(
#             start = as.numeric(str_replace(pattern = '.*:([0-9]+)-[0-9]+', 
#               replacement = '\\1', string = pyseer_df$annot)), 
#             end = as.numeric(str_replace(pattern = '.*:[0-9]+-([0-9]+)', 
#               replacement = '\\1', string = pyseer_df$annot)))
#     )
#  metadata(pyseer_df_granges) <- pyseer_df
#   
# pyseer_df_ <-
#   as.data.frame(mergeByOverlaps(query = pyseer_df_granges, subject = GRanges_H37Rv))


  # pyseer_df[pyseer_df$times_mapped>1,] # To check kmers mapped more than once (variants harder to functionalize)
  # pyseer_df$info
  out_names <-
    c("Kmer_Rank", "Times_mapped", "Sequence", "Gene", "Gene_Rank", "Pvalue", "Effect", "Effect_StdErr", "h2", "Kmer_Position", "Gene_Bounds", "Kmer_in_Gene", "Info", "Tool")
  pyseer_df$gene <-
    pyseer_df$annot
  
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

#parsing_pyseer(inputfile, outputfile)



### Parsing POUTINE results ----

inputfile <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag ,"/POUTINE/poutine_session_2023-08-29_15h-56m-23s.out.sorted_by_a2_maxT") # Change POUTINE input each run with date ? (Annoying)
outputfile <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag ,"/POUTINE/parsed_POUTINE.tsv")

POUTINE_df <- read_tsv(inputfile)

POUTINE_df <- 
  POUTINE_df |>
  mutate(major_allele = if_else(allele1 == 'A','Absent', 'Present',) )

columns_names <-
  c("Variant_ID", "Position", "Major_Allele", "Gene", "Gene_Rank", "Pvalue_binomial", "Pvalue_FWER", "Homoplasy_counts", "Info", "Tool")

POUTINE_df <- 
  POUTINE_df |>
  rowwise() |> # Mandatory to make min() work by row and not with global minimum
  mutate(pvalue_binomial = min(obs_binom_pvalue_a1, obs_binom_pvalue_a2, na.rm = TRUE)) |> # na.rm = TRUE: default behavior outputs NA if encountered
  mutate(pvalue_FWER = min(familywise_pvalue_a1, familywise_pvalue_a2, na.rm = TRUE))
  # mutate(segsite_ID = paste0("SNP_", physical_pos)) |> # Not useful to a comparison with other tools / other POUTINE runs
  # mutate(effect = ) # No effect value outputed by POUTINE

POUT_GRang <-
  GenomicRanges::GRanges(
    seqnames = GRanges_seqname,
    ranges = IRanges(start = POUTINE_df$physical_pos, width = 1),
    strand = "*"
  )

POUT_merge <- mergeByOverlaps(query = POUT_GRang, subject = GRanges_H37Rv, ignore.strand = TRUE)

POUT_gene <- data.frame(as.data.frame(POUT_merge$POUT_GRang), POUT_merge$name)[,c("start","POUT_merge.name")]
names(POUT_gene)[1] <- "physical_pos"

# Deletes duplicates, in order not to have repeat lines upon merging with POUTINE_df dataframe
POUT_gene <- POUT_gene[! base::duplicated(POUT_gene$physical_pos),]

POUTINE_df <- merge(x = POUTINE_df, y = POUT_gene, by = "physical_pos", all.x=TRUE)
POUTINE_df <- POUTINE_df[order(POUTINE_df$pvalue_binomial),]
POUTINE_df$POUT_merge.name[POUTINE_df$POUT_merge.name == "<NA>"] <- "NA" # Don't know if this is useful

unique_genes <- unique(POUTINE_df$POUT_merge.name)[is.na(unique(POUTINE_df$POUT_merge.name)) == FALSE]
POUTINE_df$Gene_Rank <-
  unlist(lapply(POUTINE_df$POUT_merge.name, function(x) {match(x, unique_genes)} ) )

out_POUTINE <- POUTINE_df[,c("segsite_ID","physical_pos","major_allele", "POUT_merge.name", "Gene_Rank", "pvalue_binomial", "pvalue_FWER","obs_homoplasy_counts")]

out_POUTINE <- 
  out_POUTINE  |>
  mutate(Info = "") |>
  mutate(Tool = "POUTINE")

names(out_POUTINE) <- columns_names

write_tsv(out_POUTINE, file = outputfile)


### Parsing DBGWAS results ----

inputfolder <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag,"/DBGWAS/textualOutput/")
outputfile <- paste0("/home/nicolas/2023/GWAS_594_23-08/output/", tag, "/DBGWAS/parsed_DBGWAS.tsv")

input_annot <- paste0(inputfolder,"all_comps_annotations_info.tsv")
input_nodes <- paste0(inputfolder,"all_comps_nodes_info.tsv")

annot_df <- read_tsv(input_annot, col_names = TRUE)
nodes_df <- read_tsv(input_nodes, col_names = TRUE) # Using "problems()" to retrieve poorly annotated rows seem to have no impact

## ~~ GOOD ~~ annotations (annotated by DBGWAS)
# Tagging sequences annotated on more than one gene
nodes_df <- 
  nodes_df |>
  mutate(Info = if_else(grepl("~~~", nodes_df$"Annotations(sep=~~~)", fixed=TRUE), "Hits-multiple-genes", "", ))

names(nodes_df)[grepl("Annotations", names(nodes_df), fixed=TRUE)] <- "Annotation"

print(sum(is.na(nodes_df$Annotation)))
print(sum(!is.na(nodes_df$Annotation)))

## ~~ BAD ~~ annotations (annotating by default from component and not from hit of unitig, subject to issues)
# Summarising gene annotations by component
# comp_annot_df <- 
#   annot_df |>
#   group_by(CompId) |>
#   summarise(Annotation = paste0(Annotation, collapse = "~~~"))

# Tagging as badly annotated and annotating with Component annotation (may be wrong)
# nodes_df <-
#   nodes_df |>
#   rowwise() |>
#   mutate(Info = if_else(is.na(Annotation), "Bad-annot_from-component", Info, )) |>
#   mutate(Annotation = if_else(is.na(Annotation), comp_annot_df$Annotation[comp_annot_df$CompId == CompId], Annotation))
# dim(nodes_df)[1]

## General parsing
# Separating rows if multiple genes annotated
nodes_df <- separate_rows(nodes_df, "Annotation", sep = "~~~")
# dim(nodes_df)[1]

# Filtering out non significant nodes (unitigs) according to DBGWAS' threshold
# nodes_df <- nodes_df[nodes_df$`Significant?` == "Yes", ]
# dim(nodes_df)[1]

nodes_df <-
  nodes_df |>
  rowwise() |>
  mutate(Gene = str_replace(string = Annotation,
                            pattern = "(.*);.*",
                            replacement = '\\1')) |>
  mutate(Tool = "DBGWAS")

## Gene ranking
# Ranking genes by order of Qvalue, if annotation isn't multiple and doesn't comes from component

nodes_df <-
  nodes_df |>
  filter(! Info %in% c("Bad-annot_from-component", "Hits-multiple-genes")) |>
  arrange(`q-Value`) # Will order genes according to corrected unitig significancy (To avoid redundancy of information with pyseer)

unique_genes = unique(nodes_df[, "Gene"])

nodes_df$Gene_Rank <-
  unlist(
    lapply(nodes_df$Gene, function(x) {match(x, unique_genes[[1]])} ) )

columns_names <- c("Component_ID", "Variant_ID", "Count_Strains", "Sequence", "Gene", "Gene_Rank", "Pvalue", "Qvalue", "Effect", "Info", "Tool")
out_DBGWAS <- nodes_df[,c("CompId", "NodeId", "AlleleFreq", "Sequence", "Gene", "Gene_Rank", "p-value", "q-Value", "EstEffect", "Info", "Tool")]
names(out_DBGWAS) <- columns_names

write_tsv(out_DBGWAS, file = outputfile)


