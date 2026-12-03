# GO_H37Rv_NiGo ----
# Nicolas Godron
# UPCité /Inserm
# nicolas.godron@inserm.fr

# This script has for inputs a ranked list of genes
# and an ontology file (columns specified in Go_headers)
# It outputs Gene Ontology insights

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# BiocManager::install("topGO", ask = FALSE)

library(tidyverse)
library(topGO)

ranked_df_path <- commandArgs(trailingOnly = TRUE)[1]
# if (is.na(ranked_df_path)) stop("Input missing !")

GO_Ami_UniProt_path <- commandArgs(trailingOnly = TRUE)[2]
# if (is.na(GO_Ami_UniProt_path)) stop("Input missing !")

GO_Ami_AllSources_path <- commandArgs(trailingOnly = TRUE)[3]
# if (is.na(GO_Ami_AllSources_path)) stop("Input missing !")

annot_path <- commandArgs(trailingOnly = TRUE)[4]
# if (is.na(annot_path)) stop("Input missing !")

### Parameters ----

# Boolean: Whether to run random gene-rank permutations for empirical
# multiple-testing correction.
randomize <- commandArgs(trailingOnly = TRUE)[6]
randomize <- as.logical(randomize)
if (is.na(randomize)) {
  print("Note: No random gene-rank permutations for empirical multiple-testing correction.
        To enable them, pass TRUE to the sixth trailing argument 'randomize'.")
  randomize <- FALSE
}

# Boolean: Whether to make graphical outputs (bubble plot).
bubble_output <- commandArgs(trailingOnly = TRUE)[7]
bubble_output <- as.logical(bubble_output)
if (is.na(bubble_output)) {
  print("Note: No graphical output.
        To silence this note, pass boolean value to seventh trailing argument 'bubble_output'.")
  bubble_output <- FALSE
}

N_PERM <- 0
PERM_SEED <- 12345

### Output ----
out_prefix <- commandArgs(trailingOnly = TRUE)[5]
if (is.na(out_prefix)) out_prefix <- str_replace_all(date(), " ", "_")
if (! dir.exists(out_prefix)) dir.create(out_prefix, recursive = TRUE)
out_prefix <- paste0(out_prefix, '/')

### Temp ----
main_dir <- "/home/nicolas/Work/Kevin_These/2024_Final/GWAS_407_PanSensitive/"

# ranked_df_path <- paste0(main_dir, "output/407_PanSusceptible/parsed/combined_out.tsv")
ranked_df_path <- paste0(main_dir,  "Ontology/Recent/Table_S2_ranks.tsv")

GO_Ami_UniProt_path <- paste0(main_dir, "ref/Gene_Ontology/UniProtKB_H37Rv_GeneOntology_AmiGO.tsv")
GO_Ami_AllSources_path <- paste0(main_dir, "ref/Gene_Ontology/AllSources_H37Rv_GeneOntology_AmiGO_2026.tsv")
annot_path <- paste0(main_dir, "ref/Mycobacterium_tuberculosis_H37Rv_txt_v4.txt")
out_prefix <- paste0(main_dir,  "Ontology/Recent/")

randomize <- FALSE
bubble_output <- TRUE

GO_Ami_UniProt <- as.data.frame(read_tsv(
  file=GO_Ami_UniProt_path,
  col_names = FALSE, guess_max = Inf)) # H37Rv ontology file

GO_headers_UniProt <- c("Id", "Bioentity", "Bioentity_label", "Bioentity_name",
                        "Direct_annotation_label", "Direct_annotation",
                        "Infered_annotation_label", "Infered_annotation",
                        "Involved_in_label", "Involved_in",
                        "Organism_subset_closure", "Organism_label",
                        "Organism_subset_closure_label", "Organism",
                        "Organism_closure_label", "Organism_closure",
                        "PANTHER_family_label", "PANTHER_family",
                        "Source", "Synonyms", "Type")

names(GO_Ami_UniProt) <- GO_headers_UniProt
rm(GO_headers_UniProt)

GO_Ami_AllSources <- as.data.frame(read_tsv(
  file=GO_Ami_AllSources_path,
  col_names = FALSE, guess_max = Inf)) # H37Rv ontology file

GO_headers_AllSources <- c("Database", "Id", "Bioentity_label", "Annotation_classifier",
                           "GO_class", "Reference",
                           "Evidence", "Evidence_with",
                           "Ontology_aspect", "Bioentity_name",
                           "Synonyms", "Type",
                           "Taxon", "Date",
                           "Assigned_by", "Annotation_extension",
                           "Isoform")
# Ontology aspect: P = Biological Process, F = Cellular Component, C = Molecular Function
names(GO_Ami_AllSources) <- GO_headers_AllSources
rm(GO_headers_AllSources)

Ranked_genes_df <- as.data.frame(read_tsv(
  file=ranked_df_path,
  col_names = TRUE, guess_max = Inf))

Mycobrowserv4_txt <- as.data.frame(read_tsv(
  file = annot_path,
  col_names = TRUE, guess_max = Inf))
names(Mycobrowserv4_txt)[names(Mycobrowserv4_txt) == "Gene Ontology"] <-
  "Gene.Ontology"

### Quality Control ----

# Lines, first filter: Getting rid of outliers (columns shifted, poor labels)
tmp <- dim(GO_Ami_UniProt)[1]
GO_Ami_UniProt <- GO_Ami_UniProt[GO_Ami_UniProt$Organism_subset_closure
                                 == "NCBITaxon:2|NCBITaxon:83332",]
GO_Ami_UniProt <- GO_Ami_UniProt[GO_Ami_UniProt$Type
                                 == "protein",]
print(paste("Removed", tmp - dim(GO_Ami_UniProt)[1], "lines."))
rm(tmp)

# Columns: Testing for redundant columns
redundant_columns <- list()
for (i in names(GO_Ami_UniProt)) {
  # print(i)
  # print(length(unique(GO_Ami_UniProt[[i]])))
  if (length(unique(GO_Ami_UniProt[[i]])) == 1) {
    redundant_columns <- append(redundant_columns, i)
  }
}

redundant_columns <- unlist(redundant_columns)
print(redundant_columns)

# Printing the only value of a redundant column before deleting it
for (i in redundant_columns) {
  print(cat(i, "\n\t",GO_Ami_UniProt[[i]][1]))
}

# For all remaining lines, Bioidendity and Id bear the same information:
# GO_Ami_UniProt[GO_Ami_UniProt$Id != GO_Ami_UniProt$Bioentity,]

# Columns, second filter: Keeping only informative columns
GO_Ami_UniProt <- subset(GO_Ami_UniProt, select =
                           -c(Bioentity,
                              Organism_subset_closure,
                              Organism_subset_closure_label,
                              Organism,
                              Organism_closure_label,
                              Organism_closure))


### Preliminary steps ----
## Listing Genes with correction values (constructed from rank: Consensus_Quantile = rank / max(rank))

Ranked_genes_df$Consensus_Rank <-
  unlist(lapply(Ranked_genes_df$Consensus_Rank, function(y) as.numeric(gsub(",", ".", y))))
# Ranked_genes_df$Consensus_Rank <- as.numeric(as.factor(rank(Ranked_genes_df$Consensus_Rank)))

Ranked_genes_df$Consensus_Quantile <-
  (Ranked_genes_df$Consensus_Rank / max(Ranked_genes_df$Consensus_Rank))

# Fix for 'NA' gene corresponding to unmapped features
Ranked_genes_df$Name <- Ranked_genes_df$Feature_alt
Ranked_genes_df <-
  Ranked_genes_df[! is.na(Ranked_genes_df$Name), ]


Gene_List <-
  Ranked_genes_df$Consensus_Quantile
names(Gene_List) <-
  Ranked_genes_df$Name

## Retrieving GOs from Mycobrowser_v4
GO_Mycobrowser <- Mycobrowserv4_txt[grepl("GO", Mycobrowserv4_txt$Gene.Ontology),]

## Retrieving GOs from AmiGO 2 - UniProtKB

# Duplicating all lines in case synonym(s) exist(s)
tmp <- GO_Ami_UniProt
tmp[, "Synonyms"] <- "" # Erase synonym column for first half

tmp2 <- GO_Ami_UniProt |>
  separate_longer_delim(c(Synonyms), delim ="|") |> # Duplicate lines if multiple synonyms in second half
  mutate(Bioentity_label = Synonyms)

tmp2 <- tmp2[!is.na(tmp2$Bioentity_label),]

# Bind together all lines for synonyms
GO_Ami_UniProt <- rbind(tmp, tmp2)
rm(tmp, tmp2)


## Retrieving GOs from AmiGO 2 - AllSources
tmp <- GO_Ami_AllSources
tmp[, "Synonyms"] <- "" # Erase synonym column for first half

tmp2 <- GO_Ami_AllSources |>
  separate_longer_delim(c(Synonyms), delim ="|") |> # Duplicate lines if multiple synonyms in second half
  mutate(Bioentity_label = Synonyms)

tmp2 <- tmp2[!is.na(tmp2$Bioentity_label),]

# Bind together all lines for synonyms
GO_Ami_AllSources <- rbind(tmp, tmp2)
rm(tmp, tmp2)


## Making lists of GOs
GO_Mycobrowser$MycoGO <- strsplit(GO_Mycobrowser$Gene.Ontology, split=",")

Join_AmiGO_UniProt <- mapply(c, strsplit(GO_Ami_UniProt$Direct_annotation, split="|", fixed=TRUE),
                             strsplit(GO_Ami_UniProt$Infered_annotation, split="|", fixed=TRUE),
                             strsplit(GO_Ami_UniProt$Involved_in, split="|", fixed=TRUE), SIMPLIFY = FALSE)
Join_AmiGO_UniProt <-
  lapply(Join_AmiGO_UniProt, function(x) x[grepl("GO", x)])
GO_Ami_UniProt$AmiGO <- Join_AmiGO_UniProt


GO_Ami_AllSources$ListGO <- ""

for (i in unique(GO_Ami_AllSources$Bioentity_label)) {
  List_GOs <- unique(GO_Ami_AllSources[GO_Ami_AllSources$Bioentity_label == i, "GO_class"])
  List_GOs <- paste(List_GOs, collapse = "|")
  GO_Ami_AllSources[GO_Ami_AllSources$Bioentity_label == i, "ListGO"] <- List_GOs
} # Slow-ish but works

GO_Ami_AllSources$ListGO <-
  strsplit(GO_Ami_AllSources$ListGO, split = "|", fixed=TRUE)

GO_Ami_AllSources$ListGO <-
  lapply(GO_Ami_AllSources$ListGO, function(x) x[grepl("GO", x)])

GO_Ami_AllSources <-
  GO_Ami_AllSources[!duplicated(GO_Ami_AllSources$Bioentity_label), ]

## Merging with list of genes of interest
# names(GO_Mycobrowser)[names(GO_Mycobrowser) == "Name"] <- "Name"
names(GO_Ami_UniProt)[names(GO_Ami_UniProt) == "Bioentity_label"] <- "Name"
names(GO_Ami_AllSources)[names(GO_Ami_AllSources) == "Bioentity_label"] <- "Name"

Merged_Mycobrowser <- merge(Ranked_genes_df, GO_Mycobrowser, by = "Name")
Merged_Uni <- merge(Ranked_genes_df, GO_Ami_UniProt, by = "Name")
Merged_Sources <- merge(Ranked_genes_df, GO_Ami_AllSources, by = "Name")

# Merged_Three <- merge(Merged_Mycobrowser, Merged_Uni, all = TRUE)

df_list <- list(Merged_Mycobrowser, Merged_Uni, Merged_Sources)
Merged_Three <- Reduce(function(x, y) merge(x, y, by = "Name", all=TRUE),
                       df_list, accumulate=FALSE)

Merged_Small <- Merged_Three[, c("Name", "Consensus_Quantile", "MycoGO", "AmiGO", "ListGO")]
Merged_Small <- Merged_Small |>
  rowwise() |>
  mutate(AllGO = (list(unique(c(MycoGO, AmiGO[!is.na(AmiGO)], ListGO[!is.na(ListGO)])))))

No_GO <- Ranked_genes_df[!Ranked_genes_df$Name %in% Merged_Small$Name,]


## Named list of GOs
names(Merged_Small$AllGO) <- Merged_Small$Name
Merged_Small <- Merged_Small[!duplicated(Merged_Small$Name), ]
Merged_Small <- 
  Merged_Small[!(is.na(Merged_Small$Consensus_Quantile)), ]

### Instances of class topGOdata ----
GOdata_MF <- new("topGOdata", 
                 ontology = "MF",
                 allGenes = Gene_List,
                 geneSelectionFun = function(x)x,
                 nodeSize = 10,
                 annot = annFUN.gene2GO,
                 gene2GO = Merged_Small$AllGO)

GOdata_BP <- new("topGOdata", 
                 ontology = "BP",
                 allGenes = Gene_List,
                 geneSelectionFun = function(x)x,
                 nodeSize = 10,
                 annot = annFUN.gene2GO,
                 gene2GO = Merged_Small$AllGO)

GOdata_CC <- new("topGOdata", 
                 ontology = "CC",
                 allGenes = Gene_List,
                 geneSelectionFun = function(x)x,
                 nodeSize = 10,
                 annot = annFUN.gene2GO,
                 gene2GO = Merged_Small$AllGO)



### Helpers ----

getRanks <- function(Test_Results_S4, Full_Results_df, NewCol_Name) {
  
  # Gets dense ranks from a topGO result.
  # Equal scores receive the same rank.
  
  scores <- round(score(Test_Results_S4), 10)
  ranks <- dplyr::dense_rank(scores)
  names(ranks) <- names(scores)
  
  Full_Results_df[, NewCol_Name] <- ranks[Full_Results_df$GO.ID]
  
  return(Full_Results_df)
}


makePermutationTable <- function(topGO_result) {
  
  fisher_perm <- topGO_result$permutation$fisher
  ks_perm <- topGO_result$permutation$ks
  
  if (is.null(fisher_perm)) {
    return(NULL)
  }
  
  if (is.null(ks_perm)) {
    ks_perm <- rep(1, length(fisher_perm))
    names(ks_perm) <- names(fisher_perm)
  }
  
  data.frame(
    GO.ID = names(fisher_perm),
    elimFisher_perm = as.numeric(fisher_perm),
    elimKS_perm = as.numeric(ks_perm[names(fisher_perm)]),
    row.names = NULL
  )
}


silent_runTest <- function(...) {
  
  result <- NULL
  
  suppressMessages(
    suppressWarnings(
      invisible(
        capture.output(
          result <- runTest(...),
          type = "output"
        )
      )
    )
  )
  
  return(result)
}


### Run topGO for one ontology ----

run_topGO_ontology <- function(
    ontology_type,
    GOdata,
    gene_values,
    gene_names,
    gene2GO_mapping,
    fisher_cutoff = 0.10,
    nodeSize = 10,
    numChar = 200
) {
  
  ### Primary analysis: Fisher elim ----
  
  # The primary analysis always uses the original, unpermuted gene ranks.
  
  GeneList <- ifelse(
    gene_values < fisher_cutoff,
    1,
    0
  )
  
  names(GeneList) <- gene_names
  
  GOdata_Fisher <- new(
    "topGOdata",
    ontology = ontology_type,
    allGenes = GeneList,
    geneSelectionFun = function(x) x == 1,
    nodeSize = nodeSize,
    annot = annFUN.gene2GO,
    gene2GO = gene2GO_mapping
  )
  
  Elim_Fisher <- silent_runTest(
    GOdata_Fisher,
    algorithm = "elim",
    statistic = "fisher"
  )
  
  
  ### Primary analysis: KS elim ----
  
  # The primary KS analysis always uses the original, unpermuted GOdata.
  
  Elim_KS <- tryCatch(
    silent_runTest(
      GOdata,
      algorithm = "elim",
      statistic = "ks"
    ),
    error = function(e) {
      warning(
        paste0(
          ontology_type,
          ": KS elim failed: ",
          conditionMessage(e)
        )
      )
      NULL
    }
  )
  
  
  ### Primary analysis: result table ----
  
  # This object contains primary results only.
  # Permutation results are never added to it.
  
  Results <- if (!is.null(Elim_KS)) {
    
    GenTable(
      GOdata,
      elimKS = Elim_KS,
      elimFisher = Elim_Fisher,
      orderBy = "elimFisher",
      topNodes = length(score(Elim_Fisher)),
      numChar = numChar
    )
    
  } else {
    
    tmp <- GenTable(
      GOdata,
      elimFisher = Elim_Fisher,
      orderBy = "elimFisher",
      topNodes = length(score(Elim_Fisher)),
      numChar = numChar
    )
    
    tmp$elimKS <- 1
    tmp
  }
  
  Results <- Results[
    !duplicated(Results$GO.ID),
  ]
  
  
  ### Primary analysis: ranks ----
  
  Results <- getRanks(
    Elim_Fisher,
    Results,
    "elimFisher_rank"
  )
  
  if (!is.null(Elim_KS)) {
    
    Results <- getRanks(
      Elim_KS,
      Results,
      "elimKS_rank"
    )
    
  } else {
    
    Results$elimKS_rank <- 1
  }
  
  
  Results <- Results[, c(
    "GO.ID",
    "Term",
    "Annotated",
    "elimFisher",
    "elimFisher_rank",
    "elimKS",
    "elimKS_rank"
  )]
  
  Results$elimFisher <- as.numeric(Results$elimFisher)
  Results$elimKS <- as.numeric(Results$elimKS)
  
  
  ### Primary analysis: ontology and genes ----
  
  Results$Ontology <- switch(
    ontology_type,
    MF = "Molecular_Function",
    BP = "Biological_Process",
    CC = "Cellular_Component",
    ontology_type
  )
  
  Results$Genes <- genesInTerm(
    GOdata,
    Results$GO.ID
  )
  
  Results$Genes <- sapply(
    Results$Genes,
    function(x) paste0(x, collapse = ", ")
  )
  
  Results <- Results[, c(
    "Ontology",
    "GO.ID",
    "Term",
    "Annotated",
    "elimFisher",
    "elimFisher_rank",
    "elimKS",
    "elimKS_rank",
    "Genes"
  )]
  
  Results <- Results[
    order(Results$elimFisher),
  ]
  
  row.names(Results) <- seq_len(nrow(Results))
  
  
  ### Permutation null distribution ----
  
  # Permutations are used only to estimate empirical multiple-testing
  # correction. They never replace or modify the primary results above.
  
  perm_min_fisher <- NULL
  perm_min_ks <- NULL
  fisher_perm_p <- NULL
  ks_perm_p <- NULL
  
  if (randomize && N_PERM > 0) {
    
    set.seed(PERM_SEED)
    
    message(
      ontology_type,
      ": running ",
      N_PERM,
      " permutations..."
    )
    
    perm_min_fisher <- numeric(N_PERM)
    perm_min_ks <- numeric(N_PERM)
    
    for (b in seq_len(N_PERM)) {
      
      ### Shuffle gene ranks ----
      
      perm_values <- sample(
        gene_values,
        size = length(gene_values),
        replace = FALSE
      )
      
      names(perm_values) <- gene_names
      
      
      ### Permutation: Fisher elim ----
      
      perm_GeneList <- ifelse(
        perm_values < fisher_cutoff,
        1,
        0
      )
      
      names(perm_GeneList) <- gene_names
      
      perm_GOdata_Fisher <- new(
        "topGOdata",
        ontology = ontology_type,
        allGenes = perm_GeneList,
        geneSelectionFun = function(x) x == 1,
        nodeSize = nodeSize,
        annot = annFUN.gene2GO,
        gene2GO = gene2GO_mapping
      )
      
      perm_Elim_Fisher <- silent_runTest(
        perm_GOdata_Fisher,
        algorithm = "elim",
        statistic = "fisher"
      )
      
      perm_min_fisher[b] <- min(
        score(perm_Elim_Fisher),
        na.rm = TRUE
      )
      
      
      ### Permutation: KS elim ----
      
      perm_GOdata_KS <- new(
        "topGOdata",
        ontology = ontology_type,
        allGenes = perm_values,
        geneSelectionFun = function(x) x,
        nodeSize = nodeSize,
        annot = annFUN.gene2GO,
        gene2GO = gene2GO_mapping
      )
      
      perm_Elim_KS <- tryCatch(
        silent_runTest(
          perm_GOdata_KS,
          algorithm = "elim",
          statistic = "ks"
        ),
        error = function(e) NULL
      )
      
      if (!is.null(perm_Elim_KS)) {
        
        perm_min_ks[b] <- min(
          score(perm_Elim_KS),
          na.rm = TRUE
        )
        
      } else {
        
        perm_min_ks[b] <- 1
      }
      
      
      if (b %% 100 == 0 || b == N_PERM) {
        
        message(
          ontology_type,
          ": permutation ",
          b,
          "/",
          N_PERM
        )
      }
    }
    
    
    ### Empirical multiple-testing correction ----
    
    # Compare each primary-analysis p-value with the null distribution
    # of the minimum p-value across all GO terms.
    
    observed_fisher <- score(Elim_Fisher)
    
    fisher_perm_p <- vapply(
      observed_fisher,
      function(p_obs) {
        (
          1L +
            sum(perm_min_fisher <= p_obs, na.rm = TRUE)
        ) / (N_PERM + 1L)
      },
      numeric(1)
    )
    
    if (!is.null(Elim_KS)) {
      
      observed_ks <- score(Elim_KS)
      
      ks_perm_p <- vapply(
        observed_ks,
        function(p_obs) {
          (
            1L +
              sum(perm_min_ks <= p_obs, na.rm = TRUE)
          ) / (N_PERM + 1L)
        },
        numeric(1)
      )
    }
  }
  
  
  ### Return primary and permutation results separately ----
  
  list(
    ontology = ontology_type,
    GOdata_Fisher = GOdata_Fisher,
    
    # Primary analysis only
    elimFisher = Elim_Fisher,
    elimKS = Elim_KS,
    results = Results,
    
    # Separate permutation correction
    permutation = list(
      fisher = fisher_perm_p,
      ks = ks_perm_p,
      min_fisher = perm_min_fisher,
      min_ks = perm_min_ks,
      N_PERM = N_PERM
    )
  )
}


### Run the three ontologies ----

GOdata_list <- list(
  MF = GOdata_MF,
  BP = GOdata_BP,
  CC = GOdata_CC
)

topGO_results <- lapply(
  names(GOdata_list),
  function(ontology) {
    
    run_topGO_ontology(
      ontology_type = ontology,
      GOdata = GOdata_list[[ontology]],
      gene_values = Merged_Small$Consensus_Quantile,
      gene_names = Merged_Small$Name,
      gene2GO_mapping = Merged_Small$AllGO,
      fisher_cutoff = 0.10,
      nodeSize = 10,
      numChar = 200
    )
  }
)

names(topGO_results) <- names(GOdata_list)


### Convenient aliases ----

# Primary-analysis results only
MF_results <- topGO_results$MF$results
BP_results <- topGO_results$BP$results
CC_results <- topGO_results$CC$results

Elim_FisherMF.10 <- topGO_results$MF$elimFisher
Elim_FisherBP.10 <- topGO_results$BP$elimFisher
Elim_FisherCC.10 <- topGO_results$CC$elimFisher

Elim_KS_MF <- topGO_results$MF$elimKS
Elim_KS_BP <- topGO_results$BP$elimKS
Elim_KS_CC <- topGO_results$CC$elimKS


### Permutation correction results ----

# Kept separate from MF_results, BP_results, CC_results and All_results.
MF_permutation_results <- makePermutationTable(topGO_results$MF)
BP_permutation_results <- makePermutationTable(topGO_results$BP)
CC_permutation_results <- makePermutationTable(topGO_results$CC)


### Combine primary results ----

# All_results contains ONLY the primary observed analysis.

All_results <- dplyr::bind_rows(
  MF_results,
  BP_results,
  CC_results
)

All_results <- All_results[
  order(All_results$elimFisher),
]

row.names(All_results) <- seq_len(nrow(All_results))

### Results ----

### Result tables ----
write.table(MF_results, 
            file = paste0(out_prefix, "MF_top_results.tsv"), 
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(BP_results, 
            file = paste0(out_prefix, "BP_top_results.tsv"), 
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(CC_results, 
            file = paste0(out_prefix, "CC_top_results.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(All_results, 
            file = paste0(out_prefix, "All_topGO_results.tsv"), 
            sep = "\t", row.names = FALSE, quote = FALSE)

if (randomize && N_PERM > 0) {
  write.table(MF_permutation_results,
              file = paste0(out_prefix, "MF_permutation_correction.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(BP_permutation_results,
              file = paste0(out_prefix, "BP_permutation_correction.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(CC_permutation_results,
              file = paste0(out_prefix, "CC_permutation_correction.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

### Primary results joined with permutation correction ----
# Only when permutations were run. Joined per ontology on GO.ID,
# then stacked. All_results itself is left untouched.

if (randomize && N_PERM > 0) {
  
  join_with_permutation <- function(results_df, perm_df) {
    
    # If no permutation table exists, keep the terms and fill with NA
    if (is.null(perm_df)) {
      results_df$elimFisher_perm <- NA_real_
      results_df$elimKS_perm <- NA_real_
      return(results_df)
    }
    
    dplyr::left_join(results_df, perm_df, by = "GO.ID")
  }
  
  All_results_with_permutation <- dplyr::bind_rows(
    join_with_permutation(MF_results, MF_permutation_results),
    join_with_permutation(BP_results, BP_permutation_results),
    join_with_permutation(CC_results, CC_permutation_results)
  )
  
  # Put each permutation-corrected column next to its primary counterpart
  All_results_with_permutation <- All_results_with_permutation |>
    dplyr::relocate(elimFisher_perm, .after = elimFisher_rank) |>
    dplyr::relocate(elimKS_perm, .after = elimKS_rank)
  
  All_results_with_permutation <- All_results_with_permutation[
    order(All_results_with_permutation$elimFisher),
  ]
  row.names(All_results_with_permutation) <- seq_len(nrow(All_results_with_permutation))
  
  write.table(All_results_with_permutation,
              file = paste0(out_prefix, "All_topGO_results_with_permutation.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}


### Graphics ----
if (bubble_output) {
  
  # library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  # library(topGO)
  
  ### Get GO mimimum levels ----
  getAllMFChildren <- function(goids)
  {
    ans <- unique(unlist(mget(goids, GOMFCHILDREN), use.names=FALSE))
    ans <- ans[!is.na(ans)]
  }
  
  getAllBPChildren <- function(goids)
  {
    ans <- unique(unlist(mget(goids, GOBPCHILDREN), use.names=FALSE))
    ans <- ans[!is.na(ans)]
  }
  
  getAllCCChildren <- function(goids)
  {
    ans <- unique(unlist(mget(goids, GOCCCHILDREN), use.names=FALSE))
    ans <- ans[!is.na(ans)]
  }
  
  ### MF ----
  MF_terms <- list(list())
  MF_terms[[1]] <- getAllMFChildren("GO:0003674")
  for (i in 2:100) {
    if (length(MF_terms[[i-1]]) == 0) break
    MF_terms[[i]] <- setdiff(getAllMFChildren(MF_terms[[i-1]]), MF_terms[[i-1]])
  }
  
  MF_distances <- data.frame("GO:0003674", 0)
  names(MF_distances) <- c("GO.ID", "Min_Level")
  for (i in 1:20) {
    new_GO <- setdiff(MF_terms[[i]], MF_distances$GO.ID) # Needed to get min distance
    cat(i, new_GO[1:5], length(new_GO), "\n")
    if (length(new_GO) == 0) break
    new_GO <- data.frame(new_GO,rep(i,length(new_GO)))
    names(new_GO) <- c("GO.ID", "Min_Level")
    MF_distances <- rbind(MF_distances, new_GO)
  }
  
  
  ### BP ----
  BP_terms <- list(list())
  BP_terms[[1]] <- getAllBPChildren("GO:0008150")
  for (i in 2:100) {
    if (length(BP_terms[[i-1]]) == 0) break
    BP_terms[[i]] <- setdiff(getAllBPChildren(BP_terms[[i-1]]), BP_terms[[i-1]])
  }
  
  BP_distances <- data.frame("GO:0008150", 0)
  names(BP_distances) <- c("GO.ID", "Min_Level")
  for (i in 1:20) {
    new_GO <- setdiff(BP_terms[[i]], BP_distances$GO.ID) # Needed to get min distance
    cat(i, new_GO[1:5], length(new_GO), "\n")
    if (length(new_GO) == 0) break
    new_GO <- data.frame(new_GO,rep(i,length(new_GO)))
    names(new_GO) <- c("GO.ID", "Min_Level")
    BP_distances <- rbind(BP_distances, new_GO)
  }
  
  ### CC ----
  CC_terms <- list(list())
  CC_terms[[1]] <- getAllCCChildren("GO:0005575")
  for (i in 2:100) {
    if (length(CC_terms[[i-1]]) == 0) break
    CC_terms[[i]] <- setdiff(getAllCCChildren(CC_terms[[i-1]]), CC_terms[[i-1]])
  }
  
  CC_distances <- data.frame("GO:0005575", 0)
  names(CC_distances) <- c("GO.ID", "Min_Level")
  for (i in 1:20) {
    new_GO <- setdiff(CC_terms[[i]], CC_distances$GO.ID) # Needed to get min distance
    cat(i, new_GO[1:5], length(new_GO), "\n")
    if (length(new_GO) == 0) break
    new_GO <- data.frame(new_GO,rep(i,length(new_GO)))
    names(new_GO) <- c("GO.ID", "Min_Level")
    CC_distances <- rbind(CC_distances, new_GO)
  }
  
  ### All together ----
  MF_distances$Ontology <- "Molecular_Function"
  BP_distances$Ontology <- "Biological_Process"
  CC_distances$Ontology <- "Cellular_Component"
  
  All_distances <- rbind(MF_distances, BP_distances, CC_distances)
  
  ### Histogram of # of GOs ----
  Count_GOs <- data.frame(c("Biological Process",
                            "Molecular Function",
                            "Cellular Component"),
                          c(length(countGenesInTerm(GOdata_BP)),
                            length(countGenesInTerm(GOdata_MF)),
                            length(countGenesInTerm(GOdata_CC))))
  names(Count_GOs) <- c("Ontology", "Count_GO_terms")
  histo_GOs <- Count_GOs |>
    ggplot(aes(x = reorder(Ontology, Count_GO_terms), y = Count_GO_terms, fill = Ontology)) +
    geom_bar(stat = 'identity') +
    geom_text(aes(label = Count_GO_terms), vjust=1.2, color="white", size=3.5) +
    theme_minimal() +
    theme(axis.text.y = element_blank()) +
    scale_colour_manual(values = c("#00709B", "#93A661", "#404040"),
                        aesthetics = c("colour", "fill")) +
    xlab("Ontology") +
    ylab("GO terms with 10+ genes \nincluding 1+ with top 10% rank")
  histo_GOs
  
  ### Barplot distances full ontologies ----
  barplot_distances <- All_distances |>
    ggplot(aes(x = Min_Level, y = log10(after_stat(count) + 1), fill = Ontology)) +
    geom_histogram(color="#f8f8f8", alpha=0.8,
                   position = 'dodge', bins = max(All_distances$Min_Level)*2 +1) +
    theme_minimal() +
    xlab("Minimum distance to root GO") +
    ylab("log10 of count of GO terms + 1") +
    ggtitle("Full ontologies graphs by distance to root") +
    scale_x_continuous(breaks = seq(0, max(All_distances$Min_Level), by = 1)) +
    scale_colour_manual(values = c("#00709B", "#93A661", "#404040"),
                        aesthetics = c("colour", "fill"))
  barplot_distances
  
  
  ### Bubble plot ----
  
  ### Inputs ----
  # setwd(dir = "D:/IAME/Ontology/") # Windows, on USB key
  # setwd(dir = "/media/nicolas/NiGo_4Gb/IAME/Ontology") # Linux, on USB key
  # setwd(dir = "/home/nicolas/2023/231120_GWAS_594/Ontology/") # Linux, locally
  # 
  # All_results <- read_tsv("output/All_topGO_results.tsv",
  #                          col_names = TRUE, guess_max = Inf)
  
  to_bubble <- merge(x = All_results, y = All_distances,
                     by = c("GO.ID", "Ontology"))
  
  to_bubble <- to_bubble[order(to_bubble$elimFisher),]
  
  to_bubble$Labels <- paste0(to_bubble$Term, ", n=", to_bubble$Annotated)
  to_bubble[to_bubble$elimFisher > 0.01 | to_bubble$elimKS > 0.01, "Labels"] <- "" # Cutoff around 1.5 in log10 scale
  to_bubble |>
    arrange(desc(Annotated)) |>
    ggplot(aes(x = Min_Level, y = -log10(elimFisher),
               size = Annotated, color = Ontology, label = Term)) +
    geom_point(alpha = 0.7) +
    scale_size(range = c(.1, 15), name="Annotated genes") +
    theme_minimal() +
    theme(text = element_text(size = 20)) +
    theme(legend.position="right") +
    ylab("Negative log10 of enrichment p-value") +
    xlab("Minimum distance of GO term to ontology root") +
    # geom_text(inherit.aes = FALSE,
    #           mapping = aes(x = Min_Level,
    #                         y = -log10(elimFisher),
    #                         size = ((-log10(elimFisher)) ** 4 + 25),
    #                         color = Ontology,
    #                         label = Labels),
    #           hjust = 0, vjust = 2,
    #           # check_overlap = TRUE,
    #           show.legend = FALSE) +
    geom_text_repel(inherit.aes = FALSE,
                    mapping = aes(x = Min_Level,
                                  y = -log10(elimFisher),
                                  size = 400,
                                  color = Ontology,
                                  label = Labels),
                    vjust = -0.5,
                    max.time = 5,
                    max.iter = 1e5,
                    nudge_y = 0.1,
                    box.padding = 0.5,
                    max.overlaps = 20,
                    show.legend = FALSE,
                    force = 5) +
    scale_x_continuous(breaks = seq(0, max(to_bubble$Min_Level), by = 1)) +
    scale_colour_manual(values = c("#00709B", "#93A661", "#404040"),
                        aesthetics = c("colour")) +
    guides(colour = guide_legend(override.aes = list(size = 10, alpha = 0.8))) -> bubble_plot
  
  png(filename = paste0(out_prefix, "Bubble_plot.png"),
      width = 1600, height = 900)
  bubble_plot  
  dev.off()
}

