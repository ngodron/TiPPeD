library("ape")
library("dplyr")
library("treeWAS")

#Script to call with of master_prepare.sh to prepare files for computation by treeWAS

Arguments <-
  commandArgs(trailingOnly = TRUE) # pheno_input, snp_input, newick_input, output_dir



# For testing purposes
Local <- "/nicolas/THESE_Mount/"
Docker <- "/THESE-KLA/"
These_Folder <- Docker

# Arguments <- c(
#   paste0("/home", These_Folder, "Current_File/database_906.csv"),
#   paste0("/home", These_Folder, "Current_File/20220523_matrix_SNP_roary.csv"),
#   paste0("/home", These_Folder, "Current_File/core_gene_alignment.aln.treefile"),
#   paste0("/home", These_Folder, "/NICOLAS/Bact_GWAS_Docker/output/906_RIF/treeWAS")
# )

## Defining paths

pheno_input = Arguments[1]
snp_input = Arguments[2]
newick_input = Arguments[3]

output_dir = Arguments[4]

## Transforming files
# Transforming pheno

pheno_df <-
  read.csv(file = pheno_input, sep = '\t', header = TRUE) # readr not installed in Docker

pheno_df <-
  pheno_df[-1,] # Removes second line full of 0s

names(pheno_df)[names(pheno_df) == 'Reads'] <- 'ID' # Renaming 'Reads' column to 'ID'

# Vectorial phenotype with wanted pheno for calculation
vect_pheno <-
  sapply(pheno_df$RIFAMPICIN, FUN = function(x) {dplyr::if_else (x=="R", true = 1, false = 0, )}) # Converts R/S pheno into 1/0 (should handle missing)
names(vect_pheno) = pheno_df$ID

# Transforming Newick tree

newick_tree <-
  ape::read.tree(newick_input)

# Transforming SNP matrix

SNPs <-
  read.csv(snp_input, row.names = 1 ,sep = "\t", header=TRUE)

SNPs <-
  SNPs[ , grepl("SNP", names(SNPs))] # Gets rid of genes (for the time being)

print("Checking names are consistent between pheno and tree objects") 

sum(! names(vect_pheno) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in%   names(vect_pheno)) == 0

print("Checking names are consistent between SNPs and tree objects") 

sum(! rownames(SNPs) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in%   rownames(SNPs)) == 0

setwd(output_dir)

TREEWAS <-
  treeWAS(snps = SNPs, phen = vect_pheno, tree = newick_tree)

Term <- TREEWAS$terminal
Simu <- TREEWAS$simultaneous
Subs <- TREEWAS$subsequent

dump("Term", file = paste0(output_dir, "/TREEWAS_terminal.dump"))
dump("Simu", file = paste0(output_dir, "/TREEWAS_simultaneous.dump"))
dump("Subs", file = paste0(output_dir, "/TREEWAS_subsequent.dump"))
