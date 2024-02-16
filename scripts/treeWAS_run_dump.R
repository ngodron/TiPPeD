library("ape")
library("dplyr")
library("treeWAS")

#Script to call with master_prepare.sh to prepare files for computation by treeWAS

Arguments <-
  commandArgs(trailingOnly = TRUE) # pheno_input, snp_input, newick_input, output_dir

## Defining paths

pheno_input <- Arguments[1]
snp_input <- Arguments[2]
newick_input <- Arguments[3]
output_dir <- Arguments[4]
tag <- Arguments[5]

## Transforming files
# Transforming pheno

pheno_df <- read.csv(file = pheno_input,
                     sep = '\t',
                     header = FALSE)

# Vector phenotype from phenotype file
vect_pheno <- pheno_df[,2]

names(vect_pheno) = pheno_df[,1]

# Transforming Newick tree

newick_tree <- ape::read.tree(newick_input)

# Transforming SNP matrix

SNPs <- read.csv(snp_input,
                 row.names = 1,
                 header=TRUE,
                 sep="\t")

print("Checking names are consistent between pheno and tree objects")

sum(! names(vect_pheno) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in% names(vect_pheno)) == 0

print("Checking names are consistent between SNPs and tree objects") 

sum(! rownames(SNPs) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in% rownames(SNPs)) == 0

setwd(output_dir)

treeWAS_results <- treeWAS(snps = SNPs, phen = vect_pheno, tree = newick_tree)

Term <- treeWAS_results$terminal
Simu <- treeWAS_results$simultaneous
Subs <- treeWAS_results$subsequent

dump("Term", file = paste0(output_dir, "/TREEWAS_terminal.dump"))
dump("Simu", file = paste0(output_dir, "/TREEWAS_simultaneous.dump"))
dump("Subs", file = paste0(output_dir, "/TREEWAS_subsequent.dump"))
