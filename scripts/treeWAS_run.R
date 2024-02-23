library("ape")
library("dplyr")
library("treeWAS")

Arguments <-
  commandArgs(trailingOnly = TRUE) # pheno_input, snp_input, newick_input, output_dir

## Defining paths ----
pheno_input <- Arguments[1]
snp_input <- Arguments[2]
newick_input <- Arguments[3]
output_dir <- Arguments[4]
tag <- Arguments[5]

# Parsing function ----
treeWAS_df <- function(treeWAS_test, test_name = "treeWAS") {
  df <- data.frame(variant = names(treeWAS_test$corr.dat),
                   corr.dat = treeWAS_test$corr.dat,
                   pvalue = treeWAS_test$p.vals,
                   sig = (treeWAS_test$corr.dat >= treeWAS_test$sig.thresh),
                   tool = test_name)
  return(df)
}

# Transforming files into treeWAS input ----
## Pheno ----
pheno_df <- read.csv(file = pheno_input,
                     sep = '\t',
                     header = FALSE)

## Vector phenotype from phenotype file
vect_pheno <- pheno_df[,2]
names(vect_pheno) = pheno_df[,1]

## Newick tree ----
newick_tree <- ape::read.tree(newick_input)

## SNP matrix ----
SNPs <- read.csv(snp_input,
                 row.names = 1,
                 header=TRUE,
                 sep="\t")

## QC tests ----
print("Checking names are consistent between pheno and tree objects")
sum(! names(vect_pheno) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in% names(vect_pheno)) == 0

print("Checking names are consistent between SNPs and tree objects") 
sum(! rownames(SNPs) %in% newick_tree$tip.label) + 
  sum(! newick_tree$tip.label %in% rownames(SNPs)) == 0

# Running treeWAS and outputs ----
setwd(output_dir)
treeWAS_results <- treeWAS(snps = SNPs,
                           phen = vect_pheno,
                           tree = newick_tree)

Term <- treeWAS_results$terminal
Simu <- treeWAS_results$simultaneous
Subs <- treeWAS_results$subsequent

Term_df <- treeWAS_df(Term, "treeWAS_Terminal")
Simu_df <- treeWAS_df(Simu, "treeWAS_Simultaneous")
Subs_df <- treeWAS_df(Subs, "treeWAS_Subsequent")

write.table(Term_df,
            file = paste0(output_dir, Term_df$tool[1], ".tsv"),
            sep = "\t",
            row.names = FALSE)

write.table(Simu_df,
            file = paste0(output_dir, Simu_df$tool[1], ".tsv"),
            sep = "\t",
            row.names = FALSE)

write.table(Subs_df,
            file = paste0(output_dir, Subs_df$tool[1], ".tsv"),
            sep = "\t",
            row.names = FALSE)
