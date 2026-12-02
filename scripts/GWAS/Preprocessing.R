library("ape")
library("dplyr")
library("glue")

# Script to prepare files for computation by the four GWAS tools.

Arguments <-
  commandArgs(trailingOnly = TRUE)
print(Arguments)

if (length(Arguments) < 9) stop("Not enough arguments given !")
## Arguments: Defining file paths and tag (= suffix) ----

temp_dir <- Arguments[1]
pheno_input <- Arguments[2]
variant_input <- Arguments[3]
newick_input <- Arguments[4]
fastas_input <- Arguments[5]
tag <- Arguments[6]
log_folder <- Arguments[7]
gff_path <- Arguments[8]
randomize <- Arguments[9]

# Defining pseudofasta: function to build  a pseudo-multifasta (pseudo.mfa)
# of As and Ts instead of 1s and 0s, to use with POUTINE.
pseudofasta <- function(x) {
  genome <- c('A', 'T')[as.numeric(x[-1]) + 1]
  genome <- paste0(genome, collapse = "")
  glue('>{x[1]}\n{genome}')
}

## Transforming files ----
# Pheno input

pheno_df <-
  read.csv(file = pheno_input, sep = '\t', header = TRUE)

pheno_df[3] <-
  lapply(pheno_df[1], FUN = function(x) paste0(fastas_input, "/", x,".fna"))

if (as.logical(randomize)) {
  print('Randomizing the phenotype')
  pheno_df[ ,2] <- sample(pheno_df[ ,2])
}

# Output list of IDs
write.table(pheno_df[1], file = paste0(log_folder, "/", tag, "_IDs.list"), row.names = FALSE, col.names = FALSE, quote = FALSE)

# DBGWAS pheno
write.table(pheno_df, file = paste0(temp_dir, tag, "/pheno/DBGWAS-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# POUTINE pheno
out_pheno <-
  pheno_df[,1:2]

write.table(out_pheno, file = paste0(temp_dir, tag, "/pheno/POUTINE-", tag, ".pheno"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
write.table(out_pheno, file = paste0(temp_dir, tag, "/pheno/treeWAS-", tag, ".pheno"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
# Both identical, one pheno file per tool for clarity.

# pyseer pheno
write.table(out_pheno, file = paste0(temp_dir, tag, "/pheno/pyseer-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# pyseer: unitig-caller unitig-c_input.txt
out_fna <-
  pheno_df[,3]

write.table(out_fna, file = paste0(temp_dir, tag, "/unitig_c-", tag, ".input"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)


## Pruning tree to have only "meningitis" and "sputum" strains, no "extra" phenotype ----

full_tree <-
  ape::read.tree(newick_input)

strains_tree <-
  ape::keep.tip(full_tree, as.vector(pheno_df[,1]))

# Testing whether tree tips are the requested IDs
cat("Testing whether tree tip labels and phenotype IDs are identical: ")

tree_ID_test <- sum(! sort(pheno_df[,1]) %in% sort(strains_tree$tip.label)) + 
  sum(! sort(strains_tree$tip.label) %in% sort(pheno_df[,1])) == 0
cat(tree_ID_test, '\n')
if (! tree_ID_test) stop("Error: IDs are not identical between phenotype and tree files.")

write.tree(phy = strains_tree, file = paste0(temp_dir, tag, "/", tag, ".tree"))

## Processing variant matrix ----

variant_matrix <-
  read.csv(variant_input, row.names = 1, sep = "\t", header=TRUE)

variant_matrix <-
  variant_matrix[rownames(variant_matrix) %in% pheno_df[,1],] # Selecting rows according to phenotype file

print(head(pheno_df))

# Selecting only variants, as Presence/Absence of non-core genes is not usable by k-mer dependent tools (pyseer & DBGWAS)
### TO DO: No overwrite of original variant matrix ----
write.table(x = variant_matrix,
            file = paste0(temp_dir, tag, "/", tag, "_variants.tsv"),
            quote = FALSE,
            sep = "\t")


## Making POUTINE.pseudo.mfa ----
cat("A stands for absence and T for presence of variant\n")
out_fasta <-
  data.frame(rownames(variant_matrix), variant_matrix)
# rownames are not kept by apply() and need to be recovered this way.

out_fasta <-
  apply(X = out_fasta, MARGIN = 1, FUN = pseudofasta)

out_fasta <- 
  paste0(out_fasta, collapse = '\n')

write(x = out_fasta, file = paste0(temp_dir, tag, "/", tag, ".pseudo.mfa"))

## Remove fasta sequence from GFF(prokka) reference file 
gff_clean <- glue('python3 /scripts/remove_seq_from_prokka.py {gff_path}')

system(command = gff_clean)