library("ape")
library("dplyr")
library("glue")

# Script to prepare files for computation by the four GWAS tools.

Arguments <-
  commandArgs(trailingOnly = TRUE)

Arguments <- c(
  "~/Kevin_These/2024_Final/GWAS_auto/data/",
  "/toy/pheno.tsv",
  "231206_matrix_SNP_545_calling_60.csv",
  "23-11_Men_Spu.tree",
  "/home/Kevin_These/Gene_Approach/Annot/Annot_ref_mycobrowser/",
  "GWAS_Auto",
  "~/Kevin_These/2024_Final/GWAS_auto/output/log/"
)

## Arguments: Defining file paths and tag (= suffix) ----

input_dir = Arguments[1]
pheno_input = Arguments[2]
snp_input = Arguments[3]
newick_input = Arguments[4]
fastas_input = Arguments[5]
tag = Arguments[6]
log_folder = Arguments[7]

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
  lapply(pheno_df[1], FUN = function(x) paste0(fastas_input, x,"/", x,".fna"))

# Output list of IDs
write.table(pheno_df[1], file = paste0(log_folder ,"/Men_Spu_IDs.list"), row.names = FALSE, col.names = FALSE, quote = FALSE)

# DBGWAS pheno
write.table(pheno_df, file = paste0(input_dir, "/data/", tag, "/pheno/DBGWAS-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# POUTINE pheno
out_pheno <-
  pheno_df[,1:2]

write.table(out_pheno, file = paste0(input_dir, "/data/", tag, "/pheno/POUTINE-", tag, ".pheno"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)

# pyseer pheno
write.table(out_pheno, file = paste0(input_dir, "/data/", tag, "/pheno/pyseer-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# pyseer: unitig-caller unitig-c_input.txt
out_fna <-
  pheno_df[,3]

write.table(out_fna, file = paste0(input_dir, "/data/", tag, "/unitig_c-", tag, ".input"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)


## Pruning tree to have only "meningitis" and "sputum" strains, no "extra" phenotype ----

full_tree <-
  ape::read.tree(newick_input)

men_spu_tree <-
  ape::keep.tip(full_tree, as.vector(pheno_df[,1]))

# Testing whether tree tips are the requested IDs
print("Testing whether tree tip labels and database IDs are identical")

sum(! sort(pheno_df[,1]) %in% sort(men_spu_tree$tip.label)) + 
  sum(! sort(men_spu_tree$tip.label) %in% sort(pheno_df[,1])) == 0

write.tree(phy = men_spu_tree, file = paste0(input_dir, "/data/", tag, "/", tag, ".tree"))


## Making POUTINE.pseudo.mfa ----
print("A stands for absence and T for presence of SNP")
out_fasta <-
  data.frame(rownames(SNPs), SNPs)
# rownames are not kept by apply() and need to be recovered this way.

out_fasta <-
  apply(X = out_fasta, MARGIN = 1, FUN = pseudofasta)

out_fasta <- 
  paste0(out_fasta, collapse = '\n')

write(x = out_fasta, file = paste0(input_dir, "/data/", tag, "/", tag, ".pseudo.mfa"))
<<<<<<< HEAD

## Making POUTINE.pseudo.map ----
snps <- read.csv(snp_input, row.names = 1, sep = "\t", header=TRUE)
snps <- meta[! duplicated(meta$SNP_name), c("SNP_name", "position")]
map <- map[map$SNP_name %in% names(SNPs),]

write.table(map, 
            sep = "\t", 
            file = paste0(input_dir, "/data/", tag, "POUTINE.pseudo.map"), 
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
=======
>>>>>>> 3ba5fe97fb80fae45af5aa8c6f6185ee5d5ba461
