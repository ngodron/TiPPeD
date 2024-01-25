library("ape")
library("dplyr")
library("glue")

# Script to call in order to prepare files for computation by GWAS tools

Arguments <-
  commandArgs(trailingOnly = TRUE)

Arguments <- c(
  "~/Kevin_These/2024_Final/GWAS_auto/data/",
  "database_545.csv",
  "231206_matrix_SNP_545_calling_60.csv",
  "231122_ident_594_calling_60_without_PGRS.csv",
  "23-11_Men_Spu.tree",
  "GWAS_Auto"
)

## Arguments: Defining file paths and tag (= suffix) ----

input_dir = Arguments[1]
pheno_input = Arguments[2]
snp_input = Arguments[3]
meta_snp_input = Arguments[4]
newick_input = Arguments[5]
tag = Arguments[6]

# Defining fastabolognese: function to build the object for a pseudo-multifasta (pseudo.mfa) of As and Ts instead of 1s and 0s,
# used by POUTINE as a SNPs matrix

fastabolognese <- function(x) {
  genome <- c('A', 'T')[as.numeric(x[-1]) + 1]
  genome <- paste0(genome, collapse = "")
  glue('>{x[1]}\n{genome}')
}

meta <- read.csv(meta_snp_input, sep = "\t", header=TRUE)

# Removing duplicate SNP names
bad_meta <- meta[! duplicated(meta$SNP_name), c("nucl_ref", "nucl_mut", "position", "SNP_name")]
row.names(bad_meta) <- bad_meta$SNP_name


for (i in 1:nrow(bad_meta)) {
  if (nchar(bad_meta[i, "nucl_ref"]) != nchar(bad_meta[i, "nucl_mut"])) {
    bad_meta[i, "nucl_ref"] <- strsplit(bad_meta[i, "nucl_ref"], split = "")[[1]][1]
    # Gets first nucleotide for reference
    
    if (strsplit(bad_meta[i, "nucl_mut"], split = "")[[1]][1] != bad_meta[i, "nucl_ref"]) {
      bad_meta[i, "nucl_mut"] <- strsplit(bad_meta[i, "nucl_mut"], split = "")[[1]][1]
      # Gets first nucleotide for alternative if different
      
    } else {
      bad_meta[i, "nucl_mut"] <- sample(c("A", "C", "G", "T")[c("A", "C", "G", "T") != bad_meta[i, "nucl_ref"]], 1)
      # Otherwise picks at random in different nucleotides
    }
    # print(c(bad_meta[i, "nucl_ref"], bad_meta[i, "nucl_mut"])) # Debugging only
  }
}

pseudo_fasta <- function(x) {
  # x is a list of 0 and 1, corresponding to the SNPs of a single strain.
  # Writes a .fasta file with only the variable parts of the genome (SNPs)
  # This file is to be used as input for POUTINE.
  curr_name <- x[[1]]
  genome <- vector(mode = 'list')
  for (i in 2:length(x)){
    curr_snp <- names(x[i])
    curr_nucl <- bad_meta[curr_snp, as.numeric(x[[i]])+1]
    genome[[i]] <- curr_nucl
  }
  genome <- paste0(unlist(genome), collapse = '')
  genome <- paste0(">", curr_name, "\n", genome)
  return(genome)
}

# pseudo_fasta(data.frame(X1 = rownames(SNPs)[1], SNPs[1, 1:10]))

## Transforming files ----
# Pheno input

pheno_df <-
  read.csv(file = pheno_input, sep = '\t', header = TRUE)

names(pheno_df)[names(pheno_df) == 'Reads'] <- 'ID' # Renaming 'Reads' column to 'ID'

strains_df <-
  data.frame(pheno_df$ID, pheno_df$Disease)

strains_df[3] <-
  lapply(strains_df[2], FUN = function(x) {dplyr::if_else(x != "extra", true = 1, false = 0, )})

# Selection of sputum and meningite phenotypes

men_spu_df <-
  data.frame(strains_df[1][strains_df[3] == 1], as.factor(strains_df[2][strains_df[3] == 1]))

men_spu_df[2] <-
  lapply(men_spu_df[2], FUN = function(x) {as.numeric(x) %% 2}) # Transforms "meningite" into 1, "sputum" into 0 (%% is modulo operator, transfroms 2 into 0)
  
men_spu_df[3] <-
  lapply(men_spu_df[1], FUN = function(x) paste0("/home/Kevin_These/Gene_Approach/Annot/Annot_ref_mycobrowser/", x,"/", x,".fna"))

# Output list of IDs
write.table(men_spu_df[1], file = paste0(input_dir,"/data/", tag ,"/Men_Spu_IDs.list"), row.names = FALSE, col.names = FALSE, quote = FALSE)

# DBGWAS pheno
write.table(men_spu_df, file = paste0(input_dir, "/data/", tag, "/pheno/DBGWAS-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# POUTINE pheno
out_pheno <-
  men_spu_df[,1:2]

write.table(out_pheno, file = paste0(input_dir, "/data/", tag, "/pheno/POUTINE-", tag, ".pheno"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)

# pyseer pheno
write.table(out_pheno, file = paste0(input_dir, "/data/", tag, "/pheno/pyseer-", tag, ".pheno"), row.names = FALSE, sep = "\t", quote = FALSE)

# pyseer: unitig-caller unitig-c_input.txt
out_fna <-
  men_spu_df[,3]

write.table(out_fna, file = paste0(input_dir, "/data/", tag, "/unitig_c-", tag, ".input"), row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)


## Pruning tree to have only "meningitis" and "sputum" strains, no "extra" phenotype ----

full_tree <-
  ape::read.tree(newick_input)

men_spu_tree <-
  ape::keep.tip(full_tree, as.vector(men_spu_df[,1]))

# Testing whether tree tips are the requested IDs
print("Testing whether tree tip labels and database IDs are identical")

sum(! sort(men_spu_df[,1]) %in% sort(men_spu_tree$tip.label)) + 
  sum(! sort(men_spu_tree$tip.label) %in% sort(men_spu_df[,1])) == 0

write.tree(phy = men_spu_tree, file = paste0(input_dir, "/data/", tag, "/", tag, ".tree"))

## Making SNPs matrix ----

SNPs <-
  read.csv(snp_input, row.names = 1, sep = "\t", header=TRUE)

SNPs <-
  SNPs[rownames(SNPs) %in% men_spu_df[,1],] # Selecting rows according to phenotype file

SNPs <-
  SNPs[, grepl(pattern = "SNP", names(SNPs))]
# Selecting only SNPs, as Presence/Absence of non-core genes is not usable by k-mer dependent tools (pyseer & DBGWAS)

 write.table(x = SNPs, file = paste0(input_dir, "/data/", tag, "/", tag, "_maf1percent.csv"), quote = FALSE, sep = ",")


## Making POUTINE.pseudo.mfa ----
print("A stands for absence and T for presence of SNP")
out_fasta <-
  data.frame(rownames(SNPs), SNPs)
# rownames are not kept by apply() and need to be recovered this way.

out_fasta <-
  apply(X = out_fasta, MARGIN = 1, FUN = fastabolognese)

# out_fasta <- 
#   apply(X = out_fasta, MARGIN = 1, FUN = pseudo_fasta)

out_fasta <- 
  paste0(out_fasta, collapse = '\n')

write(x = out_fasta, file = paste0(input_dir, "/data/", tag, "/", tag, ".pseudo.mfa"))

## Making POUTINE.pseudo.map ----

map <- meta[! duplicated(meta$SNP_name), c("SNP_name", "position")]
map <- map[map$SNP_name %in% names(SNPs),]

write.table(map, 
            sep = "\t", 
            file = paste0(input_dir, tag, "POUTINE.pseudo.map"), 
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
