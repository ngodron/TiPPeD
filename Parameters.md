# Parameters file
### All parameters are compulsory, except if stated otherwise.
### TODO: Typical input/output files
### WIP = Work in progress, parameters whose features remain to be implemented.

## Input files
input_folder="/data"

phenotype_tsv=""
### File with two tab-separated columns. 1st column: IDs, 2nd column: phenotype (0/1 value)
### Only IDs from the first column of the phenotype file are kept from all other files. (WIP)

treefile=""

variant_matrix=""
variant_metadata=""

ref_fasta=""
ref_gff=""

## Output
output_folder=""
file_suffix=""

## GWAS parameters (WIP for all)
MAF=1 # Optional, minor allele frequency filter for variants
n_random_pheno=0 # Number of random phenotype permutations to build null-hypothesis p-value distributions
threads=1 # Optional
