# Parameters file
### All parameters are compulsory, except if stated otherwise.
### TODO: Typical input/output files
### WIP: Work in progress, parameters whose features remain to be implemented.

## Input files
input_folder="/data"
###### Should include phenotype_tsv, treefile, variant matrix files,
###### as well as a reference genome's GFF and fasta files.
###### This parameters file should also be located in /data folder.



phenotype_tsv=""

###### File with two tab-separated columns. 1st column: IDs, 2nd column: binary phenotype (0 or 1 value).
###### Only IDs from the first column of the phenotype file are kept from all other files. (WIP)

variant_matrix=""

variant_map=""

treefile=""

ref_fasta=""

ref_gff=""

ref_feat_fasta=""

fastas_folder="/fastas"

###### A folder containing strains fasta files, in '/data/fastas/{ID}/{ID}.fna' format for each strain 'ID'
###### 		(same format as prokka output)



## Output
output_folder=""

file_suffix=""



## GWAS parameters (WIP for all)
MAF=1 # Optional, minor allele frequency filter for variants
n_random_pheno=0 # Number of random phenotype permutations to build null-hypothesis p-value distributions
threads=1 # Optional
