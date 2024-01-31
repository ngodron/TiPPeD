# Parameters file
### All parameters are compulsory, except if stated otherwise.
### Note: This file is sourced in bash, use Markdown syntax at your own risk!

## Input files
input_folder="/data"

###### Should include phenotype_tsv, treefile, variant matrix files,
###### as well as a reference genome's GFF and fasta files.
###### This parameters file should also be located in /data folder.

phenotype_tsv="phenotype.tsv"
###### File with two tab-separated columns. 1st column: IDs, 2nd column: binary phenotype (0 or 1 value).
###### Only IDs from the first column of the phenotype file are kept from all other files. (WIP)

variant_matrix="variant_matrix.tsv"
###### 2D matrix file: Rows are strains, columns are variants, 1 for presence and 0 for absence.

variant_map="variant_map.tsv"
###### Two-columns tab-separated file: Variant names and positions.

treefile="tree.newick"
###### Newick format phylogenetic tree. Only tips whose names are in the phenotype_tsv file are kept.

ref_fasta="ref_genome.fa"
###### Fasta with the full sequence of the reference organism on which to map the sequences of strains.

ref_gff="ref_genome.gff"
###### GFF file for reference genome.
###### Caution: Loci names should follow the format "gene={locus_name};" in the info column of the GFF.

ref_feat_fasta="ref_features.fa"
###### Fasta with one sequence per genomic feature, with sequences formatted as follows:
###### >Feature_Name;Chromosome:Feature_Start:Feature_End
###### ACACTATGATCATTGGGCGCCC [...] (Feature nucleotidic sequence)

fastas_folder="/fastas"
###### A folder containing strains fasta files, in '/data/fastas/{ID}/{ID}.fna' format for each strain 'ID' (same format as prokka output).

n_threads=8
###### Number of CPU threads for parallel steps of the pipeline.

## Output
output_folder="/output"

tag="TiPPeD"
###### Identifier for the run.

## GWAS parameters (Work in progress: To be implemented!)
MAF=1 # Optional, minor allele frequency filter for variants

n_random_pheno=0 # Number of random phenotype permutations to build null-hypothesis p-value distributions
