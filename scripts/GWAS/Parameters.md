# Parameters file
### All parameters are compulsory, except if stated otherwise.
### Notes:
###     This file is sourced in bash, '#' characters are comments, also allowing for Markdown formatting.
###     Folder paths in this file belong to the Docker's filesystem.
###     User filesystem mount points are set when launching the container ('-v' flags).

## Input files

###### Should include phenotype, treefile, variant matrix files,
###### as well as a reference genome's GFF and fasta files.
###### This parameters file should also be located in /data folder.
input_folder="/data/"

###### File with two tab-separated columns. 1st column: IDs, 2nd column: binary phenotype (0 or 1 value).
###### Only IDs from the first column of the phenotype file are kept in the phylogenetic tree.
phenotype="${input_folder}phenotype.tsv"

###### 2D matrix file: Rows are strains, columns are variants, 1 for presence and 0 for absence.
variant_matrix="${input_folder}variant_matrix.tsv"

###### Two-columns tab-separated file: Variant names and positions.
variant_map="${input_folder}variant_map.tsv"

###### Newick format phylogenetic tree. Only tips whose names are in the phenotype file are kept.
treefile="${input_folder}tree.newick"

###### Fasta with the full sequence of the reference organism on which to map the sequences of strains.
ref_fasta="${input_folder}ref_genome.fa"

###### GFF file for reference genome.
###### Caution: Loci names should follow the format "gene={locus_name};" in the info column of the GFF.
ref_gff="${input_folder}ref_genome.gff"

###### Fasta with one sequence per genomic feature, with sequences formatted as follows:
###### >Feature_Name;Chromosome:Feature_Start:Feature_End
###### ACACTATGATCATTGGGCGCCC [...] (Feature nucleotidic sequence)
ref_feat_fasta="${input_folder}ref_features.fa"

###### A folder containing strains fasta files, in '/fastas/{ID}.fna' format for each strain 'ID' (same format as prokka output).
fastas_folder="/fastas/"

###### Number of CPU threads for parallel steps of the pipeline.
n_threads=64

## Output
###### When launching the Docker, output_folder
###### To do: Logs and intermediate files to be output in ${log} for better reproducibility & bug fixing.
###### Identifier for the run.

## GWAS parameters (Yet to be implemented!)
###### # Optional, minor allele frequency filter for variants
###### MAF=0.05
###### # Number of random phenotype permutations to build p-value distributions (under null hypothesis, where the phenotype is not heritable at all).
###### n_random_pheno=100

