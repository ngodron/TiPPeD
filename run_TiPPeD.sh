#!/bin/bash

# This is the master script for TiPPeD, it loads parameters and runs
# the pre-processing, 4 GWAS tools, and subsequent parsing and consensus reconciliation scripts.

source /data/Parameters.md
mkdir ${input_folder}/${tag}/
mkdir ${output_folder}/log/


# WIP: Test that parameters are properly formated and point to existing files.



printf 'Pre-processing phenotype and variant matrices, phylogenetic tree.\n\n\n\n\n'
time Rscript /scripts/Preprocessing.R \
	${input_folder} \
	${phenotype_tsv} \
	${variant_matrix} \
	${treefile} \
	${fastas_folder} \
	${tag} \
	"${output_folder}/log/"


printf 'Running GWAS tools:\n\n\n\n\n'
time /scripts/Computing_GWAS.sh
# Args for this bash script are sourced from 'Parameters.md' for conveniance (numerous arguments).
# NB: The script overwrites user-given treefile with preprocessed newick,
# 	containing only tips from phenotype_tsv.


##### To do from here

## WIP: Soft code GRanges making code / specify precise .gff format for input.
printf 'Building GRanges object from reference genome GFF.\n\n\n\n\n'
time Rscript /scripts/GRanges.R \
	${input_folder} \
	${ref_gff} \
	"${input_folder}/GRanges.dump"

printf 'Parsing GWAS outputs.\n\n\n\n\n'
time Rscript /scripts/Parsing_output.R \
	${output_folder} \
	${tag} \
	"${input_folder}/GRanges.dump"

printf 'Ranking genes using parsed results.\n\n\n\n\n'
time Rscript /scripts/Ranking_parsed.R #### PASS ARGUMENTS TO SCRIPT HERE