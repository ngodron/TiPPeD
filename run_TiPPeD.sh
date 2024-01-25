#!/bin/bash

# This is the master script for TiPPeD, it loads parameters and runs
# the pre-processing, 4 GWAS tools, and subsequent parsing and consensus reconciliation scripts.

source /data/Parameters.md
mkdir $output_folder/log/


# WIP: Test that parameters are properly formated and point to existing files.

printf 'Pre-processing phenotype and variant matrices, phylogenetic tree.\n\n\n\n\n'
time Rscript ./scripts/Preprocessing.R \
	$input_folder \
	$phenotype_tsv \
	$variant_matrix \
	$treefile \
	$fastas_folder \
	$file_suffix \
	$output_folder"/log/"

printf 'Building GRanges object from reference genome GFF.\n\n\n\n\n'
time Rscript ./scripts/GRanges.R \
	$input_folder \
	$ref_gff

printf 'Running GWAS tools:\n\n\n\n\n'
time ./scripts/Computing_GWAS.sh #### WIP PASS ARGUMENTS TO SCRIPT HERE

printf 'Parsing GWAS outputs.\n\n\n\n\n'
time Rscript ./scripts/Parsing_output.R #### WIP PASS ARGUMENTS TO SCRIPT HERE

printf 'Ranking genes using parsed results.\n\n\n\n\n'
time Rscript ./scripts/Ranking_parsed.R #### WIP PASS ARGUMENTS TO SCRIPT HERE