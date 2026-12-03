#!/bin/bash

# Quick DBGWAS docker wrapper

main_directory="/home/nicolas/Work/Kevin_These/2024_Final/GWAS_407_PanSensitive/"
input_folder_path="${main_directory}/input/"
fastas_folder_path="${main_directory}/fastas/"
output_folder_path="${main_directory}/output/"
scripts_folder_path="${main_directory}/scripts/"
date_run=$(date '+%y-%m-%d_%Hh%M')

params="/scripts/Parameters.md"

source $params
tag="407_PanSusceptible"

output_folder="/output/${tag}/"
temp_dir="${output_folder}/temp/"
log="${output_folder}log"
output_pyseer="${output_folder}/pyseer/"
# Overwriting user-given treefile with preprocessed newick containing only tips from phenotype_tsv.
treefile="${temp_dir}/${tag}/${tag}.tree"
n_threads=16


printf '\n\n\n*.*.*.*.*.*.*.*. Running DBGWAS .*.*.*.*.*.*.*.*.\n\n'
# export OPENSSL_CONF=/etc/ssl/
rm -rf ${output_folder_path}/DBGWAS/ # To do: add testing condition for existing output and warning message.
cd ${output_folder_path}

docker run --rm \
	-v ${input_folder_path}:/data \
	-v ${fastas_folder_path}:/fastas \
	-v ${output_folder_path}:/output \
	-v ${scripts_folder_path}:/scripts \
	--name "TiPPeD_${date_run}" \
	leandroishilima/dbgwas:0.5.4 \
		-strains ${temp_dir}/${tag}/pheno/DBGWAS-${tag}.pheno \
		-newick ${treefile} \
		-nc-db ${ref_feat_fasta} \
		-no-preview \
		-output ${output_folder}/DBGWAS \
		-nb-cores ${n_threads} \
	&& echo "DBGWAS exit status: ${?}"

