#!/bin/bash


params=$1
source $params
tag=$2

tools="/00Docker/tools/"
output_folder="/output/${tag}/"
temp_dir="${output_folder}/temp/"
log="${output_folder}log"
output_pyseer="${output_folder}/pyseer/"
# Overwriting user-given treefile with preprocessed newick containing only tips from phenotype_tsv.
treefile="${temp_dir}/${tag}/${tag}.tree"

mkdir -p ${output_folder}/treeWAS
mkdir -p ${output_pyseer}

# General intermediate file format : ("TOOL"-)"TAG"."FILE_TYPE"

##	DBGWAS:
# printf '\n\n\n*.*.*.*.*.*.*.*. Running DBGWAS .*.*.*.*.*.*.*.*.\n\n'
# export OPENSSL_CONF=/etc/ssl/
# rm -rf ${output_folder}/DBGWAS # To do: add testing condition for existing output and warning message.
# cd ${output_folder}

# time ${tools}/dbgwas/bin/DBGWAS \
# 	-strains ${temp_dir}/${tag}/pheno/DBGWAS-${tag}.pheno \
# 	-newick ${treefile} \
# 	-nc-db ${ref_feat_fasta} \
# 	-SFF q0.99 \
# 	-no-preview \
# 	-output ${output_folder}/DBGWAS \
# 	-nb-cores ${n_threads}
# echo "DBGWAS exit status: ${?}"

##	treeWAS:
# printf '\n\n\n*.*.*.*.*.*.*.*. Running treeWAS .*.*.*.*.*.*.*.*.\n\n'
# cd /scripts/

# time Rscript ./treeWAS_run_dump.R \
# 	${temp_dir}/${tag}/pheno/treeWAS-${tag}.pheno \
# 	${variant_matrix} \
# 	${treefile} \
# 	${output_folder}/treeWAS \
# 	${tag}
# echo "treeWAS exit status: ${?}"

##	POUTINE:

cd ${tools}/POUTINE
# printf '\n\n\n*.*.*.*.*.*.*.*. Running POUTINE .*.*.*.*.*.*.*.*.\n\n'
# time ./poutine.sh \
# 	--fasta ${temp_dir}/${tag}/${tag}.pseudo.mfa \
# 	--phenos ${temp_dir}/${tag}/pheno/POUTINE-${tag}.pheno \
# 	--tree ${treefile} \
# 	--map ${variant_map} \
# 	--out-dir ${output_folder}/POUTINE \
# 	--out POUTINE_out \
# 	--threads ${n_threads} \
# 	--force-overwrite 
# echo "POUTINE exit status: ${?}"

##	pyseer:

cd ${output_pyseer}
# printf '\n\n\n*.*.*.*.*.*.*.*. Running pyseer .*.*.*.*.*.*.*.*.\n\n'
# eval "$(/root/miniconda3/bin/conda shell.bash hook)"

# echo ${ref_feat_fasta} > ${temp_dir}/unitig-c_ref.txt
# echo -e "${ref_fasta}\t${ref_gff}\tref" > ${temp_dir}/annot_pyseer_ref.txt

# 1. unitig-caller
# echo '§§§§ pyseer -- Unitig Caller'
# time unitig-caller \
# 	--call \
# 	--refs ${temp_dir}/unitig-c_ref.txt \
# 	--reads ${temp_dir}/${tag}/unitig_c-${tag}.input \
# 	--out ${temp_dir}/${tag}/pyseer-${tag}.k-mers \
# 	--threads ${n_threads} 
# echo "pyseer -- Unitig Caller exit status: ${?}"
# # 2. gzip
# gzip ${temp_dir}/${tag}/pyseer-${tag}.k-mers.pyseer 

# # 3. phylogeny_distance.py
# echo '§§§§ pyseer -- Phylogeny'
# time python3 ${tools}/pyseer/scripts/phylogeny_distance.py \
# 	--lmm ${treefile} > ${output_pyseer}/phylogeny-K_${tag}.tsv 
# echo "pyseer -- Phylogeny exit status: ${?}"

# # 4. pyseer
# echo '§§§§ pyseer -- GWAS'
# time pyseer \
# 	--lmm \
# 	--phenotypes ${temp_dir}/${tag}/pheno/pyseer-${tag}.pheno \
# 	--kmers ${temp_dir}/${tag}/pyseer-${tag}.k-mers.pyseer.gz \
# 	--similarity ${output_pyseer}/phylogeny-K_${tag}.tsv \
# 	--output-patterns ${output_pyseer}/${tag}_patterns.txt \
# 	--cpu ${n_threads} > ${output_pyseer}/${tag}_kmers.txt 
# echo "pyseer -- GWAS exit status: ${?}"

# 5. annotate_hits_py
echo '§§§§ pyseer -- Annotate Hits'
time annotate_hits_pyseer \
	${output_pyseer}/${tag}_kmers.txt \
	${temp_dir}/annot_pyseer_ref.txt \
	${output_pyseer}/annotated_${tag}_kmers.txt
echo "pyseer -- Annotate Hits exit status: ${?}"