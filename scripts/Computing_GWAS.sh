#!/bin/bash

if [[ -z "$1" ]]; then
	params="/data/Parameters.md"
else
	params="$1"
fi
source $params

tools="/00Docker/tools/"
output_pyseer="${output}/pyseer/"

treefile="${input_folder}/${tag}/${tag}.tree"
# Overwriting user-given treefile with preprocessed newick containing only tips from phenotype_tsv.

mkdir -p ${output}
mkdir -p ${output}/treeWAS
mkdir -p ${output_pyseer}

# General intermediate file format : ("TOOL"-)"TAG"."FILE_TYPE"

##	DBGWAS:

export OPENSSL_CONF=/etc/ssl/
rm -rf ${output}/DBGWAS # To do: add testing condition for existing output and warning message.
cd ${output}
time ${tools}/dbgwas/bin/DBGWAS \
	-strains ${data}/${tag}/pheno/DBGWAS-${tag}.pheno \
	-newick ${treefile} \
	-nc-db ${ref_feat_fasta} \
	-SFF q0.99 \
	-no-preview \
	-output ${output}/DBGWAS \
	-nb-cores ${n_threads} || exit 21

##	treeWAS:
cd /scripts/
time Rscript ./treeWAS_run_dump.R \
	${data}/${tag}/pheno/treeWAS-${tag}.pheno \
	${variant_matrix} \
	${treefile} \
	${output}/treeWAS \
	${tag} || exit 22


##	POUTINE:

cd ${tools}/POUTINE

time ./poutine.sh \
	--fasta ${data}/${tag}/${tag}.pseudo.mfa \
	--phenos ${data}/${tag}/pheno/POUTINE-${tag}.pheno \
	--tree ${treefile} \
	--map ${variant_map} \
	--out-dir ${output}/POUTINE \
	--out POUTINE_out \
	--threads ${n_threads} \
	--force-overwrite || exit 23

##	pyseer:

eval "$(/root/miniconda3/bin/conda shell.bash hook)"

echo ${ref_feat_fasta} > ${data}/unitig-c_ref.txt
echo -e "${ref_fasta}\t${ref_gff}\tref" > ${data}/annot_pyseer_ref.txt

# 1. unitig-caller + gzip
time unitig-caller \
	--call \
	--refs ${data}/unitig-c_ref.txt \
	--reads ${data}/${tag}/unitig_c-${tag}.input \
	--out ${data}/${tag}/pyseer-${tag}.k-mers \
	--threads || exit 24
gzip ${data}/${tag}/pyseer-${tag}.k-mers.pyseer || exit 25

# 2. phylogeny_distance.py
time python3 ${tools}/pyseer/scripts/phylogeny_distance.py \
	--lmm ${treefile} > ${output_pyseer}/phylogeny-K_${tag}.tsv || exit 26

# 3. pyseer
time pyseer \
	--lmm \
	--phenotypes ${data}/${tag}/pheno/pyseer-${tag}.pheno \
	--kmers ${data}/${tag}/pyseer-${tag}.k-mers.pyseer.gz \
	--similarity ${output_pyseer}/phylogeny-K_${tag}.tsv \
	--output-patterns ${output_pyseer}/${tag}_patterns.txt \
	--cpu ${n_threads} > ${output_pyseer}/${tag}_kmers.txt || exit 27

# 4. count_patterns.py
time python3 ${tools}/pyseer/scripts/count_patterns.py \
	${output_pyseer}/${tag}_patterns.txt  || exit 28

# 5. annotate_hits_py
time annotate_hits_pyseer \
	${output_pyseer}/${tag}_kmers.txt \
	${data}/annot_pyseer_ref.txt \
	${output_pyseer}/annotated_${tag}_kmers.txt || exit 29
