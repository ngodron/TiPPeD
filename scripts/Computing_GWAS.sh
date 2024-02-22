#!/bin/bash


params=$1
source $params
tag=$2

tools="/00Docker/tools/"
output_pyseer="${output_folder}/pyseer/"

treefile="${input_folder}/${tag}/${tag}.tree"
# Overwriting user-given treefile with preprocessed newick containing only tips from phenotype_tsv.

mkdir -p ${output_folder}
mkdir -p ${output_folder}/treeWAS
mkdir -p ${output_pyseer}

# General intermediate file format : ("TOOL"-)"TAG"."FILE_TYPE"

##	DBGWAS:
printf '\n\n\n*.*.*.*.*.*.*.*. Running DBGWAS .*.*.*.*.*.*.*.*.\n\n'
export OPENSSL_CONF=/etc/ssl/
rm -rf ${output_folder}/DBGWAS # To do: add testing condition for existing output and warning message.
cd ${output_folder}
time ${tools}/dbgwas/bin/DBGWAS \
	-strains ${input_folder}/${tag}/pheno/DBGWAS-${tag}.pheno \
	-newick ${treefile} \
	-nc-db ${ref_feat_fasta} \
	-SFF q0.99 \
	-no-preview \
	-output ${output_folder}/DBGWAS \
	-nb-cores ${n_threads} || printf "\n\n¤¤¤¤ Error 21: Running DBGWAS failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 21

##	treeWAS:
printf '\n\n\n*.*.*.*.*.*.*.*. Running treeWAS .*.*.*.*.*.*.*.*.\n\n'
cd /scripts/

time Rscript ./treeWAS_run_dump.R \
	${input_folder}/${tag}/pheno/treeWAS-${tag}.pheno \
	${variant_matrix} \
	${treefile} \
	${output_folder}/treeWAS \
	${tag} || printf "\n\n¤¤¤¤ Error 22: Running treeWAS failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 22


##	POUTINE:

cd ${tools}/POUTINE
printf '\n\n\n*.*.*.*.*.*.*.*. Running POUTINE .*.*.*.*.*.*.*.*.\n\n'
time ./poutine.sh \
	--fasta ${input_folder}/${tag}/${tag}.pseudo.mfa \
	--phenos ${input_folder}/${tag}/pheno/POUTINE-${tag}.pheno \
	--tree ${treefile} \
	--map ${variant_map} \
	--out-dir ${output_folder}/POUTINE \
	--out POUTINE_out \
	--threads ${n_threads} \
	--force-overwrite || printf "\n\n¤¤¤¤ Error 23: Running POUTINE failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 23

##	pyseer:

cd ${output_pyseer}
printf '\n\n\n*.*.*.*.*.*.*.*. Running pyseer .*.*.*.*.*.*.*.*.\n\n'
eval "$(/root/miniconda3/bin/conda shell.bash hook)"

echo ${ref_feat_fasta} > ${input_folder}/unitig-c_ref.txt
echo -e "${ref_fasta}\t${ref_gff}\tref" > ${input_folder}/annot_pyseer_ref.txt

# 1. unitig-caller
echo '§§§§ pyseer -- Unitig Caller'
time unitig-caller \
	--call \
	--refs ${input_folder}/unitig-c_ref.txt \
	--reads ${input_folder}/${tag}/unitig_c-${tag}.input \
	--out ${input_folder}/${tag}/pyseer-${tag}.k-mers \
	--threads ${n_threads} || printf "\n\n¤¤¤¤ Error 24: unitig-caller (pyseer step 1) failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 24

# 2. gzip
gzip ${input_folder}/${tag}/pyseer-${tag}.k-mers.pyseer || printf "\n\n¤¤¤¤ Error 25: gzip of pyseer k-mers (pyseer step 2) failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 25

# 3. phylogeny_distance.py
echo '§§§§ pyseer -- Phylogeny'
time python3 ${tools}/pyseer/scripts/phylogeny_distance.py \
	--lmm ${treefile} > ${output_pyseer}/phylogeny-K_${tag}.tsv || printf "\n\n¤¤¤¤ Error 26: phylogeny_distance.py (pyseer step 3) failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 26

# 4. pyseer
echo '§§§§ pyseer -- GWAS'
time pyseer \
	--lmm \
	--phenotypes ${input_folder}/${tag}/pheno/pyseer-${tag}.pheno \
	--kmers ${input_folder}/${tag}/pyseer-${tag}.k-mers.pyseer.gz \
	--similarity ${output_pyseer}/phylogeny-K_${tag}.tsv \
	--output-patterns ${output_pyseer}/${tag}_patterns.txt \
	--cpu ${n_threads} > ${output_pyseer}/${tag}_kmers.txt || printf "\n\n¤¤¤¤ Error 27: pyseer LMM computation (pyseer step 4) failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 27


# 5. annotate_hits_py
echo '§§§§ pyseer -- Annotate Hits'
time annotate_hits_pyseer \
	${output_pyseer}/${tag}_kmers.txt \
	${input_folder}/annot_pyseer_ref.txt \
	${output_pyseer}/annotated_${tag}_kmers.txt || printf "\n\n¤¤¤¤ Error 28: pyseer annotation (pyseer step 5) failed!\n  (Non-zero exit code) ¤¤¤¤\n\n\n" && exit 28
