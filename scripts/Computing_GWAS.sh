#!/bin/bash

tools="/00Docker/tools/"
bact_g="/home/Kevin_These/NICOLAS/231117_GWAS_594/"
current="/home/Kevin_These/Current_File/"


tag="23-11_Men_Spu"
output_pyseer="${bact_g}/output/${tag}/pyseer/"
newick="${bact_g}/data/${tag}/${tag}.tree"
map="${bact_g}/data/2023-11-17.pseudo.map"
ref_fasta="${bact_g}/ref/h37Rv.fna"
ref_gff="${bact_g}/ref/230828_H37Rv_promotor.gff"
ref_feat_fasta="${bact_g}/ref/230831_H37Rv_Genes_Intergenic.fa"


mkdir -p ${bact_g}/output/${tag}

# General format : ("TOOL"-)"TAG"."FILE_TYPE"

##	DBGWAS:

export OPENSSL_CONF=/etc/ssl/
rm -rf ${bact_g}/output/${tag}/DBGWAS
cd ${bact_g}/output/${tag}
time ${tools}/dbgwas/bin/DBGWAS \
	-strains ${bact_g}/data/${tag}/pheno/DBGWAS-${tag}.pheno \
	-newick ${newick} \
	-nc-db ${bact_g}/ref/230831_H37Rv_Genes_Intergenic.fa \
	-SFF q0.99 \
	-no-preview \
	-output ${bact_g}/output/${tag}/DBGWAS \
	-nb-cores 8

##	treeWAS:

cd ${bact_g}/2-Computing_GWAS
mkdir -p ${bact_g}/output/${tag}/treeWAS
time Rscript Men-Spu_treeWAS_w-dump.R

##	POUTINE:

cd ${tools}/POUTINE

time ./poutine.sh \
	--fasta ${bact_g}/data/${tag}/${tag}.pseudo.mfa \
	--phenos ${bact_g}/data/${tag}/pheno/POUTINE-${tag}.pheno \
	--tree ${newick} \
	--map ${map} \
	--out-dir ${bact_g}/output/${tag}/POUTINE \
	--threads 8 --force-overwrite

##	pyseer:

eval "$(/root/miniconda3/bin/conda shell.bash hook)"

echo ${ref_feat_fasta} > ${bact_g}/data/unitig-c_ref_H37Rv.txt
echo -e "${ref_fasta}\t${ref_gff}\tref" > ${bact_g}/data/annot_pyseer_ref.txt

mkdir ${output_pyseer}

# 1. unitig-caller + gzip
time unitig-caller \
	--call \
	--refs ${bact_g}/data/unitig-c_ref_H37Rv.txt \
	--reads ${bact_g}/data/${tag}/unitig_c-${tag}.input \
	--out ${bact_g}/data/${tag}/pyseer-${tag}.k-mers \
	--threads
gzip ${bact_g}/data/${tag}/pyseer-${tag}.k-mers.pyseer

# 2. phylogeny_distance.py
time python3 ${tools}/pyseer/scripts/phylogeny_distance.py \
	--lmm ${newick} > ${output_pyseer}/phylogeny-K_${tag}.tsv

# 3. pyseer
time pyseer \
	--lmm \
	--phenotypes ${bact_g}/data/${tag}/pheno/pyseer-${tag}.pheno \
	--kmers ${bact_g}/data/${tag}/pyseer-${tag}.k-mers.pyseer.gz \
	--similarity ${output_pyseer}/phylogeny-K_${tag}.tsv \
	--output-patterns ${output_pyseer}/${tag}_patterns.txt \
	--cpu 8 > ${output_pyseer}/${tag}_kmers.txt

# 4. count_patterns.py
time python3 ${tools}/pyseer/scripts/count_patterns.py \
	${output_pyseer}/${tag}_patterns.txt 

# 5. annotate_hits_py
time annotate_hits_pyseer \
	${output_pyseer}/${tag}_kmers.txt \
	${bact_g}/data/annot_pyseer_ref.txt \
	${output_pyseer}/annotated_${tag}_kmers.txt
