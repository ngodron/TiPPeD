#!/bin/bash

#docker run -it -v /home:/home --name tipped_container tipped:latest

tools="/00Docker/tools/"
bact_g="/home/Kevin_These/NICOLAS/231117_GWAS_594/"
current="/home/Kevin_These/Current_File/"


tag="23-11_Men_Spu"
output_pyseer="/home/Kevin_These/NICOLAS/231117_GWAS_594/output/${tag}/pyseer/"
newick="${bact_g}/data/${tag}/${tag}.tree"

mkdir -p ${bact_g}/output/${tag}

# Format : ("TOOL"-)"TAG"."FILE_TYPE"

##	DBGWAS :

export OPENSSL_CONF=/etc/ssl/
rm -rf ${bact_g}/output/${tag}/DBGWAS
cd ${bact_g}/output/${tag}
time ${tools}/dbgwas/bin/DBGWAS -strains ${bact_g}/data/${tag}/pheno/DBGWAS-${tag}.pheno \
-newick ${newick} \
-nc-db ${bact_g}/ref/230831_H37Rv_Genes_Intergenic.fa \
-SFF q0.99 \
-output ${bact_g}/output/${tag}/DBGWAS -nb-cores 8

##	treeWAS :

cd ${bact_g}/2-Computing_GWAS
mkdir -p ${bact_g}/output/${tag}/treeWAS
time Rscript Men-Spu_treeWAS_w-dump.R

##	POUTINE (to run on nigo_bgwas:loaded or poutine:latest):

#docker run -it -v /home/nicolas:/home --name 23-11_POUTINE_545 poutine:latest

cd ${tools}/POUTINE

before=$(date)
./poutine.sh --fasta ${bact_g}/data/${tag}/${tag}.pseudo.mfa \
--phenos ${bact_g}/data/${tag}/pheno/POUTINE-${tag}.pheno \
--tree ${newick} \
--map ${bact_g}/data/2023-11-17.pseudo.map \
--out-dir ${bact_g}/output/${tag}/POUTINE \
--threads 8 --force-overwrite
echo $before
date

# time ./poutine.sh --fasta ${bact_g}/data/${tag}/${tag}.pseudo.mfa --phenos ${bact_g}/data/${tag}/pheno/POUTINE-${tag}.pheno --tree ${newick} --map ${bact_g}/data/POUTINE.pseudo.map --out-dir ${bact_g}/output/${tag}/POUTINE --threads 8 --force-overwrite



##	pyseer :

eval "$(/root/miniconda3/bin/conda shell.bash hook)" # Required to use conda installed softwares (pyseer, unitig-caller...)

# Pipeline steps :
# 1. unitig-caller
# 2. phylogeny_distance.py
# 3. pyseer + gzip
# 4. count_patterns.py
#		(phandango_mapper)
# 5. annotate_hits_py
# 6. summarise_annotations.py # Buggy at the moment

echo ${bact_g}/ref/230831_H37Rv_Genes_Intergenic.fa > ${bact_g}/data/unitig-c_ref_H37Rv.txt
echo -e "${bact_g}/ref/h37Rv.fna\t${bact_g}/ref/230828_H37Rv_promotor.gff\tref" > ${bact_g}/data/annot_pyseer_ref.txt
# echo -e "${bact_g}/ref/h37Rv.fna\t${bact_g}/ref/h37Rv.gff\tref" > ${bact_g}/data/annot_pyseer_ref.txt

mkdir ${output_pyseer}

time unitig-caller --call --refs ${bact_g}/data/unitig-c_ref_H37Rv.txt --reads ${bact_g}/data/${tag}/unitig_c-${tag}.input --out ${bact_g}/data/${tag}/pyseer-${tag}.k-mers --threads 8 # Timed: 12 minutes
gzip ${bact_g}/data/${tag}/pyseer-${tag}.k-mers.pyseer
time python3 ${tools}/pyseer/scripts/phylogeny_distance.py --lmm ${newick} > ${output_pyseer}/phylogeny-K_${tag}.tsv

time pyseer --lmm --phenotypes ${bact_g}/data/${tag}/pheno/pyseer-${tag}.pheno --kmers ${bact_g}/data/${tag}/pyseer-${tag}.k-mers.pyseer.gz \
	--similarity ${output_pyseer}/phylogeny-K_${tag}.tsv --output-patterns ${output_pyseer}/${tag}_patterns.txt --cpu 8 > ${output_pyseer}/${tag}_kmers.txt # Timed : 2 minutes and 10 seconds
time python3 ${tools}/pyseer/scripts/count_patterns.py ${output_pyseer}/${tag}_patterns.txt # Timed : < 1 second

# time python3 ${tools}/pyseer/scripts/qq_plot.py ${output_pyseer}/890_kmers.txt --output ${output_pyseer}/qq-plot.png

# time cat <(${output_pyseer}/${tag}_kmers.txt) <(awk '$4<1.81E-06 {print $0}' ${output_pyseer}/${tag}_kmers.txt) > ${output_pyseer}/significant_890_kmers.txt # Buggy at the moment
# time (echo $(head -n 1 ${output_pyseer}/890_kmers.txt) && cat significant_890_kmers.txt) > temp_filename && mv temp_filename significant_890_kmers.txt # Buggy at the moment, supposed to retrieve header line

# time phandango_mapper significant_kmers.txt ${bact_g}/ref/H37Rv/Mycobacterium_tuberculosis_H37Rv_genes_v4.fasta 890_kmers.plot

time annotate_hits_pyseer ${output_pyseer}/${tag}_kmers.txt ${bact_g}/data/annot_pyseer_ref.txt ${output_pyseer}/annotated_${tag}_kmers.txt # Timed : < 100 seconds
# time python3 ${tools}/pyseer/scripts/summarise_annotations.py ${output_pyseer}/annotated_${tag}_kmers.txt > ${output_pyseer}/annotated_${tag}_kmers.txt # Buggy at the moment
