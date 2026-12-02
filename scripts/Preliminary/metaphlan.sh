#!/bin/bash

# Set MAIN_DIR to the host project directory, then run:
# docker run --name "metaphlan" --rm -v $MAIN_DIR:/main myregistry/metaphlan:4.0.2 /main/scripts/metaphlan.sh /main/ids.txt

# IDS should be expressed relative to $MAIN_DIR (e.g. "/main/good.IDs")
IDS=$1

THREADS=64
DB_FOLDER="/main/2.2-metaphlan/metaDB/metaphlan_databases2/"

IN="/main/Final_DB/0-READS/"
OUT="/main/Final_DB/4-METAPHLAN/untrimmed/"


mkdir -p $OUT/bowtie2/ $OUT/metaphlan_profiles/

time metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db $DB_FOLDER

while read sample
do
	echo $sample

	time metaphlan "${IN}${sample}_1.fastq.gz","${IN}${sample}_2.fastq.gz" \
		--input_type fastq \
		--index mpa_vJun23_CHOCOPhlAnSGB_202403 \
		--bowtie2db $DB_FOLDER \
		--bowtie2out ${OUT}/bowtie2/${sample}.bowtie2.bz2 \
		--nproc $THREADS \
		-o ${OUT}/metaphlan_profiles/${sample}_metaphlan.txt &>> /main/Final_DB/untrimmed_metaphlan.log

done < $IDS