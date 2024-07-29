#!/bin/bash

IN=/home/THESE-KLA/database/strains
OUT=/home/THESE-KLA/2024_Final/READS
THREADS=6

mkdir $OUT/trim
mkdir $OUT/trim/pair
mkdir $OUT/trim/unpair
mkdir $OUT/quality
mkdir $OUT/trim/pair/quality


while read sample
do
	echo $sample
	read1="${sample}_1.fq.gz"
	read2="${sample}_2.fq.gz"
	read1_galore="${sample}_1_val_1.fq.gz"
	read2_galore="${sample}_2_val_2.fq.gz"
	read1_unpair="${sample}_unpair_1.fq.gz"
	read2_unpair="${sample}_unpair_2.fq.gz"
	fastqc -o $OUT/quality $IN/$read1 $IN/$read2
	trim_galore -q 30 --paired -o $OUT/trim --length 50 $IN/$read1 $IN/$read2
	java -jar /opt/progs/Trimmomatic/trimmomatic.jar PE -threads $THREADS -phred33 $OUT/trim/$read1_galore $OUT/trim/$read2_galore $OUT/trim/pair/$read1 $OUT/trim/unpair/$read1_unpair $OUT/trim/pair/$read2 $OUT/trim/unpair/$read2_unpair SLIDINGWINDOW:15:30 TRAILING:30 LEADING:30 MINLEN:50
	fastqc -o $OUT/trim/pair/quality $IN/$read1 $IN/$read2
done < /home/THESE-KLA/database/data/liste_REDO_sensitive.txt

cd $OUT/quality
multiqc -ip .

cd $OUT/trim/pair/quality
multiqc -ip .
