#!/bin/bash

trimmomaticparallel () {
	OUT=$1
	sample=$2
	FASTQ_EXTENSION=$3

	echo -e "\nSample: ${sample}\n\n"
	read1="${sample}_1.${FASTQ_EXTENSION}"
	read2="${sample}_2.${FASTQ_EXTENSION}"

	read1_galore="${sample}_1_val_1.${FASTQ_EXTENSION}"
	read2_galore="${sample}_2_val_2.${FASTQ_EXTENSION}"

	read1_pair="${sample}_pair_1.${FASTQ_EXTENSION}"
	read2_pair="${sample}_pair_2.${FASTQ_EXTENSION}"
	read1_unpair="${sample}_unpair_1.${FASTQ_EXTENSION}"
	read2_unpair="${sample}_unpair_2.${FASTQ_EXTENSION}"

	java -jar /opt/progs/Trimmomatic/trimmomatic.jar PE \
		-phred33 \
	 	$OUT/trim/$read1_galore $OUT/trim/$read2_galore \
	 	$OUT/trimmomatic/pair/$read1_pair $OUT/trimmomatic/unpair/$read1_unpair \
	 	$OUT/trimmomatic/pair/$read2_pair $OUT/trimmomatic/unpair/$read2_unpair \
	 	SLIDINGWINDOW:15:30 TRAILING:30 LEADING:30 MINLEN:50

	fastqc -o $OUT/trimmomatic/pair/quality \
		$OUT/trimmomatic/pair/$read1_pair \
		$OUT/trimmomatic/pair/$read2_pair

	fastqc -o $OUT/trimmomatic/unpair/quality \
		$OUT/trimmomatic/unpair/$read1_unpair \
		$OUT/trimmomatic/unpair/$read2_unpair
}

trimmomaticparallel $1 $2 $3
