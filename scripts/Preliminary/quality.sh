#!/bin/bash

# To launch this script:

# Set MAIN_DIR to the host project directory, then run:
# docker run --name 'quality' --rm -v $MAIN_DIR:/main myregistry/quality_parallel /main/scripts/quality.sh

# IDS should be expressed relative to $MAIN_DIR (e.g. "/main/good.IDs")
IDS="/main/Final_DB/samples_to_trim.txt"

THREADS=16
IN="/main/Final_DB/0-READS/"
OUT="/main/Final_DB/1-trimming/"


FASTQ_EXTENSION="fastq.gz"
PARALLEL_PATH="/parallel-20240722/src/parallel"

# If need be, to install parallel in CentOS7:
if [ ! -f $PARALLEL_PATH ]; then
	(wget -O - pi.dk/3 || lynx -source pi.dk/3 || curl pi.dk/3/ || fetch -o - http://pi.dk/3 ) > install.sh
	bash install.sh
fi

mkdir -p $IN/input_quality
mkdir -p $OUT/trim $OUT/trim/quality
mkdir -p $OUT/trimmomatic/pair $OUT/trimmomatic/unpair
mkdir -p $OUT/trimmomatic/pair/quality $OUT/trimmomatic/unpair/quality


while read sample
do
	printf "\nSample: $sample\n\n"
	read1="${sample}_1.${FASTQ_EXTENSION}"
	read2="${sample}_2.${FASTQ_EXTENSION}"
	
	# QC metrics BEFORE trimming
	fastqc -o $IN/input_quality $IN/$read1 $IN/$read2 &
	sleep 10

	# Trimming adapters
	read1_galore="${sample}_1_val_1.${FASTQ_EXTENSION}"
	read2_galore="${sample}_2_val_2.${FASTQ_EXTENSION}"

	trim_galore -q 30 \
		--paired \
	 	-o $OUT/trim \
	 	--length 50 \
	 	$IN/$read1 $IN/$read2

	# QC metrics AFTER trimming of adapters
	fastqc -o $OUT/trim/quality $OUT/trim/$read1_galore $OUT/trim/$read2_galore &
	sleep 10
	
done < $IDS

sleep 300
cd $OUT/trim/
for fastq in $(ls *_val_*.fq.gz)
do
	mv $fastq "$(basename --multiple --suffix=".fq.gz" $fastq).fastq.gz"
done

# Trimming trailing, leading and sliding window with Q threshold at 30 + fastqc for paired and unpaired reads.
awk -v fastqext="$FASTQ_EXTENSION" -v outfolder="$OUT/" \
	'{print outfolder,$0,fastqext}' "$IDS" | $PARALLEL_PATH -j $THREADS 'echo {1} {2} {3}; /main/scripts/trimmomaticparallel.sh {1} {2} {3}'

# Summarizing QC metrics
cd $IN/input_quality
multiqc -ip -f .

cd $OUT/trim/quality
multiqc -ip -f .

cd $OUT/trimmomatic/pair/quality
multiqc -ip -f .

cd $OUT/trimmomatic/unpair/quality
multiqc -ip -f .
