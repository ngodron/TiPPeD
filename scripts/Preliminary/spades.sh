#!/bin/bash


# Set MAIN_DIR to the host project directory, then run:
# docker run --rm -v $MAIN_DIR:/main myregistry/spades:3.15.4 /main/scripts/spades.sh

THREADS=16
FASTQ_EXTENSION="fastq.gz"

IN="/main/Final_DB/1-trimming/"
OUT="/main/Final_DB/5-SPADES/"
IDS="/main/Final_DB/samples.txt"

while read sample
do

# Removing potential existing output
if [ -d $OUT/${sample}/ ]; then
	rm -rf $OUT/${sample}/
fi

/opt/progs/SPAdes-3.15.4-Linux/bin/spades.py -o $OUT/${sample}/ \
	--isolate \
	-1 $IN/${sample}_pair_1.${FASTQ_EXTENSION} \
	-2 $IN/${sample}_pair_2.${FASTQ_EXTENSION} \
	-t $THREADS
	
mv $OUT/${sample}/contigs.fasta $OUT/${sample}/${sample}.fasta

done < $IDS
