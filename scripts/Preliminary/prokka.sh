#!/bin/bash

# Set MAIN_DIR to the host project directory, then run:
# docker run --name "prokka" --rm -v $MAIN_DIR:/main staphb/prokka /main/scripts/prokka.sh

PROTEIN_REF="/main/0-original/H37Rv_genes_nucl.fasta"
IN="/main/Final_DB/5-SPADES/"
OUT="/main/Final_DB/6-PROKKA/"
IDS="/main/Final_DB/samples.txt"

while read sample
do
	echo $sample
	/prokka-1.14.6/bin/prokka --cpus 10 \
	--locustag $sample \
	--gcode 11 \
	--outdir $OUT/$sample \
	--prefix $sample \
	$IN/$sample/"$sample.fasta" \
	--proteins $PROTEIN_REF \
	--rnammer
done < $IDS
