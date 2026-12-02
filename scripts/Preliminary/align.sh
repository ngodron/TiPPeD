#!/bin/bash

startos=$(date)

#output directory $OUT
OUT="../Final_DB/Variant-1-ALIGNMENT"
REF="../Archive/REFERENCE/H37Rv.fasta"
IN="../Final_DB/1-trimming/trimmomatic/pair"
FILIN="../Final_DB/samples_to_trim.txt"
OUT_BAD=../Final_DB/Variant-1-ALIGNMENT/bad_only
OUT_GOOD=../Final_DB/Variant-1-ALIGNMENT/good_only
FREEBAYES=../Final_DB/Variant-1-ALIGNMENT/calling_60
THREAD=10

cat $FILIN | while read sample
do
	echo $sample
	read1="${sample}_pair_1.fastq.gz"
	read2="${sample}_pair_2.fastq.gz"
	bwa mem -t $THREAD -o $OUT/$sample.sam $REF $IN/$read1 $IN/$read2
	samtools view --threads $THREAD -bS $OUT/$sample.sam -o $OUT/$sample.bam
	samtools sort --threads $THREAD $OUT/$sample.bam > $OUT/"${sample}_sorted.bam"
	samtools view --threads ${THREAD} -b -f 2048 $OUT/"${sample}_sorted.bam" > $OUT_BAD/"${sample}.bam"
	samtools view --threads ${THREAD} -b -F 2048 $OUT/"${sample}_sorted.bam" > $OUT_GOOD/"${sample}.bam"
	samtools sort --threads ${THREAD} ${OUT_GOOD}/${sample}.bam > $OUT_GOOD/"${sample}_sorted.bam"
	rm $OUT_GOOD/"${sample}.bam"
	freebayes -f $REF \
	--ploidy 1 \
	--min-alternate-fraction 0.60 \
	--min-alternate-count 15 \
	--read-mismatch-limit 5 \
	--read-snp-limit 5 \
	--standard-filters \
	$OUT_GOOD/"${sample}_sorted.bam" > $FREEBAYES/"${sample}.vcf"
done

echo "Started: ${startos}"
echo "Ended: $(date)"