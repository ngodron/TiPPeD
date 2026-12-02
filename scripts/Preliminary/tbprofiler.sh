#!/bin/bash

# Set MAIN_DIR to the host project directory, then run:
# docker run --name 'tbprofiler' -v $MAIN_DIR:/main staphb/tbprofiler:latest /main/scripts/tbprofiler.sh /main/ids.txt

# IDS should be expressed relative to $MAIN_DIR (e.g. "/main/good.IDs")
IDS=$1

THREADS=12

input_folder="/main/Final_DB/0-READS/"
output_folder="/main/Final_DB/3-TBPROFILER/untrimmed/"

RESULTS_IDS="/main/Final_DB/3-TBPROFILER/160924_untrimmed_results.IDs"

# Hardcoded in downstream scripts, if you change this please update them.
PANS_PREFIX="/main/3-TBPROFILER/160924_untrimmed_panS-L124_TBProfiler" #### Add Final_DB/ here!

mkdir -p ${output_folder}/results && cd $output_folder/results

cat ${IDS}
sleep 5
cd $output_folder

while read ID
do
	echo $ID
	tb-profiler profile \
		-1 ${input_folder}${ID}_1.fastq.gz \
		-2 ${input_folder}${ID}_2.fastq.gz \
		-p ${ID} \
		--ram 40
done < $IDS

cd results
ls *.results.json | sed 's/\.results\.json//g' > $RESULTS_IDS

cd $output_folder
tb-profiler collate
tb-profiler collate --itol
cp $output_folder/tbprofiler.txt ../

awk -v L1="lineage1" \
	-v L2="lineage2" \
	-v L4="lineage4" \
	'BEGIN{FS="\t"} (NR == 1) || ($2 ~ L1 "|" L2 "|" L4) && ($5 == "Sensitive")' tbprofiler.txt \
	> ${PANS_PREFIX}.tsv

awk 'BEGIN{FS="\t"} (NR != 1) {print $1}' \
	${PANS_PREFIX}.tsv > ${PANS_PREFIX}.IDs