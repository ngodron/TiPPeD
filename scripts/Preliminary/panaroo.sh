#!/bin/bash

# Set MAIN_DIR to the host project directory, then run:
# docker run --name 'panaroo' --rm -v $MAIN_DIR:/main panaroo:1.5.0 /main/scripts/panaroo.sh

THREADS=12

# IN_FOLDER="/main/Final_DB/6-PROKKA/"
OUT_FOLDER="/main/Final_DB/7quater-PANAROO/"
GFF_FOLDER="/main/Final_DB/7ter-PANAROO-THREE/GFF_input/"

# IDS="/main/IDs/29112024_407.IDs"

# Gathering required GFFs
# mkdir -p $GFF_FOLDER

# for ID in $(cat $IDS)
# do
#     cp ${IN_FOLDER}/${ID}/${ID}.gff $GFF_FOLDER
# done

# Running panaroo
panaroo -i ${GFF_FOLDER}/*.gff \
	-o ${OUT_FOLDER} \
	--clean-mode strict \
	--merge_paralogs \
	-t ${THREADS} \
	-a core &> ${OUT_FOLDER}panaroo.log
