#!/bin/bash

THREADS=16
MAIN_DIR="/path/to/project/"  # host directory mounted as /main in the container
IN_FOLDER="/main/Final_DB/7quater-PANAROO/"
OUT_FOLDER="/main/Final_DB/8quater-IQTREE/"

# Set MAIN_DIR to the host project directory, then run:
# docker run --rm --name 'iqtree' -v $MAIN_DIR:/main myregistry/iqtree:2.2.0 /main/scripts/iqtree.sh

mkdir -p $OUT_FOLDER/filtered_model_finder/
cd $OUT_FOLDER/filtered_model_finder/

iqtree -s $IN_FOLDER/core_gene_alignment_filtered.aln \
        -pre $OUT_FOLDER/filtered_model_finder/MTB-ModelFinder \
        -nt $THREADS \
        -alrt 1000 \
        -bb 1000 \
	-m TEST \
        -redo  &>> $OUT_FOLDER/iqtree_model_finder.log

mkdir -p $OUT_FOLDER/filtered_GTR_IG/
cd $OUT_FOLDER/filtered_GTR_IG/

iqtree -s $IN_FOLDER/core_gene_alignment_filtered.aln \
        -pre $OUT_FOLDER/filtered_GTR_IG/MTB-GTR_IG \
        -nt $THREADS \
        -alrt 1000 \
        -bb 1000 \
        -m GTR+I+G \
        -redo  &>> $OUT_FOLDER/iqtree_GTR_IG.log
