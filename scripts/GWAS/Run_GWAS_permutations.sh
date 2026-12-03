#!/bin/bash


main_directory="/home/abn/2026_NG_407Random/"
input_folder_path="${main_directory}/input/"
fastas_folder_path="${main_directory}/fastas/"
output_folder_path="${main_directory}/output/"
scripts_folder_path="${main_directory}/scripts/"
date_run=$(date '+%y-%m-%d-%Hh%M')

for iter in $(seq 1 1000);
do
docker run --rm \
	-v ${input_folder_path}:/data \
	-v ${fastas_folder_path}:/fastas \
	-v ${output_folder_path}:/output \
	-v ${scripts_folder_path}:/scripts \
	--name "TiPPeD_${date_run}_${iter}" \
	el_tipped:latest \
	/scripts/run_TiPPeD.sh \
	407_random_${iter} \
        --cleanup
done
