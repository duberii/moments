#!/bin/bash

debug=false
while getopts ":d" opt; do
    case "${opt}" in
        d) debug=true ;;
        \?) echo "Unknown option: -${OPTARG}" >&2; usage ;;
    esac
done
shift $((OPTIND - 1))   # drop parsed flags so $1 is DATASET again

if [ $# -eq 0 ]; then
    echo "Usage: $0 DATASET N_BOOTSTRAPS MAXL1 ... MAXLN"
    exit 1
fi

dataset="${1}"
n_bootstraps="${2}"
all_L_to_compare="${@:3}"
max_L_in_list="${3}"
maxL_vector="{"
counter=0
for i in ${all_L_to_compare}; do
    if [[ ${counter} -eq 0 ]]; then
        maxL_vector="${maxL_vector}${i}"
    else 
        maxL_vector="${maxL_vector},${i}"
    fi
    if [[ ${i} -gt ${max_L_in_list} ]]; then
        max_L_in_list=${i}
    fi
    counter+=1
done
maxL_vector="${maxL_vector}}"

echo "Comparing maxL=${all_L_to_compare}"
echo "MaxL is ${max_L_in_list}"

g++ -std=c++17 -O2 -o /N/u/rdube/Quartz/work/moments_workflow/analysis_info -I"$(root-config --incdir)" -I"${FSROOT}" /N/u/rdube/Quartz/work/moments_workflow/analysis_info.C $(root-config --libs)

copy_input_files=$(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "copy_input_files")
output_directory=$(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "output_directory")
working_directory=$(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "working_directory")

if $copy_input_files; then
    mkdir -p ${working_directory}/${dataset}/data_files
    while IFS= read -r input_file; do
        file_name=$(basename "${input_file}")
        echo "copying ${file_name} from ${input_file} to ${working_directory}/${dataset}/data_files/${file_name}"
        cp ${input_file} ${working_directory}/${dataset}/data_files/${file_name}
    done < <(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "independent_files")
fi

root -b -q -x -e ".L /N/u/rdube/Quartz/work/moments_workflow/aggregate_results.C+" -e ".L /N/u/rdube/Quartz/work/moments_workflow/comparison_plots.C+" -e ".L /N/u/rdube/Quartz/work/moments_workflow/maxL_comparison_plots.C+" -e ".L /N/u/rdube/Quartz/work/moments_workflow/single_step_calculate_moments.C" -e ".L /N/u/rdube/Quartz/work/moments_workflow/single_step_calculate_moments_parasite.C" || exit 1

array_job_id=$(sbatch --array=0-${n_bootstraps} --output="/dev/null" --parsable /N/u/rdube/Quartz/work/moments_workflow/compare_maxL.slurm "${working_directory}" "${dataset}" "${max_L_in_list}" ${all_L_to_compare})

sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:${array_job_id} --output="${working_directory}/${dataset}/aggregation.out" /N/u/rdube/Quartz/work/moments_workflow/aggregation.slurm ${debug} "${output_directory}" "${working_directory}" "${dataset}" "${n_bootstraps}" "${maxL_vector}" ${all_L_to_compare}
