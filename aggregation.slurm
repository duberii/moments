#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH -A r00039
debug="${1}"
output_directory="${2}"
working_directory="${3}"
dataset="${4}"
n_bootstraps="${5}"
maxL_vector="${6}"
all_L_to_compare="${@:7}"

mkdir -p ${working_directory}/${dataset}/maxL_comparison_plots

for i in ${all_L_to_compare}; do
    if [[ ${n_bootstraps} -gt 0 ]]; then
        root -b -q -e ".x /N/u/rdube/Quartz/work/moments_workflow/aggregate_results.C+(\"${dataset}\",${i},${n_bootstraps})" > "${working_directory}/${dataset}/${i}/full/logs/aggregation.out" 2>&1
    fi
    mkdir -p "${working_directory}/${dataset}/${i}/comparison_plots"
    root -b -q -e ".x /N/u/rdube/Quartz/work/moments_workflow/comparison_plots.C+(\"${dataset}\", ${i})" > "${working_directory}/${dataset}/${i}/full/logs/comparison_plots.out" 2>&1
    if ! ${debug}; then
        rm -rf ${working_directory}/${dataset}/${i}/bootstraps
    fi
done

root -b -q -e ".x /N/u/rdube/Quartz/work/moments_workflow/maxL_comparison_plots.C+(\"${dataset}\",std::vector<int>(${maxL_vector}))" > "${working_directory}/${dataset}/maxL_compare.out" 2>&1
copy_input_files=$(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "copy_input_files")
working_directory=$(/N/u/rdube/Quartz/work/moments_workflow/analysis_info "${dataset}" "working_directory")

if $copy_input_files; then
    rm -rf ${working_directory}/${dataset}/data_files
fi
mv "${working_directory}/${dataset}" "${output_directory}/${dataset}"