#include <stdexcept>
#include <TString.h>
#include "/N/u/rdube/Quartz/work/moments_workflow/shared_funcs.C"

void single_step_calculate_moments(const char* dataset_name, std::vector<int> maxL_vector, int bootstrap_number) {
    bool is_bootstrap = (bootstrap_number>-1);

    // Sets the number of threads based on the SLURM environment variable
    int nThreads = std::stoi(std::getenv("SLURM_CPUS_PER_TASK"));
    ROOT::EnableImplicitMT(nThreads);
    sort(maxL_vector.begin(), maxL_vector.end());
    int largest_L = maxL_vector.back();
    maxL_vector.pop_back();
    
    //Get analysis-specific information
    AnalysisInfo analysis_info = getAnalysisInfo(dataset_name);
    for (TString independent_file : analysis_info.independent_files) {
        std::cout << "Processing " << independent_file << std::endl;
        singleFileMomentsInterface sfmi(&analysis_info, dataset_name, largest_L, nThreads, bootstrap_number, independent_file);
        sfmi.run();
        for (int L : maxL_vector) {
            sfmi.parasite(L);
        }
    }
    
}
