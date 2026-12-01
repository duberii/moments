#include "/N/u/rdube/Quartz/work/moments_workflow/shared_funcs.C"
#include <iostream>
#include <string>
#include <map>

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " dataset_name command" <<std::endl;
        std::cerr << "command can be any of: " <<std::endl;
        std::cerr << "    - independent_files   returns a bash-parsable vector of independent file names" <<std::endl;
        std::cerr << "    - working_directory   returns the working directory for the analysis" <<std::endl;
        std::cerr << "    - output_directory    returns the output directory for the analysis" <<std::endl;
        std::cerr << "    - copy_input_files    returns the bool determining if input files will be copied to working directory or not" <<std::endl;
        return 1;
    }
    std::string dataset_name(argv[1]);
    AnalysisInfo analysis_info = getAnalysisInfo(dataset_name);
    std::string command(argv[2]);
    if (command == "independent_files") {
        for (std::string data_type : {"accMC","genMC","data"}) {
            for (TString independent_file : analysis_info.independent_files) {
                std::cout << analysis_info.input_path << "/" << data_type << "_" << independent_file << ".root" <<std::endl;
            }
        }
    } else if (command == "working_directory") {
        std::cout << analysis_info.working_directory << std::endl;
    } else if (command == "output_directory") {
        std::cout << analysis_info.output_directory << std::endl;
    } else if (command == "copy_input_files") {
        std::cout << std::boolalpha << analysis_info.copy_input_files << std::endl;
    } else {
        return 1;
    }
    return 0;
}