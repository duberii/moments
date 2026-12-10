#include "/N/u/rdube/Quartz/work/moments_workflow/shared_funcs.C"

void comparison_plots(const char* dataset_name, int maxL) {
    AnalysisInfo analysis_info = getAnalysisInfo(dataset_name);
    std::unique_ptr<TFile> accMC_file = std::unique_ptr<TFile>(TFile::Open(TString::Format("%s/%s/%i/full/accMC/moments.root", analysis_info.working_directory.Data(), dataset_name, maxL),"READ"));    
    std::unique_ptr<TFile> genMC_file = std::unique_ptr<TFile>(TFile::Open(TString::Format("%s/%s/%i/full/genMC/moments.root", analysis_info.working_directory.Data(), dataset_name, maxL),"READ"));
    std::unique_ptr<TFile> data_file = std::unique_ptr<TFile>(TFile::Open(TString::Format("%s/%s/%i/full/data/moments.root", analysis_info.working_directory.Data(), dataset_name, maxL),"READ"));    
    std::unique_ptr<TFile> output_file = std::unique_ptr<TFile>(TFile::Open(TString::Format("%s/%s/%i/full/moments.root", analysis_info.working_directory.Data(), dataset_name, maxL),"UPDATE"));
    std::unique_ptr<TCanvas> canvas = std::make_unique<TCanvas>("temp_canv","temp_canv",700,500);
    //compare acceptance corrected accMC to genMC (only H^0(0)))
    {
        TH1D* accMC_hist = (TH1D*)accMC_file->Get(TString("H_0_0_0_raw_acceptance_corrected"));
        TH1D* genMC_hist = (TH1D*)genMC_file->Get(TString("H_0_0_0_raw"));
        draw_on_same_canvas({genMC_hist, accMC_hist}, {"genMC", "acceptance-corrected accMC"}, TString("H_0_0_0_accTest"), output_file.get(), canvas.get(), TString::Format("%s/%s/%i/comparison_plots/", analysis_info.working_directory.Data(), dataset_name, maxL));
    }
    // Compare -t' distribution for accMC and data
    {
        TH1D* accMC_hist = (TH1D*)accMC_file->Get(TString("NegT"));
        TH1D* data_hist = (TH1D*)data_file->Get(TString("NegT"));
        accMC_hist->Scale(data_hist->Integral()/accMC_hist->Integral());
        draw_on_same_canvas({data_hist, accMC_hist}, {"data", "accMC (scaled)"}, TString("NegT"), output_file.get(), canvas.get(), TString::Format("%s/%s/%i/comparison_plots/", analysis_info.working_directory.Data(), dataset_name, maxL));
    }

    accMC_file->Close();
    genMC_file->Close();
    data_file->Close();
    output_file->Close();

    //Compare results from independent files

    std::vector<TString> independent_files;

    for ( TString file_label : analysis_info.independent_files) { 
        independent_files.push_back(TString::Format("%s/%s/%i/full/data/moments_%s.root",analysis_info.working_directory.Data(), dataset_name, maxL, file_label.Data()));
    }

    compare_results_files(independent_files, analysis_info.independent_files, TString::Format("%s/%s/%i/comparison_plots/", analysis_info.working_directory.Data(), dataset_name, maxL), maxL);   
    
}
