#include "/N/u/rdube/Quartz/work/moments_workflow/shared_funcs.C"
#include <TMatrixD.h>


void aggregate_results(const char* dataset_name, int maxL, int num_bootstraps) {
    AnalysisInfo analysis_info = getAnalysisInfo(dataset_name);
    std::unique_ptr<TCanvas> canvas = std::make_unique<TCanvas>("canvas","canvas",700,500);
    int dimension = 3*(maxL+1)*(maxL+2)/2 - maxL-1;
    MomentsArray moments_index_handler(maxL);

    MomentsFileManager file_manager;

    for (TString file_label : analysis_info.independent_files ) {
        std::cout << "Beginning to process file: " << file_label << std::endl;
        for (TString file_type : {"data" , "accMC", "genMC"}) {
            //===================================================
            // Making fully bootstrapped figures
            //===================================================

            // First, read the nominal values from the "full" file

            std::cout << "   - " << file_type << std::endl;
            //std::vector<double> means = file_manager.read_values(TString::Format("%s/%s/%i/full/%s/%s.moments", analysis_info.working_directory.Data(), dataset_name, maxL, data_type.Data(), file_label.Data()));
            TString is_corrected = (file_type == "genMC") ? "" : ".corrected";
            std::vector<double> means_raw_corrected = file_manager.read_values(TString::Format("%s/%s/%i/full/%s/%s.moments%s", analysis_info.working_directory.Data(), dataset_name, maxL, file_type.Data(), file_label.Data(), is_corrected.Data()));
            std::vector<double> means_corrected;
            means_corrected.reserve(means_raw_corrected.size());
            for (int moment_index = 0; moment_index < dimension; moment_index++) {
                for (int binNo = 0; binNo < analysis_info.n_bins; binNo ++) {
                    means_corrected.push_back(means_raw_corrected[moment_index*analysis_info.n_bins+binNo]/means_raw_corrected[binNo]);
                }
            }

            // Now find the std dev for all the bootstrapped figures
            std::vector<double> std_devs_raw_corrected(means_raw_corrected.size());
            std::vector<double> std_devs_corrected(means_raw_corrected.size());
            for (int bootstrap_number = 0; bootstrap_number < num_bootstraps; bootstrap_number++) {
                std::vector<double> bootstrap_values_raw_corrected = file_manager.read_values(TString::Format("%s/%s/%i/bootstraps/%i/%s/%s.moments%s", analysis_info.working_directory.Data(), dataset_name, maxL, bootstrap_number, file_type.Data(), file_label.Data(), is_corrected.Data()));
                for (int moment_index = 0; moment_index < dimension; moment_index++) {
                    for (int binNo = 0; binNo < analysis_info.n_bins; binNo ++) {
                        std_devs_raw_corrected[moment_index*analysis_info.n_bins+binNo]+= pow(bootstrap_values_raw_corrected[moment_index*analysis_info.n_bins+binNo]-means_raw_corrected[moment_index*analysis_info.n_bins+binNo],2);
                        std_devs_corrected[moment_index*analysis_info.n_bins+binNo]+= pow(bootstrap_values_raw_corrected[moment_index*analysis_info.n_bins+binNo]/bootstrap_values_raw_corrected[binNo]-means_corrected[moment_index*analysis_info.n_bins+binNo],2);
                    }
                }
            }
            std::unique_ptr<TFile> main_file(TFile::Open(TString::Format("%s/%s/%i/full/%s/moments_%s.root", analysis_info.working_directory.Data(), dataset_name, maxL, file_type.Data(), file_label.Data()),"UPDATE"));
            //Actually make and save the new figures with the right uncertainties
            for (int alpha = 0; alpha <3; alpha++) {
                for (int L =0; L <= maxL; L++) {
                    for (int M =0; M <= L; M++) { 
                        if (alpha==2 && M==0) {
                            continue;
                        }
                        int moment_number = moments_index_handler.getMomentIndex(alpha,L,M);
                        TString title_raw = TString::Format("H^{%i}(%i%i) for %s; %s (GeV/c^{2}) ; H^{%i}(%i%i)",alpha, L, M, analysis_info.reaction.getReaction().Data(), analysis_info.reaction.massString({2,3}).Data(),alpha, L, M);
                        TString title = TString::Format("#LT_{}H^{%i}(%i%i)#GT for %s; %s (GeV/c^{2}) ; #LT_{}H^{%i}(%i%i)#GT",alpha, L, M, analysis_info.reaction.getReaction().Data(), analysis_info.reaction.massString({2,3}).Data(),alpha, L, M);

                        TString is_acceptance_corrected = (file_type == "genMC") ? "" : "_acceptance_corrected";
                        TH1D moment_histogram_raw(TString::Format("H_%i_%i_%i_raw%s", alpha, L, M, is_acceptance_corrected.Data()),title_raw,analysis_info.n_bins, analysis_info.meson_mass_min, analysis_info.meson_mass_max);
                        TH1D moment_histogram(TString::Format("H_%i_%i_%i%s", alpha, L, M, is_acceptance_corrected.Data()),title,analysis_info.n_bins, analysis_info.meson_mass_min, analysis_info.meson_mass_max);
                        
                        for (int bin = 1; bin <= analysis_info.n_bins; bin++) {
                            moment_histogram_raw.SetBinContent(bin,means_raw_corrected[analysis_info.n_bins*moment_number+bin-1]);
                            moment_histogram.SetBinContent(bin,means_corrected[analysis_info.n_bins*moment_number+bin-1]);
                            moment_histogram.SetBinError(bin,sqrt(std_devs_corrected[analysis_info.n_bins*moment_number+bin-1]/num_bootstraps));
                            moment_histogram_raw.SetBinError(bin,sqrt(std_devs_raw_corrected[analysis_info.n_bins*moment_number+bin-1]/num_bootstraps));
                        }
                        set_histogram_bounds({&moment_histogram_raw});
                        set_histogram_bounds({&moment_histogram});
                        moment_histogram_raw.Write();
                        moment_histogram.Write();
                    }
                }
            }
            main_file->Close();
        }
    }


    std::cout << "Beginning to do a weighted sum" << std::endl;
    //Do an inverse-variance weighted sum of the results for the different polarization angles
    for (TString file_type : {"data", "accMC", "genMC"}) {
        std::vector<std::unique_ptr<TFile>> fins;
        std::unique_ptr<TFile> fout(TFile::Open(TString::Format("%s/%s/%i/full/%s/moments.root", analysis_info.working_directory.Data(), dataset_name, maxL, file_type.Data()),"RECREATE"));
        for ( TString file_label : analysis_info.independent_files) {
            fins.emplace_back(TFile::Open(TString::Format("%s/%s/%i/full/%s/moments_%s.root", analysis_info.working_directory.Data(), dataset_name, maxL, file_type.Data(), file_label.Data()),"READ"));
            if (fins.back() == nullptr) {
                std::cout << TString::Format("%s/%s/%i/full/%s/moments_%s.root", analysis_info.working_directory.Data(), dataset_name, maxL, file_type.Data(), file_label.Data()) << "does not exist" << std::endl;
            }
        }
        std::vector<TString> fig_types = (file_type == "genMC") ? std::vector<TString>({"","_raw"}) : std::vector<TString>({"_raw_acceptance_corrected","_acceptance_corrected"});
        for (int alpha = 0; alpha <3; alpha++) {
            for (int L =0; L <= maxL; L++) {
                for (int M =0; M <= L; M++) { 
                    if (alpha==2 && M==0) {
                        continue;
                    }
                    for (TString fig_type : fig_types) {
                        TString fig_name = TString::Format("H_%i_%i_%i%s",alpha,L,M,fig_type.Data());
                        std::vector<TH1D*> figs;
                        for ( unsigned int i = 0; i < fins.size(); i++) {
                            figs.push_back((TH1D*)fins[i]->Get(fig_name));
                            if (figs[i] == nullptr) {
                                std::cout << "Couldn't find fig" << std::endl;
                            }
                        }
                        TH1D* fig_full = (TH1D*)figs[0]->Clone("temp");
                        for (int bin = 1; bin <= analysis_info.n_bins; bin++) {
                            double sum_of_inverse_variances = 0.0;
                            double weighted_sum = 0.0;
                            bool any_nonzero_errors = false;
                            for ( unsigned int i = 0; i < figs.size(); i++) {
                                if ( figs[i]->GetBinError(bin) == 0.0) {
                                    continue;
                                } else {
                                    any_nonzero_errors = true;
                                }
                                sum_of_inverse_variances += pow(figs[i]->GetBinError(bin),-2);
                                weighted_sum += figs[i]->GetBinContent(bin)*pow(figs[i]->GetBinError(bin),-2);            
                            }
                            if (!any_nonzero_errors) {
                                fig_full->SetBinError(bin,0);
                            } else {
                                fig_full->SetBinContent(bin,weighted_sum/sum_of_inverse_variances);
                                fig_full->SetBinError(bin,1.0/sqrt(sum_of_inverse_variances));
                            }
                        }
                        fout->cd();
                        int minimum_bin = fig_full->GetMinimumBin();
                        int maximum_bin = fig_full->GetMaximumBin();
                        set_histogram_bounds({fig_full});
                        fig_full->Write(fig_name);
                        delete fig_full;
                    }
                }
            }
        }
        fout->cd();
        TH2D angular_distribution_histogram("AngularDistribution",TString::Format("Angular Distribution for  %s; cos #theta; #phi", analysis_info.reaction.getReaction().Data()),analysis_info.n_bins,-1,1,analysis_info.n_bins, -3.1416, 3.1416);
        TH1D meson_mass_histogram("MesonMass", TString::Format("Meson Mass for %s; %s Mass (GeV/c^{2}); Counts", analysis_info.reaction.getReaction().Data(),analysis_info.reaction.massString({2,3}).Data()), analysis_info.n_bins, analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        TH1D baryon2_mass_histogram("Baryon2Mass", TString::Format("Baryon Mass for %s; %s (GeV/c^{2}); Counts", analysis_info.reaction.getReaction().Data(),analysis_info.reaction.massString({1,2}).Data()), analysis_info.n_bins, 1.4, 3.5);
        TH1D baryon3_mass_histogram("Baryon3Mass", TString::Format("Baryon Mass for %s; %s (GeV/c^{2}); Counts", analysis_info.reaction.getReaction().Data(),analysis_info.reaction.massString({1,3}).Data()), analysis_info.n_bins, 1.4, 3.5);
        TH1D negT_histogram("NegT", TString::Format("-t' for %s; -t (GeV^{2}); Counts", analysis_info.reaction.getReaction().Data()), analysis_info.n_bins, 0.2, 1.0);
        for ( unsigned int i = 0; i < fins.size(); i++) {
            TH2D* individual_angular_distribution_histogram = (TH2D*)fins[i]->Get("AngularDistribution");
            TH1D* individual_meson_mass_histogram = (TH1D*)fins[i]->Get("MesonMass");
            TH1D* individual_baryon2_mass_histogram = (TH1D*)fins[i]->Get("Baryon2Mass");
            TH1D* individual_baryon3_mass_histogram = (TH1D*)fins[i]->Get("Baryon3Mass");
            TH1D* individual_negT_histogram = (TH1D*)fins[i]->Get("NegT");
            angular_distribution_histogram.Add(individual_angular_distribution_histogram);
            meson_mass_histogram.Add(individual_meson_mass_histogram);
            baryon2_mass_histogram.Add(individual_baryon2_mass_histogram);
            baryon3_mass_histogram.Add(individual_baryon3_mass_histogram);
            negT_histogram.Add(individual_negT_histogram);
        }
        fout->cd();
        set_histogram_bounds({&meson_mass_histogram});
        set_histogram_bounds({&baryon2_mass_histogram});
        set_histogram_bounds({&baryon3_mass_histogram});
        set_histogram_bounds({&negT_histogram});
        angular_distribution_histogram.Write("AngularDistribution");
        meson_mass_histogram.Write("MesonMass");
        baryon2_mass_histogram.Write("Baryon2Mass");
        baryon3_mass_histogram.Write("Baryon3Mass");
        negT_histogram.Write("NegT");
        for ( unsigned int i = 0; i < fins.size(); i++) {
            fins[i]->Close();
        }
        fout->Close();
    }
}