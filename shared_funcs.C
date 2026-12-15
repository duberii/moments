#ifndef SHARED_FUNCS
#define SHARED_FUNCS
#include "FSBasic/FSMath.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLorentzRotation.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TString.h"
#include "TVector3.h"
#include <ROOT/RDFHelpers.hxx>
#include <ROOT/RDataFrame.hxx>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "TMatrixD.h"
#include "TSystem.h"
#include "THStack.h"
#include <limits>

void set_histogram_bounds(std::vector<TH1D*> histograms) {
    double y_max = 0.0;
    double y_min = 0.0;
    for (TH1D* hist : histograms) {
        y_max = max(y_max,1.1*hist->GetBinContent(hist->GetMaximumBin()));
        y_min = min(y_min,1.1*hist->GetBinContent(hist->GetMinimumBin()));
    }
    for (TH1D* hist : histograms) {
        hist->SetMaximum(y_max);
        hist->SetMinimum(y_min);
    }
}

class MomentsFileManager {
    public:
    MomentsFileManager() = default;
    void write_values(std::vector<double>& data_to_write, TString path) {
        std::ofstream out(path.Data());
        out.precision(std::numeric_limits<double>::max_digits10);
        for (double d : data_to_write) out << d << '\n';
    }
    std::vector<double> read_values(TString path) {
        std::ifstream in(path.Data());
        std::vector<double> data;
        double d;
        while (in >> d) {
            data.push_back(d);
        }
        return data;
    }
};

double d_lm0(int L, int M, double costheta)
{
    return ((M & 1) ? -1.0 : 1.0) * sqrt(TMath::Factorial(L - M) / TMath::Factorial(L + M)) * std::assoc_legendre(L, M, costheta);
}

class ReactionSpecs{
    public:
    std::vector<TString> initial_state_particles;
    std::vector<TString> final_state_particles;
    ReactionSpecs()= default;
    ReactionSpecs(std::vector<TString> isp, std::vector<TString> fsp) : initial_state_particles(isp), final_state_particles(fsp) {}
    void addInitialStateParticle(TString isp) {
        initial_state_particles.push_back(isp);
    }
    void addFinalStateParticle(TString fsp) {
        final_state_particles.push_back(fsp);
    }
    TString getFinalStateParticle(int i) {
        return final_state_particles[i-1];
    }
    TString getInitialStateParticle(int i) {
        return initial_state_particles[i-1];
    }
    TString massString(std::vector<int> fsps) {
        TString massString = "";
        for (int i : fsps) {
            massString += getFinalStateParticle(i);
            massString += " ";
        }
        massString += "Mass";
        return massString;
    }
    TString getReaction() {
        TString reactionString = "";
        bool firstParticle = true;
        for (TString isp : initial_state_particles) {
            if (!firstParticle) {
                reactionString += " ";
            } else {
                firstParticle = false;
            }
            reactionString += isp;
        }
        reactionString += " -> ";
        firstParticle = true;
        for (TString fsp : final_state_particles) {
            if (!firstParticle) {
                reactionString += " ";
            } else {
                firstParticle = false;
            }
            reactionString += fsp;
        }
        return reactionString;
    }
};

class AnalysisInfo {
    public:
    AnalysisInfo() = default;
    TString input_path;
    std::vector<TString> independent_files;
    TString output_directory;
    TString tree_name;
    TString working_directory;
    bool copy_input_files;

    std::map<TString,double> luminosities;
    bool use_luminosities;

    double meson_mass_min;
    double meson_mass_max;
    TString global_cuts;
    int n_bins;
    TString non_gen_MC_cuts;
    ReactionSpecs reaction;
    bool background_subtract;

    double branching_fraction;

};

AnalysisInfo getAnalysisInfo(std::string dataset_name) {
    AnalysisInfo analysis_info;
    analysis_info.tree_name = "decayAngles";
    analysis_info.output_directory = "/N/u/rdube/Quartz/work/moments_workflow/results";
    analysis_info.working_directory = "/N/scratch/rdube";
    analysis_info.branching_fraction=1.0;
    analysis_info.copy_input_files = true;
    if (dataset_name == "kpkm_highM") {
        analysis_info.independent_files  = {"kpkm_pol0","kpkm_pol45","kpkm_pol90","kpkm_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kpkm/highM";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.3)< 0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "Chi2pipiMinusChi2KK>10&&Chi2NDF<5&&NumUnusedTracks==0&&NumUnusedShowers==0";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{+}","K^{-}"});
        analysis_info.use_luminosities = true;
        analysis_info.luminosities = std::map<TString,double>({{"kpkm_pol0",31.0981},{"kpkm_pol45",31.7451},{"kpkm_pol90",29.2814},{"kpkm_pol135",30.1551}});
    } else if (dataset_name =="kskl_Spring_2020") {
        analysis_info.independent_files  = {"kskl_pol0","kskl_pol45","kskl_pol90","kskl_pol135"};
        analysis_info.luminosities = std::map<TString,double>({{"kskl_pol0",33.2179},{"kskl_pol45",32.9354},{"kskl_pol90",31.1341},{"kskl_pol135",31.9134}});
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/Spring_2020";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.2;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 28;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.3)<0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name =="kskl_GlueX_I") {
        analysis_info.independent_files  = {"kskl_fa18_pol0","kskl_fa18_pol45","kskl_fa18_pol90","kskl_fa18_pol135","kskl_sp17_pol0","kskl_sp17_pol45","kskl_sp17_pol90","kskl_sp17_pol135","kskl_sp18_pol0","kskl_sp18_pol45","kskl_sp18_pol90","kskl_sp18_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/GlueX_I";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 30;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.5)<0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.luminosities = std::map<TString,double>({
            {"kskl_sp17_pol0",5.07521},
            {"kskl_sp17_pol45",4.83095},
            {"kskl_sp17_pol90",5.29417},
            {"kskl_sp17_pol135",4.97222},
            {"kskl_sp18_pol0",15.0207},
            {"kskl_sp18_pol45",14.6655},
            {"kskl_sp18_pol90",14.472},
            {"kskl_sp18_pol135",15.2797},
            {"kskl_fa18_pol0",10.1941},
            {"kskl_fa18_pol45",9.28027},
            {"kskl_fa18_pol90",9.36105},
            {"kskl_fa18_pol135",9.01873}});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name =="kskl_GlueX_I_combined_runperiods") {
        analysis_info.independent_files  = {"kskl_*_pol0","kskl_*_pol45","kskl_*_pol90","kskl_*_pol135"};
        analysis_info.luminosities = std::map<TString,double>({{"kskl_*_pol0",5.1977+15.0207+10.1941},{"kskl_*_pol45",4.95599+14.6655+9.28027},{"kskl_*_pol90",5.42077+14.472+9.36105},{"kskl_*_pol135",5.09782+15.2797+9.01873}});
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/GlueX_I";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 30;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.5)<0.3&&std::fabs(MandelstamNegT-0.45)<0.25&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name == "kskl_from_amptools") {
        analysis_info.independent_files  = {"kskl_pol000","kskl_pol045","kskl_pol090","kskl_pol135"};
        analysis_info.input_path = "/N/u/rdube/Quartz/data/data/kskl/GlueX_I/reformatted";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.5)< 0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.use_luminosities = true;
        analysis_info.luminosities = std::map<TString,double>({{"kskl_pol000",5.1977+15.0207+10.1941},{"kskl_pol045",4.95599+14.6655+9.28027},{"kskl_pol090",5.42077+14.472+9.36105},{"kskl_pol135",5.09782+15.2797+9.01873}});
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name == "kskl_from_amptools_combined") {
        analysis_info.independent_files  = {"kskl_pol*"};
        analysis_info.input_path = "/N/u/rdube/Quartz/data/data/kskl/GlueX_I/reformatted";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.5)< 0.3&&std::fabs(MandelstamNegT-0.45)<0.25&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.use_luminosities = true;
        analysis_info.luminosities = std::map<TString,double>({{"kskl_pol*",5.1977+15.0207+10.1941+4.95599+14.6655+9.28027+5.42077+14.472+9.36105+5.09782+15.2797+9.01873}});
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name == "kpkm_highM_lowestt") {
        analysis_info.independent_files  = {"kpkm_pol0","kpkm_pol45","kpkm_pol90","kpkm_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kpkm/highM";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.3)< 0.3&&std::fabs(MandelstamNegT-0.1)<0.1&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "Chi2pipiMinusChi2KK>10&&Chi2NDF<5&&NumUnusedTracks==0&&NumUnusedShowers==0";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{+}","K^{-}"});
        analysis_info.use_luminosities = false;
    } else if (dataset_name == "kpkm_highM_lowt") {
        analysis_info.independent_files  = {"kpkm_pol0","kpkm_pol45","kpkm_pol90","kpkm_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kpkm/highM";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.3)< 0.3&&std::fabs(MandelstamNegT-0.25)<0.05&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "Chi2pipiMinusChi2KK>10&&Chi2NDF<5&&NumUnusedTracks==0&&NumUnusedShowers==0";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{+}","K^{-}"});
        analysis_info.use_luminosities = false;
    } else if (dataset_name == "kpkm_highM_midt") {
        analysis_info.independent_files  = {"kpkm_pol0","kpkm_pol45","kpkm_pol90","kpkm_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kpkm/highM";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.3)< 0.3&&std::fabs(MandelstamNegT-0.375)<0.075&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "Chi2pipiMinusChi2KK>10&&Chi2NDF<5&&NumUnusedTracks==0&&NumUnusedShowers==0";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{+}","K^{-}"});
        analysis_info.use_luminosities = false;
    } else if (dataset_name == "kpkm_highM_hight") {
        analysis_info.independent_files  = {"kpkm_pol0","kpkm_pol45","kpkm_pol90","kpkm_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kpkm/highM";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy - 8.3)< 0.3&&std::fabs(MandelstamNegT-0.575)<0.125&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "Chi2pipiMinusChi2KK>10&&Chi2NDF<5&&NumUnusedTracks==0&&NumUnusedShowers==0";
        analysis_info.n_bins = 30;
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{+}","K^{-}"});
        analysis_info.use_luminosities = false;
    } else if (dataset_name =="kskl_Fall_2018") {
        analysis_info.independent_files  = {"kskl_fa18_pol0","kskl_fa18_pol45","kskl_fa18_pol90","kskl_fa18_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/GlueX_I";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 30;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.5)<0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.luminosities = std::map<TString,double>({
            {"kskl_fa18_pol0",10.1941},
            {"kskl_fa18_pol45",9.28027},
            {"kskl_fa18_pol90",9.36105},
            {"kskl_fa18_pol135",9.01873}});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name =="kskl_Spring_2017") {
        analysis_info.independent_files  = {"kskl_sp17_pol0","kskl_sp17_pol45","kskl_sp17_pol90","kskl_sp17_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/GlueX_I";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 30;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.5)<0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.luminosities = std::map<TString,double>({
            {"kskl_sp17_pol0",5.07521},
            {"kskl_sp17_pol45",4.83095},
            {"kskl_sp17_pol90",5.29417},
            {"kskl_sp17_pol135",4.97222}});
            std::map<TString,double>({{"kskl_sp17_pol0",5.1977},{"kskl_sp17_pol45",4.95599},{"kskl_sp17_pol90",5.42077},{"kskl_sp17_pol135",5.09782}});
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else if (dataset_name =="kskl_Spring_2018") {
        analysis_info.independent_files  = {"kskl_sp18_pol0","kskl_sp18_pol45","kskl_sp18_pol90","kskl_sp18_pol135"};
        analysis_info.input_path = "/N/slate/rdube/moments/kskl/GlueX_I";
        analysis_info.background_subtract = true;
        analysis_info.meson_mass_min = 1.1;
        analysis_info.meson_mass_max = 2.6;
        analysis_info.n_bins = 30;
        analysis_info.global_cuts= TString::Format("std::fabs(BeamEnergy-8.5)<0.3&&std::fabs(MandelstamNegT-0.6)<0.4&&MesonResonanceMass>%.3f&&MesonResonanceMass<%.3f", analysis_info.meson_mass_min, analysis_info.meson_mass_max);
        analysis_info.non_gen_MC_cuts = "std::fabs(ProtonVertexZ-65)<13&&NumUnusedTracks==0&&NumUnusedShowers<3&&KSFlightSignificance>6&&Chi2NDF<2&&std::fabs(MissingMass-0.5)<0.2";
        analysis_info.reaction = ReactionSpecs({"#gamma","p"},{"p","K^{0}_{S}","K^{0}_{L}"});
        analysis_info.luminosities = std::map<TString,double>({
            {"kskl_sp18_pol0",15.0207},
            {"kskl_sp18_pol45",14.6655},
            {"kskl_sp18_pol90",14.472},
            {"kskl_sp18_pol135",15.2797}});
        analysis_info.use_luminosities = true;
        analysis_info.branching_fraction = 0.6920;
    } else {
        std::cout << "Analysis name not found." << std::endl;
    }
    return analysis_info;
}

std::vector<std::pair<TString, TString>> get_columns_to_define(int maxL, std::string frame, bool is_bootstrap)
{
    std::vector<std::pair<TString, TString>> columns_to_define;
    TString frame_to_use;
    if (frame=="helicity" || frame == "hel") {
        frame_to_use = "hel";
    } else {
        frame_to_use = "gj";
    }
    TString bootstrap_weight = "";
    if (is_bootstrap) {
        columns_to_define.push_back({TString("bootstrap_weight"),TString("int(gRandom->Poisson(1))")});
        bootstrap_weight = "bootstrap_weight*";
    }
    for (int l = 0; l <= maxL; l++) {
        for (int m = 0; m <= l; m++) {
            columns_to_define.push_back({ TString::Format("H_0_%i_%i", l, m), TString::Format("%sd_%i_%i_0*cos_%iphi/6.28318530718", bootstrap_weight.Data(),l, m, m) });
            columns_to_define.push_back({ TString::Format("H_1_%i_%i", l, m), TString::Format("%sd_%i_%i_0*cos_%iphi*cos(2*PolarizationAngleReac)/(3.1415926535*PolarizationDegree)", bootstrap_weight.Data(), l, m, m) });
            if (m != 0) {
                columns_to_define.push_back({ TString::Format("H_2_%i_%i", l, m), TString::Format("%sd_%i_%i_0*sin(%i*helPhi)*sin(2*PolarizationAngleReac)/(-3.1415926535*PolarizationDegree)", bootstrap_weight.Data(), l, m, m) });
            }
            
        }
    }
    return columns_to_define;
}

class MomentsArray {
    public:
    int maxL;
    double helCosTheta;
    double helPhi;
    double PolarizationAngleReac;
    double PolarizationDegree;
    std::vector<std::vector<std::vector<int>>> moments_indices;
    std::vector<std::array<int,3>> inverse_map;
    std::vector<double> H;
    int dimension;
    MomentsArray(int max_l, double hct, double hp, double par, double pd) 
    : maxL(max_l)
    , helCosTheta(hct)
    , helPhi(hp)
    , PolarizationAngleReac(par)
    , PolarizationDegree(pd) 
    {
        dimension = maxL*(3*maxL+7)/2 + 2;
        inverse_map.reserve(dimension);
        int counter = 0;
        moments_indices.resize(3);
        for (int alpha = 0; alpha < 3; alpha ++) {
            moments_indices[alpha].resize(maxL+1);
            for (int L = 0; L <= maxL; L++) {
                moments_indices[alpha][L].reserve(L+1);
                for (int M = 0; M <= L; M++) {
                    if (alpha == 2 && M == 0) {
                        moments_indices[alpha][L].push_back(-999);
                        continue;
                    }
                    moments_indices[alpha][L].push_back(counter);
                    inverse_map.push_back({alpha, L, M});
                    counter+=1;
                }
            }
        }
        H.resize(dimension);
        for (int L = 0; L <= maxL; L++) {
            for (int M=0; M<= L; M++) {
                double d_l_m_0 = d_lm0(L, M, helCosTheta);
                double cosMphi = cos(M*helPhi);
                H[getMomentIndex(0,L,M)] = d_l_m_0*cosMphi/(2*TMath::Pi());
                H[getMomentIndex(1,L,M)] = d_l_m_0*cosMphi*cos(2.*PolarizationAngleReac)/(PolarizationDegree*TMath::Pi());
                if (M != 0) {
                    H[getMomentIndex(2, L, M)] = -1.0*d_l_m_0*sin(M*helPhi)*sin(2.*PolarizationAngleReac)/(PolarizationDegree*TMath::Pi());
                }
            }
        }
    }
    MomentsArray(int max_l) 
    : maxL(max_l)
    , helCosTheta(0)
    , helPhi(0)
    , PolarizationAngleReac(0)
    , PolarizationDegree(0) 
    {
        int counter = 0;
        dimension = maxL*(3*maxL+7)/2 + 2;
        inverse_map.reserve(dimension);
        moments_indices.resize(3);
        for (int alpha = 0; alpha < 3; alpha ++) {
            moments_indices[alpha].resize(maxL+1);
            for (int L = 0; L <= maxL; L++) {
                moments_indices[alpha][L].reserve(L+1);
                for (int M = 0; M <= L; M++) {
                    if (alpha == 2 && M == 0) {
                        moments_indices[alpha][L].push_back(-999);
                        continue;
                    }
                    moments_indices[alpha][L].push_back(counter);
                    inverse_map.push_back({alpha, L, M});
                    counter+=1;
                }
            }
        }
    }
    int getMomentIndex(int alpha, int L, int M) {
        return moments_indices[alpha][L][M];
    }
    double getMoment(int alpha, int L, int M) {
        int moment_to_get = getMomentIndex(alpha,L,M);
        return H[moment_to_get];
    }
    double getMoment(int moment_to_get) {
        return H[moment_to_get];
    }
    const std::array<int,3>& getAlphaLM(int index) const {
        return inverse_map[index];
    }
    void Reset(double hct, double hp, double par, double pd) 
    {
        helCosTheta = hct;
        helPhi = hp;
        PolarizationAngleReac = par;
        PolarizationDegree = pd;
        H.resize(dimension);
        for (int L = 0; L <= maxL; L++) {
            for (int M=0; M<= L; M++) {
                double d_l_m_0 = d_lm0(L, M, helCosTheta);
                double cosMphi = cos(M*helPhi);
                H[getMomentIndex(0,L,M)] = d_l_m_0*cosMphi/(2*TMath::Pi());
                H[getMomentIndex(1,L,M)] = d_l_m_0*cosMphi*cos(2.*PolarizationAngleReac)/(PolarizationDegree*TMath::Pi());
                if (M != 0) {
                    H[getMomentIndex(2, L, M)] = -1.0*d_l_m_0*sin(M*helPhi)*sin(2.*PolarizationAngleReac)/(PolarizationDegree*TMath::Pi());
                }
            }
        }
    }
};

void draw_on_same_canvas(std::vector<TH1D*> hists, std::vector<TString> hist_names, TString fig_name, TFile* fout, TCanvas* canvas, TString output_directory_base) {
    canvas->cd();
    std::unique_ptr<TLegend> legend = std::make_unique<TLegend>(0.2,0.15);
    std::unique_ptr<TLine> zero_line = std::make_unique<TLine>(hists[0]->GetXaxis()->GetXmin(), 0, hists[0]->GetXaxis()->GetXmax(), 0);
    std::vector<Color_t> colors = {kRed+1, kBlue+1, kGreen+3, kMagenta+2, kOrange+7, kOrange+3, kGreen+4, kCyan+3,kBlack, kGray+2, kCyan+1, kTeal-7};
    for (unsigned int i = 0; i < hists.size(); i++) {
        TH1D* hist = hists[i];
        TString hist_name = hist_names[i];
        hist->SetLineColor(colors[i]);
        hist->SetMarkerColor(colors[i]);
        hist->SetStats(0);
        legend->AddEntry(hist, hist_name, "lp");
    }
    set_histogram_bounds(hists);

    for (unsigned int i = 0; i < hists.size(); i++) {
        TH1D* hist = hists[i];
        if (i==0) {
            hist->Draw("E1 X0");
        } else {
            hist->Draw("SAME E1 X0");
        }
    }
    zero_line->Draw();
    legend->Draw();
    fout->cd();
    canvas->Write(fig_name);
    canvas->SaveAs(TString::Format("%s/%s.png", output_directory_base.Data(), fig_name.Data()));
}

void makeDir(TString dirString)
{
    TString dir = gSystem->ExpandPathName(dirString.Data());
    std::cout << "Checking/creating directory: " << dir << std::endl;

    if (gSystem->AccessPathName(dir, kFileExists)) {
        std::cout << "Directory doesn't exist. Creating..." << std::endl;
        int result = gSystem->mkdir(dir, kTRUE);
        if (result != 0) {
            std::cerr << "mkdir failed with code: " << result << std::endl;
        }
    } else {
        std::cout << "Directory already exists." << std::endl;
    }
}

class MomentsVector {
    public:
    int maxL;
    int nThreads;
    int nBins;
    double xMin;
    double xMax;
    double bin_size;
    int dimension;
    bool isBootstrap;
    std::vector<std::vector<std::vector<double>>> thread_moment_values;
    std::vector<std::vector<double>> compiled_moments;
    ReactionSpecs* reaction;
    std::vector<MomentsArray> moments_arrays;
    std::vector<double> moments;
    
    MomentsVector(double n_bins, double x_min, double x_max, int max_l, int n_threads, ReactionSpecs* reac, bool is_bootstrap) 
    : maxL(max_l)
    , nThreads(n_threads)
    , nBins(n_bins)
    , xMin(x_min)
    , xMax(x_max)
    , dimension(3*(max_l+1)*(max_l+2)/2 - max_l-1)
    , isBootstrap(is_bootstrap)
    , thread_moment_values(std::vector<std::vector<std::vector<double>>>(n_threads,std::vector<std::vector<double>>(n_bins, std::vector<double>(3*(max_l+1)*(max_l+2)/2 - max_l-1))))
    , compiled_moments(std::vector<std::vector<double>>(n_bins, std::vector<double>(3*(max_l+1)*(max_l+2)/2 - max_l-1)))
    , reaction(reac)
    , moments_arrays(std::vector<MomentsArray>(n_threads,MomentsArray(max_l)))
    {
        bin_size = (xMax-xMin)/nBins;
        moments.reserve(nBins*dimension);
    }
    void make_moments_by_event(unsigned int thread_number, double PolarizationDegree, double helCosTheta, double helPhi, double PolarizationAngleReac, double MesonMass, double full_weight) {
        if (full_weight == 0) {
            return;
        }
        moments_arrays[thread_number].Reset(helCosTheta, helPhi, PolarizationAngleReac, PolarizationDegree);
        int binNumber = floor((MesonMass-xMin)/bin_size);
        if (binNumber < 0 || binNumber >= nBins) {
            return;
        }
        for (int rowNo = 0; rowNo < dimension; rowNo++) {
            double moment = moments_arrays[thread_number].getMoment(rowNo);
            thread_moment_values[thread_number][binNumber][rowNo] += full_weight*moment;
        }
    }
    void compile_thread_results() {
        for (int bin=0; bin< nBins; bin++) {
            for (int thread_num=0; thread_num < nThreads; thread_num++) {
                for (int index = 0; index < dimension; index++) {
                    compiled_moments[bin][index] += thread_moment_values[thread_num][bin][index];
                }
            }
        }
        for (int index = 0; index < dimension; index++) {
            for (int bin=0; bin< nBins; bin++) {
                moments.push_back(compiled_moments[bin][index]);
            }
        }
    }
};

class AcceptanceMatrix {
    public:
    int maxL;
    int nThreads;
    TH1D* genMC_hist;
    int nBins;
    double xMin;
    double xMax;
    double bin_size;
    int dimension;
    bool is_bootstrap;
    std::vector<std::vector<std::vector<double>>> thread_matrices;
    std::vector<TMatrixD> acceptance_matrices;
    MomentsVector moments_vector;
    
    AcceptanceMatrix(int n_bins, double x_min, double x_max, int max_l, int n_threads, TH1D* genMC_mass_figure, bool is_bootstrap, ReactionSpecs* reac) 
    : maxL(max_l)
    , nThreads(n_threads)
    , genMC_hist(genMC_mass_figure)
    , nBins(n_bins)
    , xMin(x_min)
    , xMax(x_max)
    , dimension(3*(max_l+1)*(max_l+2)/2 - max_l-1)
    , is_bootstrap(is_bootstrap)
    , thread_matrices(std::vector<std::vector<std::vector<double>>>(nThreads, std::vector<std::vector<double>>(n_bins,std::vector<double>(dimension*dimension))))
    , acceptance_matrices(std::vector<TMatrixD>(n_bins, TMatrixD(3*(max_l+1)*(max_l+2)/2 - max_l-1,3*(max_l+1)*(max_l+2)/2 - max_l-1)))
    , moments_vector(n_bins, x_min, x_max, max_l, n_threads, reac, is_bootstrap) {
        bin_size = (xMax-xMin)/nBins;
    }
    void make_matrix_by_event(unsigned int thread_number, double PolarizationDegree, double helCosTheta, double helPhi, double PolarizationAngleReac, double MesonMass, double full_weight) {
        if (full_weight == 0) {
            return;
        }
        moments_vector.moments_arrays[thread_number].Reset(helCosTheta, helPhi, PolarizationAngleReac, PolarizationDegree);
        int binNumber = floor((MesonMass-xMin)/bin_size)+1;
        if (binNumber < 1 || binNumber > nBins) {
            return;
        }
        int dimension = moments_vector.moments_arrays[thread_number].dimension;
        for (int rowNo = 0; rowNo < dimension; rowNo++) {
            const std::array<int,3>& indices_1 = moments_vector.moments_arrays[thread_number].getAlphaLM(rowNo);
            int alpha = indices_1[0];
            int L = indices_1[1];
            int M = indices_1[2];
            double moment_1 = moments_vector.moments_arrays[thread_number].getMoment(rowNo);
            moments_vector.thread_moment_values[thread_number][binNumber-1][rowNo]+= full_weight*moment_1;
            double transpose_prefactor = matrix_element_prefactor(alpha, L, M, PolarizationDegree);
            for (int colNo = 0; colNo <= rowNo; colNo++) {
                const std::array<int,3>& indices_2 = moments_vector.moments_arrays[thread_number].getAlphaLM(colNo);
                int alphaPrime = indices_2[0];
                int LPrime = indices_2[1];
                int MPrime = indices_2[2];
                double moment_2 = moments_vector.moments_arrays[thread_number].getMoment(colNo);
                double nominal_prefactor = matrix_element_prefactor(alphaPrime, LPrime, MPrime, PolarizationDegree);
                thread_matrices[thread_number][binNumber-1][rowNo*dimension+colNo] += full_weight*nominal_prefactor*moment_1*moment_2;
                if (rowNo != colNo) {
                    thread_matrices[thread_number][binNumber-1][colNo*dimension+rowNo] += full_weight*transpose_prefactor*moment_1*moment_2;
                }
            }
        }
    }
    void makeMatrix() {
        for (int bin=0; bin< nBins; bin++) {
            for (int thread_num=0; thread_num < nThreads; thread_num++) {
                for (int rowNo = 0; rowNo < dimension; rowNo++) {
                    for (int colNo = 0; colNo < dimension; colNo++) {
                        acceptance_matrices[bin](rowNo,colNo)+=thread_matrices[thread_num][bin][rowNo*dimension+colNo];
                    }
                }
            }
            moments_vector.compile_thread_results();
            double n_gen_events_in_bin = genMC_hist->GetBinContent(bin+1);
            acceptance_matrices[bin] *= 1./n_gen_events_in_bin;
        }
    }
    double matrix_element_prefactor(int alpha, int L, int M, double PolarizationDegree) {
        double prefactor = 2.0*TMath::Pi()*TMath::Pi()*(2.0*L+1);
        if (M != 0) {
            prefactor *= 2.0;
        }
        if (alpha == 0) {
            prefactor *= 2.0;
        } else {
            prefactor *= PolarizationDegree*PolarizationDegree;
        }
        return prefactor;
    }
};

void compare_results_files(std::vector<TString> file_paths, std::vector<TString> names, TString output_dir, int L_max=6) {
    std::vector<Color_t> colors = {kRed+1, kBlue+1, kGreen+3, kMagenta+2, kOrange+7, kOrange+3, kGreen+4, kCyan+3,kBlack, kGray+2, kCyan+1, kTeal-7};
    std::vector<std::unique_ptr<TFile>> files_to_compare;
    for (TString file_name : file_paths) {
        files_to_compare.push_back(std::unique_ptr<TFile>(TFile::Open(file_name,"READ")));
    }
    bool use_two_columns = (files_to_compare.size() > 6);
    TCanvas canvas("canvas","canvas",700,500);
    TCanvas canvas_raw("canvas_raw","canvas_raw",700,500);
    for (int alpha = 0; alpha <3; alpha++) {
        for (int L = 0; L <= L_max; L++) {
            for (int M = 0; M <= L; M++) {
                if (alpha == 2 && M == 0) {
                    continue;
                }
                THStack moments("moments_stack",TString::Format("#LT_{}H^{%i}(%i%i)#GT for #gamma p -> p K_{S} K_{L}",alpha, L, M).Data());
                THStack moments_raw("moments_stack_raw",TString::Format("H^{%i}(%i%i) for #gamma p -> p K_{S} K_{L}",alpha, L, M).Data());
                double legend_width = (use_two_columns) ? 0.4 : 0.2;
                TLegend legend(legend_width,0.15);
                TLegend legend_raw(legend_width,0.15);
                if (use_two_columns) {
                    legend.SetNColumns(2);
                    legend_raw.SetNColumns(2);
                }
                bool any_present = false;
                bool title_extracted = false;
                TString x_axis_title;
                std::vector<TH1D*> histograms;
                std::vector<TH1D*> histograms_raw;
                for (unsigned int i = 0; i < files_to_compare.size(); i++) {
                    TH1D* moment_histogram = (TH1D*)files_to_compare[i]->Get(TString::Format("H_%i_%i_%i_acceptance_corrected",alpha,L,M));
                    if (!moment_histogram) {
                        continue;
                    }
                    histograms.push_back(moment_histogram);
                    if (!title_extracted) {
                        x_axis_title = moment_histogram->GetXaxis()->GetTitle();
                        title_extracted=true;
                    }
                    moment_histogram->SetLineColor(colors[i]);
                    moment_histogram->SetMarkerColor(colors[i]);
                    legend.AddEntry(moment_histogram, names[i], "lp");
                    moments.Add(moment_histogram);
                    TH1D* moment_histogram_raw = (TH1D*)files_to_compare[i]->Get(TString::Format("H_%i_%i_%i_raw_acceptance_corrected",alpha,L,M));
                    histograms_raw.push_back(moment_histogram_raw);
                    moment_histogram_raw->SetLineColor(colors[i]);
                    moment_histogram_raw->SetMarkerColor(colors[i]);
                    legend_raw.AddEntry(moment_histogram_raw, names[i], "lp");
                    moments_raw.Add(moment_histogram_raw);
                    any_present = true;
                }
                set_histogram_bounds(histograms);
                set_histogram_bounds(histograms_raw);
                if (!any_present) {
                    continue;
                }
                canvas.cd();
                moments.SetMaximum(histograms[0]->GetMaximum());
                moments.SetMinimum(histograms[0]->GetMinimum());
                moments.Draw("nostack E1 X0");
                TLine line(moments.GetXaxis()->GetXmin(),0,moments.GetXaxis()->GetXmax(),0);
                moments.GetXaxis()->SetTitle(x_axis_title);
                moments.GetYaxis()->SetTitle(TString::Format("#LT_{}H^{%i}(%i%i)#GT",alpha,L,M).Data());
                moments.Draw("nostack noclear E1 X0");
                line.Draw();
                legend.Draw();
                canvas.SaveAs(TString::Format("%s/H_%i_%i_%i.png",output_dir.Data(), alpha, L, M));

                canvas_raw.cd();
                moments_raw.SetMaximum(histograms_raw[0]->GetMaximum());
                moments_raw.SetMinimum(histograms_raw[0]->GetMinimum());
                moments_raw.Draw("nostack E1 X0");
                moments_raw.GetXaxis()->SetTitle(x_axis_title);
                moments_raw.GetYaxis()->SetTitle(TString::Format("H^{%i}(%i%i)",alpha,L,M).Data());
                moments_raw.Draw("nostack noclear E1 X0");
                line.Draw();
                legend_raw.Draw();
                canvas_raw.SaveAs(TString::Format("%s/H_%i_%i_%i_raw.png",output_dir.Data(), alpha, L, M));
            }
        }
    }
    for (unsigned int i = 0; i < files_to_compare.size(); i++) {
        files_to_compare[i]->Close();
    }
}

class singleFileMomentsInterface {
    public:
    AnalysisInfo* analysis_info;
    TString input_file_directory;
    std::unique_ptr<TH1D> genMC_mass_histogram;
    std::vector<TMatrixD> inverse_acceptance_matrices;
    std::vector<TMatrixD> acceptance_matrices;
    int nThreads;
    int maxL;
    int dimension;
    int bootstrap_number;
    bool is_bootstrap;
    TString file_label;
    TString output_directory;
    TString base_dir;
    int host_maxL;
    std::map<TString,std::vector<double>> moments;
    MomentsArray moments_array;
    MomentsFileManager file_manager;

    singleFileMomentsInterface(AnalysisInfo* analysis_info_ptr, const char* dataset_name, int max_l, int n_threads, int boot_num, TString f_label)
    : maxL(max_l)
    , analysis_info(analysis_info_ptr)
    , nThreads(n_threads)
    , bootstrap_number(boot_num)
    , is_bootstrap(bootstrap_number>-1)
    , file_label(f_label)
    , input_file_directory((analysis_info->copy_input_files) ? TString::Format("%s/%s/data_files",analysis_info->working_directory.Data(),dataset_name) : analysis_info->input_path) 
    , dimension(3*(maxL+1)*(maxL+2)/2 - maxL-1)
    , output_directory((bootstrap_number > -1) ? TString::Format("%s/%s/%i/bootstraps/%i",analysis_info->working_directory.Data(), dataset_name,maxL, bootstrap_number) : TString::Format("%s/%s/%i/full",analysis_info->working_directory.Data(), dataset_name,maxL))
    , base_dir(TString::Format("%s/%s",analysis_info->working_directory.Data(), dataset_name))
    , moments_array(maxL)
    {
    }
    std::vector<double> makeAcceptanceMatrices(ROOT::RDF::RNode& dataframe) {

        // Run AcceptanceMatrix

        AcceptanceMatrix acceptance_matrix(analysis_info->n_bins, analysis_info->meson_mass_min, analysis_info->meson_mass_max, maxL, nThreads, genMC_mass_histogram.get(), is_bootstrap, &analysis_info->reaction);
        AcceptanceMatrix* acceptance_matrix_ptr = &acceptance_matrix;
        dataframe.ForeachSlot([acceptance_matrix_ptr](unsigned int thread_num, double PolarizationDegree, double helCosTheta, double helPhi, double PolarizationAngleReac, double MesonMass, double full_weight){acceptance_matrix_ptr->make_matrix_by_event(thread_num,PolarizationDegree, helCosTheta, helPhi,PolarizationAngleReac, MesonMass, full_weight);},{"PolarizationDegree","helCosTheta","helPhi","PolarizationAngleReac","MesonResonanceMass","FullWeight"});
        acceptance_matrix.makeMatrix();
        MomentsVector& moments_vector = acceptance_matrix.moments_vector;
   
        // Save acceptance matrices
    
        std::unique_ptr<TFile> acceptance_matrix_fout(TFile::Open(TString::Format("%s/accMC/acceptance_matrix_%s.root",output_directory.Data(),file_label.Data()),"RECREATE"));
        acceptance_matrix_fout->cd();
        inverse_acceptance_matrices.reserve(acceptance_matrix.acceptance_matrices.size());
        for (unsigned int i = 0; i < acceptance_matrix.acceptance_matrices.size(); i++) {
            acceptance_matrix.acceptance_matrices[i].Write(TString::Format("acceptanceMatrix_%i",i));
            TH2D matrixHist(acceptance_matrix.acceptance_matrices[i]);
            matrixHist.SetDirectory(nullptr);
            matrixHist.Write(TString::Format("acceptanceMatrixHistogram_%i",i));
            TMatrixD inverse_matrix = acceptance_matrix.acceptance_matrices[i];
            inverse_matrix.Invert();
            inverse_matrix.Write(TString::Format("acceptanceMatrixInverse_%i",i));
            TH2D matrixHistInverse(inverse_matrix);
            matrixHistInverse.SetDirectory(nullptr);
            matrixHistInverse.Write(TString::Format("acceptanceMatrixHistogramInverse_%i",i));
            inverse_acceptance_matrices.push_back(std::move(inverse_matrix));
        }
        acceptance_matrix_fout->Close();
        acceptance_matrices = acceptance_matrix.acceptance_matrices;
        return moments_vector.moments;
    }

    std::vector<double> makeMomentsVector(ROOT::RDF::RNode& dataframe) {

        //Calculate flat moments array

        MomentsVector moments_vector(analysis_info->n_bins, analysis_info->meson_mass_min, analysis_info->meson_mass_max, maxL, nThreads, &analysis_info->reaction, is_bootstrap);
        MomentsVector* moments_vector_pointer = &moments_vector;
        dataframe.ForeachSlot([moments_vector_pointer](unsigned int thread_num, double PolarizationDegree, double helCosTheta, double helPhi, double PolarizationAngleReac, double MesonMass, double full_weight){moments_vector_pointer->make_moments_by_event(thread_num,PolarizationDegree, helCosTheta, helPhi,PolarizationAngleReac, MesonMass, full_weight);},{"PolarizationDegree","helCosTheta","helPhi","PolarizationAngleReac","MesonResonanceMass","FullWeight"});
        moments_vector.compile_thread_results();
        return moments_vector.moments;
    }
    
    std::vector<double> doAcceptanceCorrection(std::vector<double>& flat_array, std::vector<TMatrixD>& custom_inverse_acceptance_matrices, int custom_dimension) {

        // Do acceptance correction on data
        // Note: data must be run after accMC for this to work

        std::vector<TMatrixD> moments_vectors = extractVectorsFromFlatArray(flat_array, custom_dimension);
        std::vector<double> acceptance_corrected_moments;
        acceptance_corrected_moments.resize(analysis_info->n_bins * custom_dimension);
        for (int binNo=0; binNo<analysis_info->n_bins; binNo++) {
            TMatrixD corrected_moments_vector = custom_inverse_acceptance_matrices[binNo] * moments_vectors[binNo];
            for (int moment_index = 0; moment_index < custom_dimension; moment_index++) {
                acceptance_corrected_moments[analysis_info->n_bins*moment_index+binNo] = corrected_moments_vector(moment_index,0);
            }
        }
        return acceptance_corrected_moments;
    }
    std::vector<double> doAcceptanceCorrection(std::vector<double>& flat_array) {
        return doAcceptanceCorrection(flat_array, inverse_acceptance_matrices,dimension);
    }

    void run() {

        for (TString data_type : {"genMC", "accMC", "data"}) {
            std::cout << "  - " << data_type << std::endl;

            // Load the dataframe for the specified data type and independent file

            ROOT::RDataFrame dataframe("decayAngles", TString::Format("%s/%s_%s.root",input_file_directory.Data(), data_type.Data(),file_label.Data()));
            ROOT::RDF::RNode rnode = prepareDataFrame(dataframe, data_type);


            // Create kinematic variable histograms if not bootstrap instance
            // Exception: genMC mass histogram is always created, as it is used in acceptance matrix

            ROOT::RDF::RResultPtr<TH1D> massHistPtr;
            ROOT::RDF::RResultPtr<TH1D> mass2HistPtr;
            ROOT::RDF::RResultPtr<TH1D> mass3HistPtr;
            ROOT::RDF::RResultPtr<TH2D> angularDistPtr;
            ROOT::RDF::RResultPtr<TH1D> negTHistPtr;

            if (!is_bootstrap) {
                massHistPtr = rnode.Histo1D<double>(ROOT::RDF::TH1DModel("MesonMass", TString::Format("Meson Mass for %s; %s Mass (GeV/c^{2}); Counts", analysis_info->reaction.getReaction().Data(),analysis_info->reaction.massString({2,3}).Data()).Data(), analysis_info->n_bins, analysis_info->meson_mass_min, analysis_info->meson_mass_max), "MesonResonanceMass", "FullWeight");
                mass2HistPtr = rnode.Histo1D<double>(ROOT::RDF::TH1DModel("Baryon2Mass", TString::Format("Baryon Mass for %s; %s (GeV/c^{2}); Counts", analysis_info->reaction.getReaction().Data(),analysis_info->reaction.massString({1,2}).Data()).Data(), analysis_info->n_bins, 1.4, 3.5), "BaryonResonanceMass2", "FullWeight");
                mass3HistPtr = rnode.Histo1D<double>(ROOT::RDF::TH1DModel("Baryon3Mass", TString::Format("Baryon Mass for %s; %s (GeV/c^{2}); Counts", analysis_info->reaction.getReaction().Data(),analysis_info->reaction.massString({1,3}).Data()).Data(), analysis_info->n_bins, 1.4, 3.5), "BaryonResonanceMass3", "FullWeight");
                angularDistPtr = rnode.Histo2D<double>(ROOT::RDF::TH2DModel("AngularDistribution", TString::Format("Angular Distribution for  %s; cos #theta; #phi", analysis_info->reaction.getReaction().Data()).Data(), analysis_info->n_bins, -1, 1, analysis_info->n_bins, -3.1416, 3.1416), "helCosTheta", "helPhi", "FullWeight");
                negTHistPtr = rnode.Histo1D<double>(ROOT::RDF::TH1DModel("NegT", TString::Format("-t for %s; -t' (GeV^{2}); Counts", analysis_info->reaction.getReaction().Data()).Data(), analysis_info->n_bins, 0.2, 1.0), "MandelstamNegT", "FullWeight");
            } else if (data_type == "genMC") {
                massHistPtr = rnode.Histo1D<double>(ROOT::RDF::TH1DModel("MesonMass", TString::Format("Meson Mass for %s; %s Mass (GeV/c^{2}); Counts", analysis_info->reaction.getReaction().Data(),analysis_info->reaction.massString({2,3}).Data()).Data(), analysis_info->n_bins, analysis_info->meson_mass_min, analysis_info->meson_mass_max), "MesonResonanceMass", "FullWeight");
            }

            // Run MomentsVector or AcceptanceMatrix object based on the data type, and extract moments
            // Note: genMC MUST be run before accMC, otherwise AcceptanceMatrix run will fail

            moments[data_type] = (data_type == "accMC") ? makeAcceptanceMatrices(rnode) : makeMomentsVector(rnode);
            if (analysis_info->use_luminosities) {
                for (unsigned int i = 0; i < moments[data_type].size(); i++) {
                    moments[data_type][i] *= 6.2832/(analysis_info->luminosities[file_label]*analysis_info->branching_fraction);
                }
            }
            
            // Save moments to file

            file_manager.write_values(moments[data_type], TString::Format("%s/%s/%s.moments",output_directory.Data(), data_type.Data(), file_label.Data()));

            // Save kinematic variable histograms

            if (!is_bootstrap) {
                std::unique_ptr<TFile> fout(TFile::Open(TString::Format("%s/%s/moments_%s.root",output_directory.Data(), data_type.Data(), file_label.Data()),"RECREATE"));
                fout->cd();
                TH1D* massHist = massHistPtr.GetPtr();
                TH1D* baryonHist2 = mass2HistPtr.GetPtr();
                TH1D* baryonHist3 = mass3HistPtr.GetPtr();
                TH2D* angularDist = angularDistPtr.GetPtr();
                TH1D* negTHist = negTHistPtr.GetPtr();
                negTHist->Write();
                baryonHist2->Write();
                baryonHist3->Write();
                angularDist->Write();
                massHist->Write();
                fout->Close();
                gROOT->cd();
                if (data_type == "genMC") {
                    genMC_mass_histogram = std::unique_ptr<TH1D>((TH1D*)massHist->Clone());
                    genMC_mass_histogram->SetDirectory(nullptr);
                }
            } else if (data_type == "genMC") {
                TH1D* massHist = massHistPtr.GetPtr();
                genMC_mass_histogram = std::unique_ptr<TH1D>((TH1D*)massHist->Clone());
                genMC_mass_histogram->SetDirectory(nullptr);
            }

            // Do acceptance correction

            if (data_type != "genMC") {
                std::vector<double> corrected_moments = doAcceptanceCorrection(moments[data_type]);

                // Save corrected moments to file

                file_manager.write_values(corrected_moments, TString::Format("%s/%s/%s.moments.corrected",output_directory.Data(), data_type.Data(), file_label.Data()));
            }
        }
    }
    void parasite(int lower_maxL) {
        TString new_base_dir = (bootstrap_number > -1) ? TString::Format("%s/%i/bootstraps/%i",base_dir.Data(),lower_maxL,bootstrap_number) : TString::Format("%s/%i/full",base_dir.Data(),lower_maxL);
        std::vector<TMatrixD> new_inverse_acceptance_matrices;
        new_inverse_acceptance_matrices.reserve(analysis_info->n_bins);
        MomentsArray smaller_moment_array(lower_maxL);
        MomentsArray& larger_moment_array = moments_array;
        std::cout << "Beginning maxL=" << lower_maxL << " parasite:" << std::endl;
        for (TString data_type : {"genMC", "accMC", "data"}) {
            std::cout << "  - " << data_type << std::endl;

            // Run MomentsVector or AcceptanceMatrix object based on the data type, and extract moments
            // Note: genMC MUST be run before accMC, otherwise AcceptanceMatrix run will fail
            
            std::vector<double> flat_moments_array;
            flat_moments_array.reserve(analysis_info->n_bins*(3*(lower_maxL+1)*(lower_maxL+2)/2 - lower_maxL-1));
            for (int alpha = 0; alpha < 3; alpha++) {
                for (int L = 0; L <= lower_maxL; L++) {
                    for (int M = 0; M <= L; M++) {
                        if (alpha == 2 && M==0) {
                            continue;
                        }
                        int moment_index = moments_array.getMomentIndex(alpha, L, M);
                        for (int line_number = analysis_info->n_bins * moment_index; line_number < analysis_info->n_bins * (1+moment_index); line_number++) {
                            flat_moments_array.push_back(moments[data_type][line_number]);
                        }
                    }
                }
            }
            // Save moments to file

            file_manager.write_values(flat_moments_array, TString::Format("%s/%s/%s.moments",new_base_dir.Data(), data_type.Data(), file_label.Data()));

            // Save kinematic variable histograms

            if (!is_bootstrap) {
                gSystem->Exec(TString::Format("cp %s/%s/moments_%s.root %s/%s/moments_%s.root",output_directory.Data(), data_type.Data(), file_label.Data(),new_base_dir.Data(), data_type.Data(), file_label.Data()));
            }

            if (data_type == "accMC") {
                std::unique_ptr<TFile> acceptance_matrix_fout(TFile::Open(TString::Format("%s/accMC/acceptance_matrix_%s.root",new_base_dir.Data(),file_label.Data()),"RECREATE"));
                acceptance_matrix_fout->cd();
                for (int i = 0; i < analysis_info->n_bins; i++) {
                    TMatrixD output_matrix(smaller_moment_array.dimension,smaller_moment_array.dimension);
                    TMatrixD input_matrix = acceptance_matrices[i];
                    for (int alpha = 0; alpha < 3; alpha++) {
                        int smaller_lower_bound_x;
                        int larger_lower_bound_x;
                        if (alpha == 0) {
                            smaller_lower_bound_x=0;
                            larger_lower_bound_x = 0;
                        } else {
                            smaller_lower_bound_x= smaller_moment_array.getMomentIndex(alpha-1,lower_maxL,lower_maxL)+1;
                            larger_lower_bound_x = larger_moment_array.getMomentIndex(alpha-1,maxL,maxL)+1;
                        } 
                        int larger_upper_bound_x = larger_moment_array.getMomentIndex(alpha, lower_maxL, lower_maxL);
                        for (int alphaPrime = 0; alphaPrime < 3; alphaPrime++) {
                            int smaller_lower_bound_y;
                            int larger_lower_bound_y;
                            if (alphaPrime == 0) {
                                smaller_lower_bound_y=0;
                                larger_lower_bound_y = 0;
                            } else {
                                smaller_lower_bound_y= smaller_moment_array.getMomentIndex(alphaPrime-1,lower_maxL,lower_maxL)+1;
                                larger_lower_bound_y = larger_moment_array.getMomentIndex(alphaPrime-1,maxL,maxL)+1;
                            } 
                            int larger_upper_bound_y = larger_moment_array.getMomentIndex(alphaPrime, lower_maxL, lower_maxL);
                            output_matrix.SetSub(smaller_lower_bound_x, smaller_lower_bound_y, input_matrix.GetSub(larger_lower_bound_x, larger_upper_bound_x, larger_lower_bound_y, larger_upper_bound_y));
                        }
                    }
                    output_matrix.Write(TString::Format("acceptanceMatrix_%i",i));
                    TH2D matrixHist(output_matrix);
                    matrixHist.SetDirectory(nullptr);
                    matrixHist.Write(TString::Format("acceptanceMatrixHistogram_%i",i));
                    TMatrixD inverse_matrix = output_matrix;
                    inverse_matrix.Invert();
                    inverse_matrix.Write(TString::Format("acceptanceMatrixInverse_%i",i));
                    TH2D matrixHistInverse(inverse_matrix);
                    matrixHistInverse.SetDirectory(nullptr);
                    matrixHistInverse.Write(TString::Format("acceptanceMatrixHistogramInverse_%i",i));
                    new_inverse_acceptance_matrices.push_back(std::move(inverse_matrix));
                }
                acceptance_matrix_fout->Close();
            }

            // Do acceptance correction

            if (data_type != "genMC") {
                std::vector<double> corrected_moments = doAcceptanceCorrection(flat_moments_array, new_inverse_acceptance_matrices, smaller_moment_array.dimension);

                // Save corrected moments to file

                file_manager.write_values(corrected_moments, TString::Format("%s/%s/%s.moments.corrected",new_base_dir.Data(), data_type.Data(), file_label.Data()));
            }
        }
    }

    private:
    ROOT::RDF::RNode prepareDataFrame(ROOT::RDataFrame& dataframe, TString& data_type) {
        ROOT::RDF::RNode rnode = dataframe;

        // Place cuts on the dataframe based on the data type

        if (analysis_info->global_cuts.Length() > 0) {
            rnode = rnode.Filter(analysis_info->global_cuts.Data());
        }
        if (analysis_info->non_gen_MC_cuts.Length() > 0 && data_type != "genMC") {
            rnode = rnode.Filter(analysis_info->non_gen_MC_cuts.Data());
        }

        // Construct a combined weight based on background subtraction and bootstrap

        TString full_weight_string = "1.0";
        if (is_bootstrap) {
            full_weight_string += "*int(gRandom->Poisson(1))";
        }
        if (analysis_info->background_subtract) {
            full_weight_string += "*Weight";
        }
        rnode = rnode.Define("FullWeight",full_weight_string.Data());
        return rnode;
    }
    std::vector<TMatrixD> extractVectorsFromFlatArray(const std::vector<double>& flat_array, int custom_dimension) {
        // Takes in the flat array format and extracts TMatrixD vectors from it
        std::vector<TMatrixD> extracted_vectors;
        extracted_vectors.reserve(analysis_info->n_bins);
        for (int bin=0; bin<analysis_info->n_bins; bin++) {
            extracted_vectors.emplace_back(custom_dimension,1);
        }

        // Unpack flat moments array

        for (int i=0; i < custom_dimension; i++) {
            for (int bin=0; bin<analysis_info->n_bins; bin++) {
                extracted_vectors[bin](i,0) = flat_array[i*analysis_info->n_bins+bin];
            }
        }
        return extracted_vectors;
    }
    std::vector<TMatrixD> extractVectorsFromFlatArray(const std::vector<double>& flat_array) {
        return extractVectorsFromFlatArray(flat_array, dimension);
    }
};

#endif
