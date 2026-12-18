#include <TBranch.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TTree.h>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <memory>
#include <cmath>
#include <array>
#include <TH1D.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TLorentzRotation.h>
#include "FSAnalysis/FSHistogramAnalysis.h"
#include "FSBasic/FSHistogram.h"
#include "FSBasic/FSString.h"
#include "FSBasic/FSTree.h"
#include "FSBasic/FSMath.h"
#include "FSMode/FSModeInfo.h"


double d_lm0(int L, int M, double costheta)
{
    return pow(-1., M) * sqrt(TMath::Factorial(L - M) / TMath::Factorial(L + M)) * std::assoc_legendre(L, M, costheta);
}

double adjust_polarization_angle(const char* run_period, double nominal_polarization_angle) {
    // Taken from https://halldweb.jlab.org/doc-private/DocDB/ShowDocument?docid=3977
    std::string run_period_string(run_period);
    
    if (run_period_string == "Spring_2017") {
        if (std::fabs(nominal_polarization_angle) < 0.0001) {
            return 1.8;
        } else if (std::fabs(nominal_polarization_angle-45) < 0.0001) {
            return 47.9;
        } else if (std::fabs(nominal_polarization_angle-90) < 0.0001) {
            return 94.5;
        } else if (std::fabs(nominal_polarization_angle-135) < 0.0001) {
            return 138.4;
        } else {
            return -999.0;
        }
    } else if (run_period_string == "Spring_2018") {
        if (std::fabs(nominal_polarization_angle) < 0.0001) {
            return 4.1;
        } else if (std::fabs(nominal_polarization_angle-45) < 0.0001) {
            return 48.5;
        } else if (std::fabs(nominal_polarization_angle-90) < 0.0001) {
            return 94.2;
        } else if (std::fabs(nominal_polarization_angle-135) < 0.0001) {
            return 137.6;
        } else {
            return -999.0;
        }
    } else if (run_period_string == "Fall_2018") {
        if (std::fabs(nominal_polarization_angle) < 0.0001) {
            return 3.3;
        } else if (std::fabs(nominal_polarization_angle-45) < 0.0001) {
            return 48.3;
        } else if (std::fabs(nominal_polarization_angle-90) < 0.0001) {
            return 92.9;
        } else if (std::fabs(nominal_polarization_angle-135) < 0.0001) {
            return 137.9;
        } else {
            return -999.0;
        }
    } else if (run_period_string == "Spring_2020") {
        if (std::fabs(nominal_polarization_angle) < 0.0001) {
            return 1.4;
        } else if (std::fabs(nominal_polarization_angle-45) < 0.0001) {
            return 47.1;
        } else if (std::fabs(nominal_polarization_angle-90) < 0.0001) {
            return 93.4;
        } else if (std::fabs(nominal_polarization_angle-135) < 0.0001) {
            return 137.8;
        } else {
            return -999.0;
        }
    } else {
        return -999.0;
    }
}

namespace {
struct PolHists {
    std::array<std::unique_ptr<TH1D>, 4> h;  // 0, 45, 90, 135
    bool ok = false;
};

PolHists load_pol_hists(const std::string& run_period)
{
    PolHists p;
    const char* path = nullptr;
    if      (run_period == "Spring_2020") path = "/N/slate/rdube/makePolVals2020V2/outFiles/sp20TPol.root";
    else if (run_period == "Spring_2017") path = "/N/slate/rdube/makePolValsV9/outFiles/sp17TPol.root";
    else if (run_period == "Fall_2018")   path = "/N/slate/rdube/makePolValsV9/outFiles/fa18TPol.root";
    else if (run_period == "Spring_2018") path = "/N/slate/rdube/makePolValsV9/outFiles/sp18TPol75.root";
    else { std::cerr << "Unknown run period " << run_period << std::endl; return p; }

    std::unique_ptr<TFile> f(TFile::Open(path, "READ"));
    if (!f || f->IsZombie()) { std::cerr << "Failed to open " << path << std::endl; return p; }

    const char* names[4] = {"hPol0", "hPol45", "hPol90", "hPol135"};
    for (int i = 0; i < 4; ++i) {
        auto* src = dynamic_cast<TH1D*>(f->Get(names[i]));
        if (!src) { std::cerr << "Missing " << names[i] << std::endl; return p; }
        p.h[i].reset(static_cast<TH1D*>(src->Clone(Form("%s_clone", names[i]))));
        p.h[i]->SetDirectory(nullptr);
    }
    p.ok = true;
    return p;
}

const PolHists& get_pol_hists(const std::string& run_period)
{
    static const PolHists P = load_pol_hists(run_period);  // thread-safe, runs once
    return P;
}
} // namespace

double get_polarization(double labPolAngle, double photon_energy, const char* run_period)
{
    const PolHists& P = get_pol_hists(run_period);
    if (!P.ok) return -9999999.;

    int idx;
    if      (std::fabs(labPolAngle -   0.) < 1e-4) idx = 0;
    else if (std::fabs(labPolAngle -  45.) < 1e-4) idx = 1;
    else if (std::fabs(labPolAngle -  90.) < 1e-4) idx = 2;
    else if (std::fabs(labPolAngle - 135.) < 1e-4) idx = 3;
    else return 999999999.;

    const TH1D* hist = P.h[idx].get();
    return hist->GetBinContent(hist->FindFixBin(photon_energy));
}

double polphi(const double& PxPA, const double& PyPA, const double& PzPA, const double& EnPA,
    const double& PxPB, const double& PyPB, const double& PzPB, const double& EnPB,
    const double& PxPC, const double& PyPC, const double& PzPC, const double& EnPC,
    const double& PxPD, const double& PyPD, const double& PzPD, const double& EnPD, const double& labPolAngle)
{
    // https://github.com/JeffersonLab/halld_sim/blob/e84dafa3acdcdc126a300b5fc1f02ba89e29a490/src/libraries/AMPTOOLS_AMPS/TwoPiAngles.cc
    TLorentzVector beam(PxPA, PyPA, PzPA, EnPA);
    TLorentzVector recoil(PxPB, PyPB, PzPB, EnPB);
    TLorentzVector p1(PxPC, PyPC, PzPC, EnPC);
    TLorentzVector p2(PxPD, PyPD, PzPD, EnPD);

    TLorentzVector resonance = p1 + p2;
    TLorentzRotation resonanceBoost(-resonance.BoostVector());
    TLorentzVector recoil_res = resonanceBoost * recoil;

    // normal to the production plane
    TVector3 y = (beam.Vect().Unit().Cross(-recoil.Vect().Unit())).Unit();

    TVector3 eps(1.0, 0.0, 0.0); // reference beam polarization vector at 0 degrees
    double correctPolAngle = atan2(y.Dot(eps), beam.Vect().Unit().Dot(eps.Cross(y))) + labPolAngle * 0.017453293;
    return correctPolAngle;
}
std::array<double,3> helicity_angles(const double& PxPB, const double& PyPB, const double& PzPB, const double& EnPB,
    const double& PxP1, const double& PyP1, const double& PzP1, const double& EnP1,
    const double& PxP2, const double& PyP2, const double& PzP2, const double& EnP2,
    const double& PxP3, const double& PyP3, const double& PzP3, const double& EnP3, const double& PolarizationAngleLab_adjusted) {
        TLorentzVector beam(PxPB, PyPB, PzPB, EnPB); 
        TLorentzVector recoil(PxP1, PyP1, PzP1, EnP1);
        TLorentzVector p1(PxP2, PyP2, PzP2, EnP2);
        TLorentzVector p2(PxP3, PyP3, PzP3, EnP3);
        TLorentzVector resonance = p1 + p2;
        TLorentzRotation resonanceBoost( -resonance.BoostVector() );
        TLorentzVector beam_res = resonanceBoost * beam;
        TLorentzVector recoil_res = resonanceBoost * recoil;
        TLorentzVector p1_res = resonanceBoost * p1;
        // normal to the production plane
        TVector3 y = (beam.Vect().Unit().Cross(-recoil.Vect().Unit())).Unit();
        // choose helicity frame: z-axis opposite recoil proton in rho rest frame
        TVector3 z = -1. * recoil_res.Vect().Unit();
        TVector3 x = y.Cross(z).Unit();
        TVector3 angles( (p1_res.Vect()).Dot(x),(p1_res.Vect()).Dot(y),(p1_res.Vect()).Dot(z) );
        TVector3 eps(1.0, 0.0, 0.0); // reference beam polarization vector at 0 degrees
        double PolarizationAngleReac = std::fmod(atan2(y.Dot(eps), beam.Vect().Unit().Dot(eps.Cross(y))) + PolarizationAngleLab_adjusted * 0.017453293+6.2832,6.2832);
        double helCosTheta = angles.CosTheta();
        double helPhi = angles.Phi();
        return {helCosTheta,helPhi,PolarizationAngleReac};
    }

void calculate_columns(
    const char* input_filename,
    const char* output_filename,
    const char* final_state,
    const char* run_period="Spring_2020")
{
    int nThreads = std::stoi(std::getenv("SLURM_CPUS_PER_TASK"));
    ROOT::EnableImplicitMT(nThreads);
    int maxL=8;
    std::cout << "========================================" << std::endl;
    std::cout << "Calculating angles from FSRoot tree" << std::endl;
    std::cout << "Input:  " << input_filename << std::endl;
    std::cout << "Output: " << output_filename << std::endl;
    std::cout << "Final State:   " << final_state << std::endl;
    std::vector<std::string> columns_to_save = {"PolarizationAngleLab","labCosTheta","labPhi","helCosTheta","helPhi","PolarizationAngleReac","BeamEnergy","gjCosTheta","gjPhi","VanHoveOmega","VanHoveX","VanHoveY","PolarizationDegree","BaryonResonanceMass2","BaryonResonanceMass3","MesonResonanceMass","MandelstamNegT","Weight"};
    
    bool is_kskl = (std::string(final_state) == "kskl");
    bool is_kpkm = (std::string(final_state) == "kpkm");
    std::string tree_name_str;
    if (is_kskl){
        tree_name_str = "ntFSGlueX_100_1000";
    } else if (is_kpkm) {
        tree_name_str = "ntFSGlueX_100_110000";
    }
    const char* tree_name = tree_name_str.c_str();

    // Open input file
    TFile* input_file = TFile::Open(input_filename, "READ");
    if (!input_file || input_file->IsZombie()) {
        std::cerr << "Error: Cannot open input file " << input_filename << std::endl;
        return;
    }

    // Get input tree
    TTree* input_tree = (TTree*)input_file->Get(tree_name);
    if (!input_tree) {
        std::cerr << "Error: Cannot find tree " << tree_name << " in input file" << std::endl;
        input_file->Close();
        return;
    }
    bool isGenMC;
    bool isAccMC;
    bool isData;
    TBranch* generated_beam_energy_branch = input_tree->GetBranch("MCEnPB");
    TBranch* reconstructed_beam_energy_branch = input_tree->GetBranch("EnPB");
    if (generated_beam_energy_branch == nullptr) {
        isData= true;
        isGenMC = false;
        isAccMC = false;
    } else {
        isData=false;
        if (reconstructed_beam_energy_branch == nullptr) {
            isGenMC = true;
            isAccMC = false;
        } else {
            isGenMC = false;
            isAccMC = true;
        }
    }

    std::cout << "is gen MC?      " << isGenMC << std::endl;
    std::cout << "is acc MC?      " << isAccMC << std::endl;
    std::cout << "is data?      " << isData << std::endl;
    std::cout << "========================================" << std::endl;
    TFile* input_file_friend = nullptr;
    TTree* friend_tree = nullptr;
    //get friend tree
    if ( !isGenMC ) {
        input_file_friend= TFile::Open(TString::Format("%s.Chi2DOFRank",input_filename).Data(), "READ");
        if (!input_file_friend || input_file_friend->IsZombie()) {
            std::cerr << "Error: Cannot open input file " << input_filename << ".Chi2DOFRank" <<std::endl;
            return;
        }
        friend_tree = (TTree*)input_file_friend->Get(TString::Format("%s_Chi2DOFRank",tree_name).Data());
        if (!friend_tree) {
            std::cerr << "Error: Cannot find tree " << tree_name << "_Chi2DOFRank in input file" << std::endl;
            input_file->Close();
            input_file_friend->Close();
            return;
        }
    }
    if (friend_tree) {
        input_tree->AddFriend(friend_tree);
    }
    ROOT::RDataFrame df(*input_tree);
    ROOT::RDF::Experimental::AddProgressBar(df);

    ROOT::RDF::RNode data = df;
    if (!isGenMC) {
        data = data.Filter("Chi2DOFRank==1");
        data = data.Filter("fabs(RFDeltaT)<2 || (fabs(RFDeltaT)>6&&fabs(RFDeltaT)<14)").Define("Weight","(fabs(RFDeltaT)<2) ? 1.0 : -0.25*AccidentalScale");
        if (is_kpkm) {
            data = data
                        .Filter("Chi2DOFRankGlobal == 1&&Chi2DOFRankVarBestOther>0")
                        .Define("Chi2pipiMinusChi2KK","(double(Chi2DOFRankVarBestOther)/1000.)-Chi2DOF")
                        .Define("MissingMassSquared","pow(REnPB+0.938272-(REnP1+REnP2+REnP3),2)-pow(RPxPB-(RPxP1+RPxP2+RPxP3),2)-pow(RPyPB-(RPyP1+RPyP2+RPyP3),2)-pow(RPzPB-(RPzP1+RPzP2+RPzP3),2)");
            columns_to_save.push_back("Chi2pipiMinusChi2KK");
            columns_to_save.push_back("MissingMassSquared");
        } else if (is_kskl) {
            data = data
                        .Define("KSMass","sqrt(EnP2*EnP2 - PxP2*PxP2 - PyP2*PyP2 - PzP2*PzP2)")
                        .Filter("fabs(KSMass-0.5)<0.02 || (fabs(KSMass-0.5)>0.04 && fabs(KSMass-0.5) < 0.06)")
                        .Redefine("Weight","(fabs(KSMass-0.5)>0.04 && fabs(KSMass-0.5) < 0.06) ? -1.0*Weight : Weight")
                        .Define("PxP3", "PxPB - PxP1 - PxP2")
                        .Define("PyP3", "PyPB - PyP1 - PyP2")
                        .Define("PzP3", "PzPB - PzP1 - PzP2")
                        .Define("EnP3","0.938 + EnPB - EnP1 - EnP2")
                        .Define("MissingMass","sqrt(pow(((REnPB+0.938272)-(REnP1+REnP2)),2)-pow(((RPxPB+0.0)-(RPxP1+RPxP2)),2)-pow(((RPyPB+0.0)-(RPyP1+RPyP2)),2)-pow(((RPzPB+0.0)-(RPzP1+RPzP2)),2))")
                        .Alias("KSFlightSignificance","VeeLSigmaP2");
            if (isAccMC) {
                data = data
                            .Define("MCPxP3", "MCPxPB - MCPxP1 - MCPxP2")
                            .Define("MCPyP3", "MCPyPB - MCPyP1 - MCPyP2")
                            .Define("MCPzP3", "MCPzPB - MCPzP1 - MCPzP2")
                            .Define("MCEnP3","0.938 + MCEnPB - MCEnP1 - MCEnP2")
                            .Alias("BeamEnergyTruth","MCEnPB");
                columns_to_save.push_back("BeamEnergyTruth");
            }
            columns_to_save.push_back("KSFlightSignificance");
            columns_to_save.push_back("MissingMass");
            columns_to_save.push_back("KSMass");
        }
        columns_to_save.push_back("RFDeltaT");
        data = data
                    .Alias("ProtonVertexZ","ProdVz")
                    .Alias("NumUnusedShowers","NumNeutralHypos")
                    .Alias("Chi2NDF","Chi2DOF");
        columns_to_save.push_back("ProtonVertexZ");
        columns_to_save.push_back("NumUnusedShowers");
        columns_to_save.push_back("Chi2NDF");
        columns_to_save.push_back("NumUnusedTracks");
    } else {
        data = data
                .Alias("EnPB","MCEnPB")
                .Alias("PxPB","MCPxPB")
                .Alias("PyPB","MCPyPB")
                .Alias("PzPB","MCPzPB")
                .Alias("EnP1","MCEnP1")
                .Alias("PxP1","MCPxP1")
                .Alias("PyP1","MCPyP1")
                .Alias("PzP1","MCPzP1")
                .Alias("EnP2","MCEnP2")
                .Alias("PxP2","MCPxP2")
                .Alias("PyP2","MCPyP2")
                .Alias("PzP2","MCPzP2")
                .Define("Weight","1.0");
        if (!is_kskl) {
            data = data
                .Alias("EnP3","MCEnP3")
                .Alias("PxP3","MCPxP3")
                .Alias("PyP3","MCPyP3")
                .Alias("PzP3","MCPzP3");
        } else {
            data = data.Define("PxP3", "PxPB - PxP1 - PxP2").Define("PyP3","PyPB - PyP1 - PyP2").Define("PzP3","PzPB - PzP1 - PzP2").Define("EnP3","0.938 + EnPB - EnP1 - EnP2");
        }
    }
    data = data
            .Define("PolarizationAngleLab",TString::Format("adjust_polarization_angle(\"%s\",PolarizationAngle)",run_period).Data())
            .Define("MesonResonanceMass","sqrt((EnP2+EnP3)*(EnP2+EnP3)-(PxP2+PxP3)*(PxP2+PxP3)-(PyP2+PyP3)*(PyP2+PyP3)-(PzP2+PzP3)*(PzP2+PzP3))")
            .Define("MandelstamNegT","-1*(pow(((0.938272)-(EnP1)),2)-pow(((0.0)-(PxP1)),2)-pow(((0.0)-(PyP1)),2)-pow(((0.0)-(PzP1)),2))+pow((pow(((EnPB+0.938272)-(EnP1)),2)-pow(((PxPB+0.0)-(PxP1)),2)-pow(((PyPB+0.0)-(PyP1)),2)-pow(((PzPB+0.0)-(PzP1)),2))/(2*(sqrt(pow(((EnPB+0.938272)),2)-pow(((PxPB+0.0)),2)-pow(((PyPB+0.0)),2)-pow(((PzPB+0.0)),2)))),2)-pow(sqrt(pow(FSMath::boostEnergy(0.0,0.0,0.0,0.938272,PxPB,PyPB,PzPB,EnPB+0.938272),2)-0.938*0.938)-sqrt(pow(FSMath::boostEnergy(PxP1,PyP1,PzP1,EnP1,PxPB,PyPB,PzPB,EnPB+0.938272),2)-0.938*0.938),2)")
            .Define("BaryonResonanceMass2","sqrt((EnP1+EnP2)*(EnP1+EnP2)-(PxP1+PxP2)*(PxP1+PxP2)-(PyP1+PyP2)*(PyP1+PyP2)-(PzP2+PzP1)*(PzP2+PzP1))")
            .Define("BaryonResonanceMass3","sqrt((EnP1+EnP3)*(EnP1+EnP3)-(PxP1+PxP3)*(PxP1+PxP3)-(PyP1+PyP3)*(PyP1+PyP3)-(PzP3+PzP1)*(PzP3+PzP1))")
            .Define("PolarizationDegree",TString::Format("get_polarization(PolarizationAngle, EnPB, \"%s\")",run_period).Data())
            .Define("VanHoveX","FSMath::vanHoveX(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
            .Define("VanHoveY","FSMath::vanHoveY(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
            .Define("VanHoveOmega","FSMath::vanHoveomega(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
            .Define("gjPhi","FSMath::gjphi(PxP2, PyP2, PzP2, EnP2, PxP3, PyP3, PzP3, EnP3,PxP1, PyP1, PzP1, EnP1,PxPB, PyPB, PzPB, EnPB)")
            .Define("gjCosTheta","FSMath::gjcostheta(PxP2, PyP2, PzP2, EnP2,PxP3, PyP3, PzP3, EnP3,PxPB, PyPB, PzPB, EnPB)")
            .Define("hel_angles","helicity_angles(PxPB, PyPB, PzPB, EnPB, PxP1, PyP1, PzP1, EnP1, PxP2, PyP2, PzP2, EnP2, PxP3, PyP3, PzP3, EnP3, PolarizationAngleLab)")
            .Define("labPhi","atan2(PyP2, PxP2)")
            .Define("labCosTheta","PzP2/sqrt(PxP2*PxP2+PyP2*PyP2+PzP2*PzP2)")
            .Alias("BeamEnergy","EnPB")
            .Define("helCosTheta","hel_angles[0]")
            .Define("helPhi","hel_angles[1]")
            .Define("PolarizationAngleReac","hel_angles[2]");
    if (isAccMC) {
        data = data
                .Define("MesonResonanceMassTruth","sqrt((MCEnP2+MCEnP3)*(MCEnP2+MCEnP3)-(MCPxP2+MCPxP3)*(MCPxP2+MCPxP3)-(MCPyP2+MCPyP3)*(MCPyP2+MCPyP3)-(MCPzP2+MCPzP3)*(MCPzP2+MCPzP3))")
                .Define("MandelstamNegTTruth","-1*(pow(((0.938272)-(MCEnP1)),2)-pow(((0.0)-(MCPxP1)),2)-pow(((0.0)-(MCPyP1)),2)-pow(((0.0)-(MCPzP1)),2))+pow((pow(((MCEnPB+0.938272)-(MCEnP1)),2)-pow(((MCPxPB+0.0)-(MCPxP1)),2)-pow(((MCPyPB+0.0)-(MCPyP1)),2)-pow(((MCPzPB+0.0)-(MCPzP1)),2))/(2*(sqrt(pow(((MCEnPB+0.938272)),2)-pow(((MCPxPB+0.0)),2)-pow(((MCPyPB+0.0)),2)-pow(((MCPzPB+0.0)),2)))),2)-pow(sqrt(pow(FSMath::boostEnergy(0.0,0.0,0.0,0.938272,MCPxPB,MCPyPB,MCPzPB,MCEnPB+0.938272),2)-0.938*0.938)-sqrt(pow(FSMath::boostEnergy(MCPxP1,MCPyP1,MCPzP1,MCEnP1,MCPxPB,MCPyPB,MCPzPB,MCEnPB+0.938272),2)-0.938*0.938),2)")
                .Define("gjPhiTruth","FSMath::gjphi(MCPxP2, MCPyP2, MCPzP2, MCEnP2, MCPxP3, MCPyP3, MCPzP3, MCEnP3, MCPxP1, MCPyP1, MCPzP1, MCEnP1, MCPxPB, MCPyPB, MCPzPB, MCEnPB)")
                .Define("gjCosThetaTruth","FSMath::gjcostheta(MCPxP2, MCPyP2, MCPzP2, MCEnP2, MCPxP3, MCPyP3, MCPzP3, MCEnP3, MCPxPB, MCPyPB, MCPzPB, MCEnPB)")
                .Define("hel_angles_truth","helicity_angles(MCPxPB, MCPyPB, MCPzPB, MCEnPB, MCPxP1, MCPyP1, MCPzP1, MCEnP1, MCPxP2, MCPyP2, MCPzP2, MCEnP2, MCPxP3, MCPyP3, MCPzP3, MCEnP3, PolarizationAngleLab)")
                .Define("helCosThetaTruth","hel_angles_truth[0]")
                .Define("helPhiTruth","hel_angles_truth[1]")
                .Define("PolarizationAngleReacTruth","hel_angles_truth[2]");
            //    .Define("BaryonResonanceMass2","sqrt((EnP1+EnP2)*(EnP1+EnP2)-(PxP1+PxP2)*(PxP1+PxP2)-(PyP1+PyP2)*(PyP1+PyP2)-(PzP2+PzP1)*(PzP2+PzP1))")
            //    .Define("BaryonResonanceMass3","sqrt((EnP1+EnP3)*(EnP1+EnP3)-(PxP1+PxP3)*(PxP1+PxP3)-(PyP1+PyP3)*(PyP1+PyP3)-(PzP3+PzP1)*(PzP3+PzP1))")
            //    .Define("VanHoveX","FSMath::vanHoveX(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
            //    .Define("VanHoveY","FSMath::vanHoveY(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
            //    .Define("VanHoveOmega","FSMath::vanHoveomega(PxP1,PyP1,PzP1,EnP1,PxP2,PyP2,PzP2,EnP2,PxP3,PyP3,PzP3,EnP3)")
        columns_to_save.push_back("MesonResonanceMassTruth");
        columns_to_save.push_back("MandelstamNegTTruth");
        columns_to_save.push_back("gjPhiTruth");
        columns_to_save.push_back("gjCosThetaTruth");
        columns_to_save.push_back("helCosThetaTruth");
        columns_to_save.push_back("helPhiTruth");
        columns_to_save.push_back("PolarizationAngleReacTruth");
    }

    // ============================================
    // Save and cleanup
    // ============================================
    std::cout << "\nWriting output file..." << std::endl;
    auto n_events = data.Count();
    auto snap = data.Snapshot("decayAngles",output_filename,columns_to_save);


    std::cout << "\nOutput tree statistics:" << std::endl;
    std::cout << "  Entries: " << *n_events << std::endl;
    std::cout << "  Branches: " << columns_to_save.size() << std::endl;

    input_file->Close();
    if (input_file_friend) {
        input_file_friend->Close();
    }
    

    std::cout << "\nConversion complete!" << std::endl;
    std::cout << "Output file: " << output_filename << std::endl;
    std::cout << "Output tree: decayAngles" << std::endl;
}
