// energy_spectrum.C
// Reads an OpenMC pulse-height CSV (Energy_keV, Probability, StdDev),
// builds the ideal deposited-energy spectrum, folds in LYSO energy
// resolution (Gaussian, FWHM ~ sqrt(E)), fits the photopeak and writes
// histograms + plots to ../Results.
//
// Usage (from Energy_Spectra/ROOT):
//   root -l -b -q 'energy_spectrum.C("../Cs137/cs137_pulse_height_1M.csv","Cs137",661.657)'
//   root -l -b -q 'energy_spectrum.C("../Cs137/cs137_pulse_height_1M.csv","Cs137",661.657,0.10)'
//
// Arguments:
//   csv       path to the OpenMC pulse-height CSV
//   tag       name used for output files
//   Egamma    main gamma line in keV (for the Compton edge / fit window)
//   fwhm662   relative FWHM at 662 keV (LYSO is typically 0.08-0.12)

#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TMath.h>
#include <fstream>
#include <sstream>
#include <vector>
#include <iostream>

void energy_spectrum(const char* csv = "../Cs137/cs137_pulse_height_1M.csv",
                     const char* tag = "Cs137",
                     double Egamma = 661.657,
                     double fwhm662 = 0.10)
{
    gStyle->SetOptStat(0);

    // ---------- read CSV ----------
    std::ifstream in(csv);
    if (!in) { std::cerr << "Cannot open " << csv << std::endl; return; }
    std::string line;
    std::getline(in, line);  // header
    std::vector<double> E, P, S;
    while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string a, b, c;
        std::getline(ss, a, ','); std::getline(ss, b, ','); std::getline(ss, c, ',');
        E.push_back(std::stod(a)); P.push_back(std::stod(b)); S.push_back(std::stod(c));
    }
    const int n = E.size();
    const double bw = E[1] - E[0];
    const double lo = E[0] - bw / 2, hi = E[n - 1] + bw / 2;

    // ---------- ideal spectrum (bin 0 = no energy deposited, excluded) ----------
    TH1D* hIdeal = new TH1D(Form("h_%s_ideal", tag),
                            Form("%s in LYSO;Deposited energy [keV];Counts per source photon per keV", tag),
                            n, lo, hi);
    double pNoHit = P[0];
    for (int i = 1; i < n; ++i) {
        hIdeal->SetBinContent(i + 1, P[i] / bw);
        hIdeal->SetBinError(i + 1, S[i] / bw);
    }
    double pDetect = hIdeal->Integral("width");

    // ---------- Gaussian broadening: sigma(E) = sigma662 * sqrt(E/662) ----------
    const double sigma662 = fwhm662 * 661.657 / 2.3548;
    // extend range so the broadened photopeak is not truncated
    double hiRes = std::max(hi, Egamma + 6 * sigma662 * std::sqrt(Egamma / 661.657));
    int nRes = (int)std::ceil((hiRes - lo) / bw);
    hiRes = lo + nRes * bw;
    TH1D* hRes = new TH1D(Form("h_%s_broadened", tag), Form("%s in LYSO;Deposited energy [keV];Counts per source photon per keV", tag), nRes, lo, hiRes);
    for (int i = 2; i <= n; ++i) {
        double w = hIdeal->GetBinContent(i) * bw;
        if (w <= 0) continue;
        double e0 = hIdeal->GetBinCenter(i);
        double sig = sigma662 * std::sqrt(e0 / 661.657);
        for (int j = 1; j <= nRes; ++j) {
            double a = hRes->GetBinLowEdge(j), b = a + bw;
            double frac = 0.5 * (TMath::Erf((b - e0) / (TMath::Sqrt2() * sig)) -
                                 TMath::Erf((a - e0) / (TMath::Sqrt2() * sig)));
            if (frac > 1e-12) hRes->AddBinContent(j, w * frac / bw);
        }
    }

    // ---------- photopeak fit ----------
    double sigE = sigma662 * std::sqrt(Egamma / 661.657);
    TF1* fPeak = new TF1("fPeak", "gaus(0)+pol1(3)", Egamma - 2.5 * sigE, Egamma + 2.5 * sigE);
    fPeak->SetParameters(hRes->GetBinContent(hRes->FindBin(Egamma)), Egamma, sigE, 0, 0);
    hRes->Fit(fPeak, "RQNW");
    double mu = fPeak->GetParameter(1), sg = std::abs(fPeak->GetParameter(2));

    // ---------- derived quantities ----------
    double eCompton = Egamma * (1 - 1 / (1 + 2 * Egamma / 511.0));
    double eBack = Egamma - eCompton;
    double pPeak = 0;  // full-energy fraction in ideal spectrum (+-1% window)
    for (int i = 2; i <= n; ++i) {
        double c = hIdeal->GetBinCenter(i);
        if (std::abs(c - Egamma) <= 0.01 * Egamma) pPeak += hIdeal->GetBinContent(i) * bw;
    }

    std::cout << "\n=== " << tag << " in LYSO ===\n"
              << "No interaction        : " << pNoHit << "\n"
              << "Interaction prob.     : " << pDetect << "\n"
              << "Full-energy (ideal)   : " << pPeak << "\n"
              << "Peak-to-total         : " << pPeak / pDetect << "\n"
              << "Compton edge (calc)   : " << eCompton << " keV\n"
              << "Backscatter (calc)    : " << eBack << " keV\n"
              << "Lu K-escape (calc)    : " << Egamma - 54.07 << " / " << Egamma - 61.3 << " keV\n"
              << "Fitted peak mean      : " << mu << " keV\n"
              << "Fitted FWHM           : " << 2.3548 * sg << " keV ("
              << 100 * 2.3548 * sg / mu << " %)\n";

    // ---------- plots ----------
    TCanvas* c = new TCanvas("c", "", 1100, 700);
    for (int logy = 0; logy <= 1; ++logy) {
        c->SetLogy(logy);
        hIdeal->SetLineColor(kGray + 1);
        hRes->SetLineColor(kRed + 1);
        hRes->SetLineWidth(2);
        hRes->SetMinimum(logy ? 1e-7 : 0);
        hRes->SetMaximum(1.15 * hIdeal->GetMaximum() * (logy ? 5 : 1));
        hRes->Draw("hist");
        hIdeal->Draw("hist same");
        double ymax = hIdeal->GetMaximum();
        TLine* lc = new TLine(eCompton, logy ? 1e-7 : 0, eCompton, ymax);
        lc->SetLineStyle(2); lc->SetLineColor(kBlue); lc->Draw();
        TLegend* lg = new TLegend(0.15, 0.70, 0.48, 0.88);
        lg->AddEntry(hIdeal, "OpenMC ideal deposition", "l");
        lg->AddEntry(hRes, Form("Broadened, FWHM %.0f%% @ 662 keV", 100 * fwhm662), "l");
        lg->AddEntry(lc, Form("Compton edge %.0f keV", eCompton), "l");
        lg->Draw();
        c->SaveAs(Form("../Results/%s_spectrum_%s.png", tag, logy ? "log" : "linear"));
    }

    TFile f(Form("../Results/%s_spectrum.root", tag), "RECREATE");
    hIdeal->Write();
    hRes->Write();
    fPeak->Write();
    f.Close();
    std::cout << "Saved ../Results/" << tag << "_spectrum.root and PNGs\n";
}
