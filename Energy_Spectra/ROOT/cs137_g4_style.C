// cs137_g4_style.C
// OpenMC Cs-137 spectrum (Geant4-matched geometry) drawn like the Geant4
// Compton_kenari plots. Same method as na22_g4_compare.C: counts for
// N = 1M photons (Poisson) and Gaussian resolution taken from the Geant4
// Na-22 run, sigma(E) = sigma511 * sqrt(E / 511 keV).
// There is no 1M-event Geant4 Cs-137 run yet, so nothing is overlaid.
//
// Usage (from Energy_Spectra/ROOT):
//   root -l -b -q cs137_g4_style.C
//   root -l -b -q 'cs137_g4_style.C(28.6)'     // sigma at 511 keV

#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TLine.h>
#include <TStyle.h>
#include <TRandom3.h>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdio>

void cs137_g4_style(double sigma511 = 28.6,
                    const char* csv = "../Cs137/G4_geometry/cs137_g4_geometry_1M.csv",
                    double nHistories = 1e6,
                    double Egamma = 662.0)
{
    gStyle->SetOptStat(0);

    std::ifstream in(csv);
    if (!in) { printf("Cannot open %s\n", csv); return; }
    std::string line; std::getline(in, line);
    std::vector<double> E, P;
    while (std::getline(in, line)) {
        std::stringstream ss(line); std::string a, b;
        std::getline(ss, a, ','); std::getline(ss, b, ',');
        E.push_back(std::stod(a)); P.push_back(std::stod(b));
    }
    const double bw = E[1] - E[0];

    TRandom3 rng(12345);
    TH1D* hE = new TH1D("hOpenMC_Cs137", "Kalibre toplam enerji (OpenMC, Cs-137);Enerji (keV);Sayim / 5 keV", 160, 0, 800);
    long nEv = 0;
    for (size_t i = 1; i < E.size(); ++i) {     // bin 0 = no energy deposited
        int n = rng.Poisson(P[i] * nHistories);
        for (int k = 0; k < n; ++k) {
            double e = E[i] + (rng.Rndm() - 0.5) * bw;
            hE->Fill(rng.Gaus(e, sigma511 * std::sqrt(e / 511.0)));
        }
        nEv += n;
    }

    TF1 gp("gp", "gaus", 0.9 * Egamma, 1.1 * Egamma);
    hE->Fit(&gp, "RQ0");
    double mu = gp.GetParameter(1), sg = std::fabs(gp.GetParameter(2));
    const double mc2 = 510.999;
    double Ec = 2 * Egamma * Egamma / (mc2 + 2 * Egamma);
    double pk = hE->Integral(hE->FindBin(mu - 2 * sg), hE->FindBin(mu + 2 * sg));

    printf("OpenMC Cs-137: %ld photons with energy deposit (of %.0f)\n", nEv, nHistories);
    printf("Photopeak: mu = %.1f keV, sigma = %.1f keV, FWHM = %.1f%%\n", mu, sg, 100 * 2.3548 * sg / mu);
    printf("Photopeak counts (+-2 sigma): %.0f  (peak/total %.3f)\n", pk, pk / hE->Integral());
    printf("Compton edge (theory): %.1f keV\n", Ec);

    TCanvas* c = new TCanvas("c", "Cs137 OpenMC", 1000, 520);
    c->Divide(2, 1);
    hE->SetLineColor(kRed + 1); hE->SetLineWidth(2);

    c->cd(1); gPad->SetGrid();
    hE->Draw("HIST");
    TLine* l1 = new TLine(Ec, 0, Ec, 0.4 * hE->GetMaximum());
    l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();

    c->cd(2); gPad->SetGrid();
    TH1D* z = (TH1D*)hE->Clone("z_Cs137");
    z->GetXaxis()->SetRangeUser(250, 620);
    z->SetTitle("662 keV Compton kenari (kesik cizgi: teori)");
    double ymin = 1e30, ymax = 0;
    for (int b = z->FindBin(250); b <= z->FindBin(620); ++b) {
        ymin = std::min(ymin, z->GetBinContent(b));
        ymax = std::max(ymax, z->GetBinContent(b));
    }
    z->SetMinimum(0.8 * ymin); z->SetMaximum(1.08 * ymax);
    z->Draw("HIST");
    TLine* l2 = new TLine(Ec, 0.8 * ymin, Ec, ymax);
    l2->SetLineStyle(2); l2->SetLineWidth(2); l2->Draw();

    c->SaveAs("../Results/Cs137_Compton_kenari_OpenMC.png");
    TFile fo("../Results/Cs137_Compton_kenari_OpenMC.root", "RECREATE");
    hE->Write();
    fo.Close();
    printf("Saved ../Results/Cs137_Compton_kenari_OpenMC.png and .root\n");
}
