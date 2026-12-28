// na22_g4_compare.C
// OpenMC Na-22 spectrum (Geant4-matched geometry) drawn like the Geant4
// Compton_kenari plot, with the Geant4 spectrum overlaid.
//
// OpenMC gives the ideal deposited energy per photon. To make it look like a
// measurement, each history is turned into counts (Poisson, N = 1M photons)
// and smeared with the detector resolution measured in Geant4:
//   sigma(E) = sigma511 * sqrt(E / 511 keV)   (photo-statistics)
//
// Usage (from Energy_Spectra/ROOT):
//   root -l -b -q na22_g4_compare.C
//   root -l -b -q 'na22_g4_compare.C(28.6)'          // sigma at 511 keV
//   root -l -b -q 'na22_g4_compare.C(28.6,"")'       // without Geant4 overlay

#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TTree.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TRandom3.h>
#include <TSystem.h>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
#include <cstdio>

// Geant4 spectrum, calibrated exactly like analyze_compton.C
static TH1D* loadG4(const char* fname) {
    if (!fname || !*fname || gSystem->AccessPathName(fname)) return nullptr;
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) return nullptr;
    TTree* t = (TTree*)f->Get("Hits");
    if (!t) return nullptr;
    int ev, pix; double edep;
    t->SetBranchAddress("EventID", &ev);
    t->SetBranchAddress("PixelID", &pix);
    t->SetBranchAddress("Edep", &edep);
    std::map<int, double> raw;
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (edep > 0) raw[ev] += edep * 1000.0;
    }
    std::vector<double> v;
    for (auto& p : raw) v.push_back(p.second);
    std::sort(v.begin(), v.end());
    double q = v[(size_t)(0.90 * (v.size() - 1))];
    TH1D hRaw("hRawG4", "", 400, 0, 1.05 * q);
    for (auto& p : raw) hRaw.Fill(p.second);
    hRaw.GetXaxis()->SetRangeUser(0.2 * q, 0.65 * q);
    double xpk = hRaw.GetBinCenter(hRaw.GetMaximumBin());
    hRaw.GetXaxis()->SetRange(0, 0);
    TF1 g("gcalG4", "gaus", 0.85 * xpk, 1.15 * xpk);
    hRaw.Fit(&g, "RQ0");
    double calib = 511.0 / g.GetParameter(1);
    TH1D* h = new TH1D("hG4", "", 300, 0, 1500);
    h->SetDirectory(nullptr);
    for (auto& p : raw) h->Fill(p.second * calib);
    f->Close();
    printf("Geant4: %zu events with energy deposit\n", raw.size());
    return h;
}

void na22_g4_compare(double sigma511 = 28.6,
                     const char* g4file = "SiPM_Output_f1M_1mm.root",
                     const char* csv = "../Na22/G4_geometry/na22_g4_geometry_1M.csv",
                     double nHistories = 1e6)
{
    gStyle->SetOptStat(0);

    // ---------- read OpenMC CSV ----------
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

    // ---------- counts + resolution smearing (bin 0 = no deposit, skipped) ----------
    TRandom3 rng(12345);
    TH1D* hE = new TH1D("hOpenMC", "Kalibre toplam enerji (OpenMC);Enerji (keV);Sayim / 5 keV", 300, 0, 1500);
    long nEv = 0;
    for (size_t i = 1; i < E.size(); ++i) {
        int n = rng.Poisson(P[i] * nHistories);
        for (int k = 0; k < n; ++k) {
            double e = E[i] + (rng.Rndm() - 0.5) * bw;
            hE->Fill(rng.Gaus(e, sigma511 * std::sqrt(e / 511.0)));
        }
        nEv += n;
    }
    printf("OpenMC: %ld photons with energy deposit (of %.0f)\n", nEv, nHistories);

    TF1 gp("gp", "gaus", 450, 570);
    hE->Fit(&gp, "RQ0");
    printf("OpenMC 511 photopeak: mu = %.1f keV, sigma = %.1f keV\n", gp.GetParameter(1), std::fabs(gp.GetParameter(2)));

    TH1D* hG4 = loadG4(g4file);
    if (hG4) {
        hG4->SetLineColor(kGray + 2);
        hG4->SetLineWidth(1);
        double ratio = hE->Integral() / hG4->Integral();
        printf("OpenMC / Geant4 total counts: %.3f\n", ratio);
        double pkO = hE->Integral(hE->FindBin(460), hE->FindBin(560));
        double pkG = hG4->Integral(hG4->FindBin(460), hG4->FindBin(560));
        double p2O = hE->Integral(hE->FindBin(1180), hE->FindBin(1370));
        double p2G = hG4->Integral(hG4->FindBin(1180), hG4->FindBin(1370));
        printf("511 peak counts   OpenMC %.0f  Geant4 %.0f  (ratio %.3f)\n", pkO, pkG, pkO / pkG);
        printf("1275 peak counts  OpenMC %.0f  Geant4 %.0f  (ratio %.3f)\n", p2O, p2G, p2O / p2G);
    }

    // ---------- Compton edges ----------
    const double mc2 = 510.999;
    double Ec1 = 2 * 511.0 * 511.0 / (mc2 + 2 * 511.0);
    double Ec2 = 2 * 1275.0 * 1275.0 / (mc2 + 2 * 1275.0);

    // ---------- draw (same layout as Compton_kenari_*.png) ----------
    TCanvas* c = new TCanvas("c", "Na22 OpenMC", 1500, 520);
    c->Divide(3, 1);
    hE->SetLineColor(kRed + 1); hE->SetLineWidth(2);

    struct Pad { double lo, hi; const char* title; };
    Pad pads[3] = {{0, 1500, "Kalibre toplam enerji (OpenMC)"},
                   {150, 480, "511 keV Compton kenari (kesik cizgi: teori)"},
                   {700, 1250, "1275 keV Compton kenari (kesik cizgi: teori)"}};
    for (int p = 0; p < 3; ++p) {
        c->cd(p + 1); gPad->SetGrid();
        TH1D* h = (TH1D*)hE->Clone(Form("hOpenMC_%d", p));
        h->GetXaxis()->SetRangeUser(pads[p].lo, pads[p].hi);
        h->SetTitle(pads[p].title);
        double ymax = h->GetMaximum();
        TH1D* g = nullptr;
        if (hG4) {
            g = (TH1D*)hG4->Clone(Form("hG4_%d", p));
            g->GetXaxis()->SetRangeUser(pads[p].lo, pads[p].hi);
            ymax = std::max(ymax, g->GetMaximum());
        }
        h->SetMaximum(1.08 * ymax);
        if (p > 0) {
            int b1 = h->FindBin(pads[p].lo), b2 = h->FindBin(pads[p].hi);
            double ymin = 1e30;
            for (int b = b1; b <= b2; ++b) {
                ymin = std::min(ymin, h->GetBinContent(b));
                if (g) ymin = std::min(ymin, g->GetBinContent(b));
            }
            h->SetMinimum(0.8 * ymin);
        }
        h->Draw("HIST");
        if (g) g->Draw("HIST SAME");
        h->Draw("HIST SAME");
        double ytop = (p == 0) ? 0.4 * ymax : ymax;
        if (p != 2) { TLine* l = new TLine(Ec1, h->GetMinimum(), Ec1, ytop); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw(); }
        if (p != 1) { TLine* l = new TLine(Ec2, h->GetMinimum(), Ec2, ytop); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw(); }
        if (p == 0) {
            TLegend* lg = new TLegend(0.50, 0.72, 0.89, 0.88);
            lg->AddEntry(h, "OpenMC", "l");
            if (g) lg->AddEntry(g, "Geant4 (1M, 1mm)", "l");
            lg->Draw();
        }
    }

    c->SaveAs("../Results/Na22_Compton_kenari_OpenMC.png");
    TFile fo("../Results/Na22_Compton_kenari_OpenMC.root", "RECREATE");
    hE->Write();
    if (hG4) hG4->Write();
    fo.Close();
    printf("Saved ../Results/Na22_Compton_kenari_OpenMC.png and .root\n");
}
