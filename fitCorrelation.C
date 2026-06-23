// ============================================================================
// fitCorrelation.C  --  ROOT fit layer for femtoscopic correlation functions
//
//   C_fit(k*) = N * B(k*) * [ 1 + lambda * ( C_model(k*) - 1 ) ]
//     B(k*)   = 1 + b1*k* (+ b2*k*^2)   : non-femtoscopic baseline
//     lambda  : purity x primary-pair fraction (feed-down collapsed; see note)
//
//   Two interchangeable models via femto::LLModel / femto::KPModel.
//   Usage:  root -l 'fitCorrelation.C("cf.root","hCF")'   or run demo: root -l fitCorrelation.C
// ============================================================================
#include "FemtoModels.hpp"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TRandom3.h"
#include "TLegend.h"
#include <memory>

namespace {

// ---------------------------------------------------------------------------
// LL fit functor : free (R, f0_re, f0_im, d0, lambda, N, b1)
//   -> use when extracting scattering parameters from data (model-independent)
// ---------------------------------------------------------------------------
struct LLFitFunc {
    bool   identical;
    double qsAmp;
    double weight;          // spin weight of the interacting channel
    double operator()(double* x, double* p) const {
        const double kMeV = x[0];
        const double k    = kMeV/femto::HBARC;        // -> fm^-1
        const double R = p[0], lam = p[4], N = p[5], b1 = p[6];
        femto::LLModel m;
        m.identical   = identical;
        m.qsAmplitude = qsAmp;
        m.channels    = { {weight, {p[1], p[2]}, p[3], true} };
        const double c = m.C(k, R);
        return N*(1.0 + b1*kMeV)*(1.0 + lam*(c - 1.0));
    }
};

// ---------------------------------------------------------------------------
// KP fit functor : interaction FIXED by the potential; free (R, lambda, N, b1)
//   -> use for model comparison (chiral / lattice / phenomenological potential)
//   Wave-function cache in KPModel makes repeated R-evaluations cheap.
// ---------------------------------------------------------------------------
struct KPFitFunc {
    std::shared_ptr<femto::KPModel> model;
    double operator()(double* x, double* p) const {
        const double kMeV = x[0];
        const double k    = kMeV/femto::HBARC;
        const double R = p[0], lam = p[1], N = p[2], b1 = p[3];
        const double c = model->C(k, R);
        return N*(1.0 + b1*kMeV)*(1.0 + lam*(c - 1.0));
    }
};

// ---------------------------------------------------------------------------
// Optional: momentum-resolution smearing.
//   hResp(k_true, k_rec) from MC (e.g. embedding). Apply to a model curve:
//   C_rec(k_rec) = sum_t M(t,r) C_true(t) / sum_t M(t,r)
//   For fits, wrap the functor with this; here provided as a utility.
// ---------------------------------------------------------------------------
TH1D* smearModel(const TH2D* hResp, const std::function<double(double)>& Ctrue,
                 const char* name = "hCsmeared") {
    auto* h = hResp->ProjectionY(name);  h->Reset();
    for (int ir = 1; ir <= hResp->GetNbinsY(); ++ir) {
        double num = 0, den = 0;
        for (int it = 1; it <= hResp->GetNbinsX(); ++it) {
            double m = hResp->GetBinContent(it, ir);
            if (m <= 0) continue;
            num += m*Ctrue(hResp->GetXaxis()->GetBinCenter(it));
            den += m;
        }
        h->SetBinContent(ir, den > 0 ? num/den : 1.0);
    }
    return h;
}

} // namespace

// ============================================================================
void fitCorrelation(const char* fname = nullptr, const char* hname = "hCF")
{
    using namespace femto;

    // ---------------- 1. data ----------------
    TH1D* hCF = nullptr;
    if (fname) {
        auto* f = TFile::Open(fname);
        hCF = dynamic_cast<TH1D*>(f->Get(hname));
        if (!hCF) { printf("histogram %s not found\n", hname); return; }
    } else {
        // ---- demo: generate phi-p-like pseudo-data from KP truth ----
        // phi-p: non-identical, 4S_{3/2} channel (weight 2/3), no QS term.
        const double mPhi = 1019.461, mP = 938.272;
        const double mu = mPhi*mP/(mPhi + mP);     // ~488.6 MeV
        auto V = gaussianPotential({{-40.0, 1.0}});
        auto solver = std::make_shared<RadialSolverS>(V, mu);
        auto truth = std::make_shared<KPModel>();
        truth->identical = false;  truth->qsAmplitude = 0.0;
        truth->channels  = { {2.0/3.0, solver} };
        const double Rtrue = 2.5, lamTrue = 0.6;

        hCF = new TH1D("hCF", "demo CF;k* [MeV/c];C(k*)", 60, 0, 300);
        TRandom3 rng(42);
        for (int i = 1; i <= hCF->GetNbinsX(); ++i) {
            double kMeV = hCF->GetBinCenter(i);
            double c = 1.0 + lamTrue*(truth->C(kMeV/HBARC, Rtrue) - 1.0);
            double err = 0.01 + 0.02*std::exp(-kMeV/80.0);
            hCF->SetBinContent(i, c + rng.Gaus(0, err));
            hCF->SetBinError(i, err);
        }
        printf("demo data: R=%.2f fm, lambda=%.2f (KP truth)\n", Rtrue, lamTrue);
    }

    const double kFitMax = 250.0; // MeV/c : keep baseline region but cut far tail

    // ---------------- 2. LL fit (scattering params free) ----------------
    LLFitFunc llf{ /*identical*/false, /*qsAmp*/0.0, /*weight*/2.0/3.0 };
    auto* fLL = new TF1("fLL", llf, 0.0, kFitMax, 7);
    fLL->SetParNames("R", "Re_f0", "Im_f0", "d0", "lambda", "N", "b1");
    fLL->SetParameters(2.0, 0.5, 0.0, 3.0, 0.6, 1.0, 0.0);
    fLL->FixParameter(2, 0.0);             // neutral pair: Im f0 = 0
    fLL->SetParLimits(0, 0.5, 8.0);        // R
    fLL->SetParLimits(4, 0.0, 1.0);        // lambda (often fixed from purity MC!)
    fLL->SetNpx(600);
    hCF->Fit(fLL, "RME0");

    // ---------------- 3. KP fit (potential fixed, R free) ----------------
    const double mPhi = 1019.461, mP = 938.272;
    const double mu = mPhi*mP/(mPhi + mP);        // phi-p reduced mass ~488.6 MeV
    auto V = gaussianPotential({{-40.0, 1.0}});   // <- model to be tested
    auto kpm = std::make_shared<KPModel>();
    kpm->identical = false;  kpm->qsAmplitude = 0.0;
    kpm->channels  = { {2.0/3.0, std::make_shared<RadialSolverS>(V, mu)} };

    KPFitFunc kpf{kpm};
    auto* fKP = new TF1("fKP", kpf, 0.0, kFitMax, 4);
    fKP->SetParNames("R", "lambda", "N", "b1");
    fKP->SetParameters(2.0, 0.6, 1.0, 0.0);
    fKP->SetParLimits(0, 0.5, 8.0);
    fKP->SetParLimits(1, 0.0, 1.0);
    fKP->SetNpx(600);
    hCF->Fit(fKP, "RME0+");

    printf("\nLL : R=%.3f+-%.3f fm  f0=%.3f+-%.3f fm  d0=%.2f+-%.2f fm  chi2/ndf=%.2f\n",
           fLL->GetParameter(0), fLL->GetParError(0),
           fLL->GetParameter(1), fLL->GetParError(1),
           fLL->GetParameter(3), fLL->GetParError(3),
           fLL->GetChisquare()/fLL->GetNDF());
    printf("KP : R=%.3f+-%.3f fm  lambda=%.3f+-%.3f      chi2/ndf=%.2f\n",
           fKP->GetParameter(0), fKP->GetParError(0),
           fKP->GetParameter(1), fKP->GetParError(1),
           fKP->GetChisquare()/fKP->GetNDF());

    // ---------------- 4. draw ----------------
    auto* c1 = new TCanvas("c1", "CF fit", 700, 550);
    hCF->SetMinimum(0.4); hCF->SetMarkerStyle(20); hCF->Draw("E");
    fLL->SetLineColor(kRed);   fLL->Draw("same");
    fKP->SetLineColor(kBlue);  fKP->SetLineStyle(2); fKP->Draw("same");
    auto* leg = new TLegend(0.5, 0.2, 0.88, 0.4);
    leg->AddEntry(hCF, "data", "pe");
    leg->AddEntry(fLL, "LL fit (f_{0}, d_{0} free)", "l");
    leg->AddEntry(fKP, "KP fit (potential fixed)", "l");
    leg->Draw();
    c1->SaveAs("cf_fit.pdf");
}
