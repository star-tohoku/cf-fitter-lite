// make_cf.cpp : generate phi-p and phi-alpha correlation functions
//               for several interaction scenarios, LL and KP, several R.
// build: g++ -O2 -std=c++17 make_cf.cpp -o make_cf
#include "FemtoModels.hpp"
#include <cstdio>
#include <memory>
#include <string>

using namespace femto;

const double M_PHI   = 1019.461;   // MeV
const double M_P     = 938.272;
const double M_ALPHA = 3727.379;

// ---------------------------------------------------------------------------
// Tune Gaussian depth V0 (attractive, unbound branch) to a target f0 (>0).
// f0 grows monotonically from 0+ to +inf as |V0| -> V_crit.
// ---------------------------------------------------------------------------
double tuneV0(double targetF0, double b, double mu, double& f0out, double& d0out) {
    auto f0of = [&](double V0) {
        auto s = RadialSolverS(gaussianPotential({{-V0, b}}), mu);
        double f0, d0; s.scatteringParams(f0, d0);
        return f0;
    };
    // bracket the critical depth (f0 flips to negative past it)
    double Vlo = 0.1, Vhi = 1.0;
    while (f0of(Vhi) > 0 && f0of(Vhi) < targetF0) { Vlo = Vhi; Vhi *= 1.5; }
    for (int it = 0; it < 60; ++it) {
        double Vm = 0.5*(Vlo + Vhi), f = f0of(Vm);
        if (f > 0 && f < targetF0) Vlo = Vm; else Vhi = Vm;
    }
    double V0 = 0.5*(Vlo + Vhi);
    auto s = RadialSolverS(gaussianPotential({{-V0, b}}), mu);
    s.scatteringParams(f0out, d0out);
    return V0;
}

// ERE estimate of binding energy from pole of f(k) at k = i*kappa
double bindingEnergyERE(double f0, double d0, double mu) {
    // (d0/2) kappa^2 - kappa - 1/f0 = 0   (from 1/f0 + d0 (i kappa)^2/2 - i(i kappa) = 0)
    double disc = 1.0 + 2.0*d0/f0;
    if (disc < 0) return -1;
    double kap = (1.0 - std::sqrt(disc))/d0;       // physical (small) root
    if (kap <= 0) kap = (1.0 + std::sqrt(disc))/d0;
    return kap*kap*HBARC*HBARC/(2.0*mu);
}

struct Curve {
    std::string name;
    LLModel ll;
    std::shared_ptr<KPModel> kp;   // nullptr -> LL only (e.g. complex f0)
};

void writeCSV(const char* fname, const std::vector<Curve>& curves,
              const std::vector<double>& Rs, double kMax, int nk) {
    FILE* f = std::fopen(fname, "w");
    std::fprintf(f, "k_MeV");
    for (double R : Rs)
        for (const auto& c : curves) {
            std::fprintf(f, ",LL_%s_R%.1f", c.name.c_str(), R);
            if (c.kp) std::fprintf(f, ",KP_%s_R%.1f", c.name.c_str(), R);
        }
    std::fprintf(f, "\n");
    for (int i = 1; i <= nk; ++i) {
        double kMeV = kMax*i/nk, k = kMeV/HBARC;
        std::fprintf(f, "%.2f", kMeV);
        for (double R : Rs)
            for (const auto& c : curves) {
                std::fprintf(f, ",%.6f", c.ll.C(k, R));
                if (c.kp) std::fprintf(f, ",%.6f", c.kp->C(k, R));
            }
        std::fprintf(f, "\n");
    }
    std::fclose(f);
    std::printf("wrote %s\n", fname);
}

int main() {
    // =======================================================================
    // phi - p   (non-identical, no Coulomb; channels 2S1/2 w=1/3, 4S3/2 w=2/3)
    // =======================================================================
    {
        const double mu = M_PHI*M_P/(M_PHI + M_P);
        std::printf("== phi-p (mu = %.1f MeV) ==\n", mu);

        // --- Set A: HAL QCD-inspired, 4S3/2 only (f0~1.43, d0~2.36 fm) ----
        double f0A, d0A;
        double bA = 1.07;                       // range chosen to land d0 near 2.36 fm
        double V0A = tuneV0(1.43, bA, mu, f0A, d0A);
        std::printf("Set A (4S3/2): V0=-%.2f MeV b=%.2f fm -> f0=%.3f d0=%.3f fm\n",
                    V0A, bA, f0A, d0A);
        auto solA = std::make_shared<RadialSolverS>(
                        gaussianPotential({{-V0A, bA}}), mu);

        Curve A;
        A.name = "HAL";
        A.ll.channels = { {2.0/3.0, {f0A, 0.0}, d0A, true} };
        A.kp = std::make_shared<KPModel>();
        A.kp->channels = { {2.0/3.0, solA} };

        // --- Set B: A + bound 2S1/2 (deeper well, 35% beyond critical) ----
        // find critical depth first via tune to huge f0
        double f0c, d0c;
        double Vcrit = tuneV0(500.0, 1.0, mu, f0c, d0c);
        double V0B = 1.35*Vcrit;
        auto solB12 = std::make_shared<RadialSolverS>(
                        gaussianPotential({{-V0B, 1.0}}), mu);
        double f0B, d0B; solB12->scatteringParams(f0B, d0B);
        std::printf("Set B (2S1/2 bound): V0=-%.2f MeV b=1.0 fm -> f0=%.3f d0=%.3f fm, "
                    "B.E.(ERE)~%.1f MeV\n", V0B, f0B, d0B,
                    bindingEnergyERE(f0B, d0B, mu));

        Curve B;
        B.name = "HALplusBound";
        B.ll.channels = { {2.0/3.0, {f0A, 0.0}, d0A, true},
                          {1.0/3.0, {f0B, 0.0}, d0B, true} };
        B.kp = std::make_shared<KPModel>();
        B.kp->channels = { {2.0/3.0, solA}, {1.0/3.0, solB12} };

        // --- Set C: ALICE-like effective single channel, complex f0 -------
        // (spin-averaged LL fit; absorption via Im f0; LL only)
        Curve C;
        C.name = "ALICEeff";
        C.ll.channels = { {1.0, {0.85, 0.16}, 0.0, true} };
        C.kp = nullptr;
        std::printf("Set C (eff.): f0 = 0.85 + 0.16i fm, d0 = 0 (LL only)\n");

        writeCSV("cf_phip.csv", {A, B, C}, {1.2, 3.0}, 300.0, 150);
    }

    // =======================================================================
    // phi - alpha   (single channel, no Coulomb, no spin structure)
    // =======================================================================
    {
        const double mu = M_PHI*M_ALPHA/(M_PHI + M_ALPHA);
        const double b  = 2.0;                  // fm, folding-like range
        std::printf("\n== phi-alpha (mu = %.1f MeV, b = %.1f fm) ==\n", mu, b);

        double f0c, d0c;
        double Vcrit = tuneV0(500.0, b, mu, f0c, d0c);
        std::printf("critical depth ~ %.2f MeV\n", Vcrit);

        struct Spec { const char* name; double V0; };
        std::vector<Spec> specs = {
            {"weak",   0.40*Vcrit},   // weak attraction, unbound
            {"strong", 0.92*Vcrit},   // near-unitary, large f0
            {"bound",  1.35*Vcrit},   // one bound state
        };

        std::vector<Curve> curves;
        for (auto& sp : specs) {
            auto sol = std::make_shared<RadialSolverS>(
                           gaussianPotential({{-sp.V0, b}}), mu);
            double f0, d0; sol->scatteringParams(f0, d0);
            double be = (f0 < 0) ? bindingEnergyERE(f0, d0, mu) : -1.0;
            std::printf("%-7s V0=-%.2f MeV -> f0=%+8.3f fm d0=%.3f fm",
                        sp.name, sp.V0, f0, d0);
            if (be > 0) std::printf("  B.E.(ERE)~%.2f MeV", be);
            std::printf("\n");

            Curve c;
            c.name = sp.name;
            c.ll.channels = { {1.0, {f0, 0.0}, d0, true} };
            c.kp = std::make_shared<KPModel>();
            c.kp->channels = { {1.0, sol} };
            curves.push_back(std::move(c));
        }

        writeCSV("cf_phialpha.csv", curves, {1.2, 2.5, 5.0}, 200.0, 150);
    }
    return 0;
}
