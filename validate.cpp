// validate.cpp : KP <-> LL consistency check
//   1. Solve a Gaussian potential numerically, extract (f0, d0).
//   2. Compare C_KP(k;R) with C_LL(k;R) using the extracted parameters.
//   Expected: agreement at the few-% level for R >~ 1.5 fm (ERE + Gaussian
//   source are the only approximations separating the two).
//
//   This is a CODE cross-check, not a physics calculation. We deliberately use
//   the simplest fully-specified system -- a pair of IDENTICAL SPIN-0 BOSONS --
//   so there is no ambiguity in spin weights or channel structure:
//     * single channel, weight = 1 (spin 0 has one state)
//     * quantum-statistics term +exp(-4 k^2 R^2)  (symmetric pair)
//     * symmetrised s-wave interaction  (gsym = 2)
//   The reduced mass is set to the phi-p value to match the project, but for
//   this consistency check its exact value is immaterial.
// build: g++ -O2 -std=c++17 validate.cpp -o validate
#include "FemtoModels.hpp"
#include <cstdio>

int main() {
    using namespace femto;

    const double mPhi = 1019.461, mP = 938.272;      // MeV
    const double mu = mPhi*mP/(mPhi + mP);            // ~488.6 MeV (project value)

    // Attractive Gaussian as a generic test interaction
    auto V = gaussianPotential({{-40.0, 1.0}});       // V0=-40 MeV, b=1.0 fm
    auto solver = std::make_shared<RadialSolverS>(V, mu);

    double f0, d0;
    solver->scatteringParams(f0, d0);
    std::printf("Test system: identical spin-0 bosons, mu = %.2f MeV\n", mu);
    std::printf("Extracted ERE params (femto convention): f0 = %.4f fm, d0 = %.4f fm\n",
                f0, d0);

    // LL model: identical spin-0 bosons (via factory)
    LLModel ll = makeLL_identicalBosons({f0, 0.0}, d0);

    // KP model with identical physics
    KPModel kp;
    kp.identical   = true;
    kp.qsAmplitude = +1.0;
    kp.channels    = { {1.0, solver} };

    for (double R : {1.2, 2.0, 3.0, 5.0}) {
        std::printf("\n  R = %.1f fm\n  k*[MeV/c]   C_LL      C_KP      diff[%%]\n", R);
        for (double kMeV : {10., 20., 40., 60., 80., 120., 160., 200.}) {
            double k = kMeV/HBARC;
            double cll = ll.C(k, R);
            double ckp = kp.C(k, R);
            std::printf("  %8.0f   %.5f   %.5f   %+6.2f\n",
                        kMeV, cll, ckp, 100.0*(ckp - cll)/cll);
        }
    }
    return 0;
}
