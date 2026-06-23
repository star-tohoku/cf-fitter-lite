#include "FemtoModels.hpp"
#include <cstdio>
int main(){
  using namespace femto;
  // Reduced mass: phi-p, mu = m_phi*m_p/(m_phi+m_p). For this square-well
  // benchmark the value is arbitrary (any mu gives a self-consistent
  // analytic-vs-numeric check); we use phi-p to match the project.
  double mu=488.6;
  // --- analytic check: square well V0=-40 MeV, b=1 fm ---
  auto Vsq=[](double r){ return r<1.0 ? -40.0 : 0.0; };
  RadialSolverS s(Vsq,mu,60.0,0.002,12.0); // fine grid for the discontinuity
  double K=std::sqrt(2*mu*40.0)/HBARC;
  for(double k:{0.02,0.05,0.10,0.30}){
    double dAna=-k*1.0+std::atan(k/K*std::tan(K*1.0));
    double dNum=s.solve(k).delta;
    printf("k=%.2f  delta_numeric=%+.5f  delta_analytic=%+.5f\n",k,dNum,dAna);
  }
  double f0,d0; s.scatteringParams(f0,d0);
  double aAna=1.0-std::tan(K)/K; // nuclear a for square well
  printf("square well: f0=%.4f fm (analytic -a = %.4f), d0=%.4f fm\n",f0,-aAna,d0);
  return 0;
}
