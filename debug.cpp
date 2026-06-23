#include "FemtoModels.hpp"
#include <cstdio>
int main(){
  using namespace femto;
  double mu=488.6;        // phi-p reduced mass
  // attractive
  auto Va=gaussianPotential({{-40.,1.0}});
  RadialSolverS sa(Va,mu);
  // repulsive
  auto Vr=gaussianPotential({{+40.,1.0}});
  RadialSolverS sr(Vr,mu);
  for(double k:{0.02,0.05,0.1}){
    auto wa=sa.solve(k); auto wr=sr.solve(k);
    printf("k=%.2f  delta_attr=%+.4f rad  delta_rep=%+.4f rad\n",k,wa.delta,wr.delta);
  }
  // zero-energy-ish wave function shape near origin, attractive
  auto w=sa.solve(0.02);
  printf("\nattractive |psi0| at small r (k=0.02/fm):\n");
  for(int i: {9,49,99,199,499}){ // r=0.1,0.5,1,2,5
    printf("  r=%.2f  |psi0|=%.3f  (expected ~ 1 - a/r enhancement if attractive)\n",
      sa.rAt(i), std::sqrt(w.psi0sq[i]));
  }
  return 0;
}
