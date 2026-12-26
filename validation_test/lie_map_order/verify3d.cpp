// Reads h and Taylor coefficients of B at half steps, builds the map, evaluates states.
#include "rad_truncated_lie_map.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
namespace lie=rad_lie::truncated;
int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: verify3d FIELD_FILE\n";
        return 1;
    }
    std::ifstream f(argv[1]);
    int steps, ns;
    double len, norm;
    if (!(f >> steps >> len >> norm >> ns) || steps <= 0 || ns <= 0 ||
        len <= 0.0) {
        std::cerr << "Invalid field header\n";
        return 1;
    }
 std::vector<lie::Field> F(2*steps+1);
 for(auto& q:F){ f>>q.curvature; for(auto* t:{&q.bx,&q.by,&q.bs}) for(int i=0;i<8;i++) for(int j=0;j<8;j++) f>>(*t)[i][j]; }
 std::vector<lie::State> S(ns); for(auto& s:S) for(double& x:s) f>>x;
 if(!f){std::cerr<<"read";return 1;}
 std::cout<<std::setprecision(17);
 for(int o:{2,4,6}){ auto m=lie::Integrate(o,0,len,steps,[&](double s){return lie::Hamiltonian(o,F[(int)std::lround(s/len*2*steps)],norm,1.);},1e-9);
  auto fac=lie::Factorize(o,m); auto T=S; lie::Track(o,fac,T.data(),T.size(),16,1e-15,30);
  for(int k=0;k<ns;k++){ auto e=lie::Evaluate(o,m,S[k]); std::cout<<o<<" "<<k; for(double x:e)std::cout<<" "<<x; for(double x:T[k])std::cout<<" "<<x; std::cout<<"\n"; } } }
