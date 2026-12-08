#include "soplex.h"
#include <cstdio>
#include <cstring>
using namespace soplex;
int main(int argc, char** argv)
{
   SoPlex sp;
   sp.setIntParam(SoPlex::VERBOSITY, 0);
   for(int i = 2; i < argc; i++)
      if(!sp.parseSettingsString(argv[i])) { printf("BADSETTING %s\n", argv[i]); return 1; }
   if(!sp.readFile(argv[1])) { printf("READFAIL\n"); return 1; }
   SPxSolverBase<Real>::Status st = sp.optimize();
   int nr = sp.numRows(), nc = sp.numCols();
   DVector prim(nc), dual(nr), rc(nc), sl(nr);
   double ps = 0, ds = 0, rs = 0, ss = 0;
   if(sp.hasSol()) {
      sp.getPrimal(prim); sp.getDual(dual); sp.getRedCost(rc); sp.getSlacksReal(sl);
      for(int i = 0; i < nc; i++) { ps += prim[i]; rs += rc[i]; }
      for(int i = 0; i < nr; i++) { ds += dual[i]; ss += sl[i]; }
   }
   double bv=0,sb=0,rv=0,sr=0,dv=0,sd=0,cv=0,sc=0;
   sp.getBoundViolation(bv,sb); sp.getRowViolation(rv,sr); sp.getDualViolation(dv,sd); sp.getRedCostViolation(cv,sc);
   int nb = 0;
   if(sp.hasBasis()) { for(int i = 0; i < nr; i++) if(sp.basisRowStatus(i) == SPxSolverBase<Real>::BASIC) nb++; for(int j = 0; j < nc; j++) if(sp.basisColStatus(j) == SPxSolverBase<Real>::BASIC) nb++; }
   printf("st=%d it=%d obj=%.15e pf=%d df=%d ps=%.12e ds=%.12e rs=%.12e ss=%.12e viol=%.6e,%.6e,%.6e,%.6e nb=%d\n", (int)st, sp.numIterations(), sp.objValueReal(),
          (int)sp.isPrimalFeasible(), (int)sp.isDualFeasible(), ps, ds, rs, ss, bv, rv, dv, cv, nb);
   return 0;
}
