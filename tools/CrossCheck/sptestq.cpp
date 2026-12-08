#include "soplex.h"
#include <cstdio>
#include <cstring>
using namespace soplex;
int main(int argc, char** argv)
{
   // pseudo-setting "mixed": read and solve in floating point first, then switch to exact solving
   bool mixed = false;
   for(int i = 2; i < argc; i++)
      if(strcmp(argv[i], "mixed") == 0) mixed = true;
   SoPlex sp;
   sp.setIntParam(SoPlex::VERBOSITY, 0);
   sp.setBoolParam(SoPlex::PRECISION_BOOSTING, false);
   if(!mixed) {
      sp.setIntParam(SoPlex::READMODE, SoPlex::READMODE_RATIONAL);
      sp.setIntParam(SoPlex::SOLVEMODE, SoPlex::SOLVEMODE_RATIONAL);
      sp.setIntParam(SoPlex::CHECKMODE, SoPlex::CHECKMODE_RATIONAL);
      sp.setIntParam(SoPlex::SYNCMODE, SoPlex::SYNCMODE_AUTO);
      sp.setRealParam(SoPlex::FEASTOL, 0.0);
      sp.setRealParam(SoPlex::OPTTOL, 0.0);
   }
   for(int i = 2; i < argc; i++)
      if(strcmp(argv[i], "mixed") != 0 && !sp.parseSettingsString(argv[i])) { printf("BADSETTING %s\n", argv[i]); return 1; }
   if(!sp.readFile(argv[1])) { printf("READFAIL\n"); return 1; }
   SPxSolverBase<Real>::Status st = sp.optimize();
   if(mixed) {
      printf("real st=%d it=%d obj=%.15e\n", (int)st, sp.numIterations(), sp.objValueReal());
      sp.setIntParam(SoPlex::SYNCMODE, SoPlex::SYNCMODE_AUTO);
      sp.setIntParam(SoPlex::SOLVEMODE, SoPlex::SOLVEMODE_RATIONAL);
      sp.setIntParam(SoPlex::CHECKMODE, SoPlex::CHECKMODE_RATIONAL);
      sp.setRealParam(SoPlex::FEASTOL, 0.0);
      sp.setRealParam(SoPlex::OPTTOL, 0.0);
      st = sp.optimize();
   }
   int nr = sp.numRowsRational(), nc = sp.numColsRational();
   Rational ps = 0, ds = 0;
   if(sp.hasSol()) {
      VectorRational prim(nc), dual(nr);
      sp.getPrimalRational(prim); sp.getDualRational(dual);
      for(int i = 0; i < nc; i++) ps += prim[i];
      for(int i = 0; i < nr; i++) ds += dual[i];
   }
   Rational bv, sb, rv, sr, cv, sc, dv, sd;
   bool v1 = sp.getBoundViolationRational(bv, sb), v2 = sp.getRowViolationRational(rv, sr), v3 = sp.getRedCostViolationRational(cv, sc), v4 = sp.getDualViolationRational(dv, sd);
   printf("st=%d it=%d ref=%d obj=%s ps=%s ds=%s viol=%d%d%d%d %s %s %s %s\n", (int)st, sp.numIterations(), sp.numRefinements(), sp.objValueRational().str().c_str(),
          ps.str().c_str(), ds.str().c_str(), v1, v2, v3, v4, bv.str().c_str(), rv.str().c_str(), cv.str().c_str(), dv.str().c_str());
   return 0;
}
