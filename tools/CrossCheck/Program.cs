// Prints a one-line summary of a solve (status, iterations, objective, solution checksums, violations) in exactly
// the format of sptest.cpp / sptestq.cpp, so that runs of SoPlexSharp and C++ SoPlex can be compared textually.
//   CrossCheck real <lpfile> [settings...]      (sptest)
//   CrossCheck exact <lpfile> [settings...]     (sptestq)
using SoPlexSharp;

if (args.Length < 2 || (args[0] != "real" && args[0] != "exact"))
{
    Console.Error.WriteLine("usage: CrossCheck real|exact <lpfile> [<type>:<name>=<value> ...]");
    return 1;
}

var sp = new SoPlex();
sp.SetIntParam(IntParam.Verbosity, 0);

// pseudo-setting "mixed" (exact only): read and solve in floating point first, then switch to exact solving
bool mixed = args[0] == "exact" && args.Skip(2).Contains("mixed");

if (args[0] == "exact")
    sp.SetBoolParam(BoolParam.PrecisionBoosting, false);

if (args[0] == "exact" && !mixed)
{
    sp.SetIntParam(IntParam.ReadMode, SoPlexConst.ReadModeRational);
    sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
    sp.SetIntParam(IntParam.CheckMode, SoPlexConst.CheckModeRational);
    sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
    sp.SetRealParam(RealParam.FeasTol, 0.0);
    sp.SetRealParam(RealParam.OptTol, 0.0);
}

for (int i = 2; i < args.Length; i++)
{
    if (args[i] != "mixed" && !sp.ParseSettingsString(args[i]))
    {
        Console.WriteLine($"BADSETTING {args[i]}");
        return 1;
    }
}

if (!sp.ReadFile(args[1]))
{
    Console.WriteLine("READFAIL");
    return 1;
}

SPxSolverStatus st = sp.Optimize();

if (mixed)
{
    Console.WriteLine(CFmt.Sprintf("real st=%d it=%d obj=%.15e", (int)st, sp.NumIterations, sp.ObjValueReal()));
    sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
    sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
    sp.SetIntParam(IntParam.CheckMode, SoPlexConst.CheckModeRational);
    sp.SetRealParam(RealParam.FeasTol, 0.0);
    sp.SetRealParam(RealParam.OptTol, 0.0);
    st = sp.Optimize();
}

if (args[0] == "real")
{
    int nr = sp.NumRows, nc = sp.NumCols;
    var prim = new VectorBase<double>(nc);
    var dual = new VectorBase<double>(nr);
    var rc = new VectorBase<double>(nc);
    var sl = new VectorBase<double>(nr);
    double ps = 0, ds = 0, rs = 0, ss = 0;

    if (sp.HasSol())
    {
        sp.GetPrimal(prim);
        sp.GetDual(dual);
        sp.GetRedCost(rc);
        sp.GetSlacksReal(sl);

        for (int i = 0; i < nc; i++)
        {
            ps += prim[i];
            rs += rc[i];
        }

        for (int i = 0; i < nr; i++)
        {
            ds += dual[i];
            ss += sl[i];
        }
    }

    sp.GetBoundViolation(out double bv, out _);
    sp.GetRowViolation(out double rv, out _);
    sp.GetDualViolation(out double dv, out _);
    sp.GetRedCostViolation(out double cv, out _);
    int nb = 0;

    if (sp.HasBasis)
    {
        for (int i = 0; i < nr; i++)
            if (sp.BasisRowStatus(i) == VarStatus.Basic)
                nb++;

        for (int j = 0; j < nc; j++)
            if (sp.BasisColStatus(j) == VarStatus.Basic)
                nb++;
    }

    Console.WriteLine(CFmt.Sprintf("st=%d it=%d obj=%.15e pf=%d df=%d ps=%.12e ds=%.12e rs=%.12e ss=%.12e viol=%.6e,%.6e,%.6e,%.6e nb=%d",
        (int)st, sp.NumIterations, sp.ObjValueReal(), sp.IsPrimalFeasible() ? 1 : 0, sp.IsDualFeasible() ? 1 : 0,
        ps, ds, rs, ss, bv, rv, dv, cv, nb));
}
else
{
    int nr = sp.NumRowsRational(), nc = sp.NumColsRational();
    Rational ps = Rational.Zero, ds = Rational.Zero;

    if (sp.HasSol())
    {
        var prim = new VectorBase<Rational>(nc);
        var dual = new VectorBase<Rational>(nr);
        sp.GetPrimalRational(prim);
        sp.GetDualRational(dual);

        for (int i = 0; i < nc; i++)
            ps += prim[i];

        for (int i = 0; i < nr; i++)
            ds += dual[i];
    }

    bool v1 = sp.GetBoundViolationRational(out Rational bv, out _);
    bool v2 = sp.GetRowViolationRational(out Rational rv, out _);
    bool v3 = sp.GetRedCostViolationRational(out Rational cv, out _);
    bool v4 = sp.GetDualViolationRational(out Rational dv, out _);

    Console.WriteLine($"st={(int)st} it={sp.NumIterations} ref={sp.NumRefinements} obj={sp.ObjValueRational().Str()} "
        + $"ps={ps.Str()} ds={ds.Str()} viol={(v1 ? 1 : 0)}{(v2 ? 1 : 0)}{(v3 ? 1 : 0)}{(v4 ? 1 : 0)} "
        + $"{bv.Str()} {rv.Str()} {cv.Str()} {dv.Str()}");
}

return 0;
