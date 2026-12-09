using System.Text;

namespace SoPlexSharp.Tests;

public class SoPlexApiTests
{
    /// <summary>max x + y  s.t.  x + 2y &lt;= 4,  3x + y &lt;= 6,  x, y &gt;= 0  (optimum x = 1.6, y = 1.2, obj = 2.8)</summary>
    private static SoPlex BuildSmallLP(out StringBuilder output)
    {
        SoPlex sp = TestUtil.CreateQuiet(out output);
        sp.SetIntParam(IntParam.ObjSense, SoPlexConst.ObjSenseMaximize);

        var empty = new DSVectorBase<double>(0);
        sp.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));
        sp.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));

        var r1 = new DSVectorBase<double>(2);
        r1.Add(0, 1.0);
        r1.Add(1, 2.0);
        sp.AddRowReal(new LPRowBase<double>(-Spx.Infinity, r1, 4.0));

        var r2 = new DSVectorBase<double>(2);
        r2.Add(0, 3.0);
        r2.Add(1, 1.0);
        sp.AddRowReal(new LPRowBase<double>(-Spx.Infinity, r2, 6.0));

        return sp;
    }

    [Fact]
    public void SolvesSmallLP()
    {
        SoPlex sp = BuildSmallLP(out _);

        Assert.Equal(2, sp.NumRows);
        Assert.Equal(2, sp.NumCols);
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(2.8, sp.ObjValueReal(), 1e-9);

        var x = new VectorBase<double>(2);
        Assert.True(sp.GetPrimal(x));
        Assert.Equal(1.6, x[0], 1e-9);
        Assert.Equal(1.2, x[1], 1e-9);

        var y = new VectorBase<double>(2);
        Assert.True(sp.GetDual(y));
        Assert.Equal(0.4, y[0], 1e-9);
        Assert.Equal(0.2, y[1], 1e-9);

        Assert.True(sp.HasBasis);
        Assert.Equal(VarStatus.Basic, sp.BasisColStatus(0));
        Assert.Equal(VarStatus.Basic, sp.BasisColStatus(1));
    }

    [Fact]
    public void ModificationsInvalidateAndResolve()
    {
        SoPlex sp = BuildSmallLP(out _);
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());

        // make y more expensive: optimum moves to x = 2, y = 0
        sp.ChangeObjReal(1, 0.1);
        Assert.False(sp.HasSol());
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(2.0, sp.ObjValueReal(), 1e-9);

        // bound x <= 1: optimum x = 1, y = 1.5
        sp.ChangeUpperReal(0, 1.0);
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(1.15, sp.ObjValueReal(), 1e-9);

        // remove the second row, the bound and the right-hand side of the first row: unbounded
        sp.RemoveRowReal(1);
        sp.ChangeUpperReal(0, Spx.Infinity);
        sp.ChangeRhsReal(0, Spx.Infinity);
        Assert.Equal(1, sp.NumRows);

        // warm start from the previous basis ends with "optimal with unscaled violations" after one iteration,
        // exactly as in C++ SoPlex 9.0; from scratch, the simplifier detects unboundedness
        Assert.Equal(SPxSolverStatus.OptimalUnscaledViolations, sp.Optimize());
        Assert.Equal(1, sp.NumIterations);
        sp.ClearBasis();
        Assert.Equal(SPxSolverStatus.Unbounded, sp.Optimize());
        Assert.Equal(0, sp.NumIterations);
    }

    [Fact]
    public void ExactSolveGivesRationalOptimum()
    {
        SoPlex sp = BuildSmallLP(out _);
        sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
        sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        sp.SetRealParam(RealParam.FeasTol, 0.0);
        sp.SetRealParam(RealParam.OptTol, 0.0);

        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(new Rational(14, 5), sp.ObjValueRational());

        var x = new VectorBase<Rational>(2);
        Assert.True(sp.GetPrimalRational(x));
        Assert.Equal(new Rational(8, 5), x[0]);
        Assert.Equal(new Rational(6, 5), x[1]);

        Assert.True(sp.GetBoundViolationRational(out Rational bv, out _));
        Assert.Equal(Rational.Zero, bv);
    }

    [Fact]
    public void DetectsInfeasibilityExactly()
    {
        SoPlex sp = TestUtil.CreateQuiet(out _);
        sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);

        var empty = new DSVectorBase<double>(0);
        sp.AddColReal(new LPColBase<double>(1.0, empty, 1.0, 0.0));
        var row = new DSVectorBase<double>(1);
        row.Add(0, 1.0);
        sp.AddRowReal(new LPRowBase<double>(2.0, row, Spx.Infinity));

        Assert.Equal(SPxSolverStatus.Infeasible, sp.Optimize());

        sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        sp.SetRealParam(RealParam.FeasTol, 0.0);
        sp.SetRealParam(RealParam.OptTol, 0.0);
        Assert.Equal(SPxSolverStatus.Infeasible, sp.Optimize());
        Assert.True(sp.HasDualFarkas());
    }

    [Theory]
    [InlineData("lp")]
    [InlineData("mps")]
    public void WritesAndRereadsLP(string ending)
    {
        string dir = Directory.CreateTempSubdirectory("soplexsharp").FullName;

        try
        {
            SoPlex sp = TestUtil.CreateQuiet(out _);
            Assert.True(sp.ReadFile(TestUtil.Instance("agg.mps")));
            Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
            double obj = sp.ObjValueReal();

            string file = Path.Combine(dir, "agg." + ending);
            Assert.True(sp.WriteFile(file));

            SoPlex sp2 = TestUtil.CreateQuiet(out _);
            Assert.True(sp2.ReadFile(file));
            Assert.Equal(sp.NumRows, sp2.NumRows);
            Assert.Equal(sp.NumCols, sp2.NumCols);
            Assert.Equal(sp.NumNonzeros, sp2.NumNonzeros);
            Assert.Equal(SPxSolverStatus.Optimal, sp2.Optimize());
            Assert.Equal(obj, sp2.ObjValueReal(), 1e-6 * Math.Abs(obj));
        }
        finally
        {
            Directory.Delete(dir, true);
        }
    }

    [Fact]
    public void BasisFileWarmStartNeedsNoIterations()
    {
        string dir = Directory.CreateTempSubdirectory("soplexsharp").FullName;

        try
        {
            var rows = new NameSet();
            var cols = new NameSet();
            SoPlex sp = TestUtil.CreateQuiet(out _);
            Assert.True(sp.ReadFile(TestUtil.Instance("sc50a.mps"), rows, cols));
            Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
            Assert.True(sp.NumIterations > 0);

            string basFile = Path.Combine(dir, "sc50a.bas");
            Assert.True(sp.WriteBasisFile(basFile, rows, cols));

            var rows2 = new NameSet();
            var cols2 = new NameSet();
            SoPlex sp2 = TestUtil.CreateQuiet(out _);
            Assert.True(sp2.ReadFile(TestUtil.Instance("sc50a.mps"), rows2, cols2));
            Assert.True(sp2.ReadBasisFile(basFile, rows2, cols2));
            Assert.Equal(SPxSolverStatus.Optimal, sp2.Optimize());
            Assert.Equal(0, sp2.NumIterations);
            Assert.Equal(sp.ObjValueReal(), sp2.ObjValueReal(), 1e-9);
        }
        finally
        {
            Directory.Delete(dir, true);
        }
    }

    [Fact]
    public void SettingsRoundTrip()
    {
        string dir = Directory.CreateTempSubdirectory("soplexsharp").FullName;

        try
        {
            SoPlex sp = TestUtil.CreateQuiet(out _);
            Assert.True(sp.ParseSettingsString("int:pricer = 3"));
            Assert.True(sp.ParseSettingsString("real:feastol=1e-8"));
            Assert.True(sp.ParseSettingsString("bool:ratrec = false"));
            Assert.True(sp.ParseSettingsString("uint:random_seed = 42"));
            Assert.False(sp.ParseSettingsString("int:nosuchparam = 1"));
            Assert.False(sp.ParseSettingsString("int:pricer = 9"));

            string file = Path.Combine(dir, "test.set");
            Assert.True(sp.SaveSettingsFile(file, true));

            SoPlex sp2 = TestUtil.CreateQuiet(out _);
            Assert.True(sp2.LoadSettingsFile(file));
            Assert.Equal(3, sp2.GetIntParam(IntParam.Pricer));
            Assert.Equal(1e-8, sp2.GetRealParam(RealParam.FeasTol));
            Assert.False(sp2.GetBoolParam(BoolParam.RatRec));
            Assert.Equal(42u, sp2.RandomSeed);

            // PaPILO is not available in this port; precision boosting is (on by default, as with MPFR)
            Assert.False(sp2.SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierPapilo));
            Assert.True(sp2.GetBoolParam(BoolParam.PrecisionBoosting));
            Assert.True(sp2.SetBoolParam(BoolParam.PrecisionBoosting, false));
        }
        finally
        {
            Directory.Delete(dir, true);
        }
    }

    [Fact]
    public void BasisInverseRowsMultiplyToIdentity()
    {
        SoPlex sp = TestUtil.CreateQuiet(out _);
        Assert.True(sp.ReadFile(TestUtil.Instance("afiro.mps")));
        sp.SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);
        sp.SetIntParam(IntParam.Scaler, SoPlexConst.ScalerOff);
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());

        int m = sp.NumRows;
        var coef = new double[m];

        // e_r^T B^-1 B = e_r^T: multiply the inverse row with the basis matrix
        for (int r = 0; r < m; r++)
        {
            Assert.True(sp.GetBasisInverseRowReal(r, coef));
            var tmp = (double[])coef.Clone();
            Assert.True(sp.MultBasisTranspose(tmp));

            for (int k = 0; k < m; k++)
                Assert.Equal(k == r ? 1.0 : 0.0, tmp[k], 1e-9);
        }
    }

    [Fact]
    public void ExactSolveWithLifting()
    {
        // lifting adds columns/rows during the refinement; C++ SoPlex 9.0 reads past the end of its range type arrays
        // here (see PORTING.md). Expected values from C++ with the same fix.
        SoPlex sp = TestUtil.CreateQuiet(out _);
        sp.SetIntParam(IntParam.ReadMode, SoPlexConst.ReadModeRational);
        sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        sp.SetIntParam(IntParam.CheckMode, SoPlexConst.CheckModeRational);
        sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
        sp.SetRealParam(RealParam.FeasTol, 0.0);
        sp.SetRealParam(RealParam.OptTol, 0.0);
        sp.SetBoolParam(BoolParam.Lifting, true);
        Assert.True(sp.ReadFile(TestUtil.Instance("agg.mps")));
        int cols = sp.NumColsRational(), rows = sp.NumRowsRational();

        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(84, sp.NumIterations);
        Assert.Equal(Rational.FromString("-150353171359847126442048251270192995142574302821477053084752437976176/"
                                         + "4177432304523786497703342040225061463970122353905251883603125"),
                     sp.ObjValueRational());
        Assert.Equal(cols, sp.NumColsRational());
        Assert.Equal(rows, sp.NumRowsRational());
    }

    [Theory]
    [InlineData("afiro.mps")]
    [InlineData("adlittle.mps")]
    [InlineData("agg.mps")]
    public void ExactSolveAfterScaledRealSolveUsesUnscaledLP(string instance)
    {
        // the real LP is persistently scaled by the floating-point solve; switching to exact solving must sync the
        // unscaled LP (C++ SoPlex 9.0 copies the scaled values, see PORTING.md)
        SoPlex sp = TestUtil.CreateQuiet(out _);
        Assert.True(sp.ReadFile(TestUtil.Instance(instance)));
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());

        sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
        AssertRationalLPEqualsRealLP(sp);

        sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        sp.SetRealParam(RealParam.FeasTol, 0.0);
        sp.SetRealParam(RealParam.OptTol, 0.0);
        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        AssertRationalLPEqualsRealLP(sp);
    }

    private static void AssertRationalLPEqualsRealLP(SoPlex sp)
    {
        Assert.Equal(sp.NumRows, sp.NumRowsRational());
        Assert.Equal(sp.NumCols, sp.NumColsRational());

        for (int r = 0; r < sp.NumRows; r++)
        {
            Assert.Equal(new Rational(sp.LhsReal(r)), sp.LhsRational(r));
            Assert.Equal(new Rational(sp.RhsReal(r)), sp.RhsRational(r));
        }

        for (int c = 0; c < sp.NumCols; c++)
        {
            Assert.Equal(new Rational(sp.ObjReal(c)), sp.ObjRational(c));
            Assert.Equal(new Rational(sp.LowerReal(c)), sp.LowerRational(c));
            Assert.Equal(new Rational(sp.UpperReal(c)), sp.UpperRational(c));
        }
    }

    [Fact]
    public void PrecisionBoostingSolvesExactly()
    {
        // without iterative refinement the double precision solve is used only once; recovering from its
        // inaccuracy needs the multiprecision (boosted) solver
        SoPlex sp = TestUtil.CreateQuiet(out _);
        sp.SetIntParam(IntParam.ReadMode, SoPlexConst.ReadModeRational);
        sp.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        sp.SetIntParam(IntParam.CheckMode, SoPlexConst.CheckModeRational);
        sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
        sp.SetRealParam(RealParam.FeasTol, 0.0);
        sp.SetRealParam(RealParam.OptTol, 0.0);
        sp.SetBoolParam(BoolParam.IterativeRefinement, false);
        Assert.True(sp.GetBoolParam(BoolParam.PrecisionBoosting));
        Assert.True(sp.ReadFile(TestUtil.Instance("afiro.mps")));

        Assert.Equal(SPxSolverStatus.Optimal, sp.Optimize());
        Assert.Equal(new Rational(-406659, 875), sp.ObjValueRational());
        Assert.True(sp.NumPrecisionBoosts >= 1); // (the boosted solver starts from the stored basis, here already optimal)
    }
}
