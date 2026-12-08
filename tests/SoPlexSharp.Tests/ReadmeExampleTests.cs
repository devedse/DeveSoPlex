// The library example of README.md (kept identical so that it is known to compile and work).
using SoPlexSharp;

namespace SoPlexSharp.Tests;

public class ReadmeExampleTests
{
    [Fact]
    public void LibraryExampleWorks()
    {
        var soplex = new SoPlex();                              // SoPlexBase<double>
        soplex.SetIntParam(IntParam.Verbosity, 0);
        soplex.SetIntParam(IntParam.ObjSense, SoPlexConst.ObjSenseMaximize);

        var empty = new DSVectorBase<double>(0);
        soplex.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));   // obj, column, upper, lower
        soplex.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));

        var row = new DSVectorBase<double>(2);
        row.Add(0, 1.0);
        row.Add(1, 2.0);
        soplex.AddRowReal(new LPRowBase<double>(-Spx.Infinity, row, 4.0));         // lhs, row, rhs

        Assert.Equal(SPxSolverStatus.Optimal, soplex.Optimize());
        var x = new VectorBase<double>(soplex.NumCols);
        Assert.True(soplex.GetPrimal(x));
        Assert.Equal(4.0, soplex.ObjValueReal());
        Assert.Equal(4.0, x[0]);
        Assert.Equal(0.0, x[1]);

        // exact solve of the same LP
        soplex.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);  // keep a rational copy of the LP
        soplex.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
        soplex.SetRealParam(RealParam.FeasTol, 0.0);
        soplex.SetRealParam(RealParam.OptTol, 0.0);
        Assert.Equal(SPxSolverStatus.Optimal, soplex.Optimize());
        Rational exact = soplex.ObjValueRational();
        Assert.Equal(new Rational(4), exact);
    }
}
