// Port of statistics.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Class for collecting statistical information (C++ SoPlexBase::Statistics).</summary>
public sealed class SoPlexStatistics<R> where R : struct, INumber<R>
{
    /// <summary>reading time not included in solving time</summary>
    public Timer ReadingTime;
    /// <summary>solving time</summary>
    public Timer SolvingTime;
    /// <summary>preprocessing time</summary>
    public Timer PreprocessingTime;
    /// <summary>simplex time</summary>
    public Timer SimplexTime;
    /// <summary>time for synchronization between real and rational LP (included in solving time)</summary>
    public Timer SyncTime;
    /// <summary>time for transforming LPs (included in solving time)</summary>
    public Timer TransformTime;
    /// <summary>time for rational LP solving (included in solving time)</summary>
    public Timer RationalTime;
    /// <summary>solving time with initial precision (included in solving time)</summary>
    public Timer InitialPrecisionTime;
    /// <summary>solving time with extended precision (included in solving time)</summary>
    public Timer ExtendedPrecisionTime;
    /// <summary>time for rational reconstructions</summary>
    public Timer ReconstructionTime;
    /// <summary>time for the precision boosting step (included in solving time)</summary>
    public Timer BoostingStepTime;
    /// <summary>type of timer (user or wallclock)</summary>
    public Timer.TimerType TimerType;

    public double MultTimeSparse;
    public double MultTimeFull;
    public double MultTimeColwise;
    public double MultTimeUnsetup;
    public int MultSparseCalls;
    public int MultFullCalls;
    public int MultColwiseCalls;
    public int MultUnsetupCalls;
    public double LuFactorizationTimeReal;
    public double LuSolveTimeReal;
    public double LuFactorizationTimeRational;
    public double LuSolveTimeRational;
    public double FpTime;
    public int Iterations;
    public int IterationsPrimal;
    public int IterationsFromBasis;
    public int IterationsPolish;
    public int IterationsFP;
    public int Boundflips;
    public int BoostedIterations;
    public int BoostedIterationsPrimal;
    public int BoostedIterationsFromBasis;
    public int BoostedIterationsPolish;
    public int BoostedBoundflips;
    public int LuFactorizationsReal;
    public int LuSolvesReal;
    public int LuFactorizationsRational;
    public int RationalReconstructions;
    public int Refinements;
    public int StallRefinements;
    public int PivotRefinements;
    public int FeasRefinements;
    public int UnbdRefinements;
    public int PrecBoosts;
    public int StallPrecBoosts;
    public int PivotPrecBoosts;
    public int FeasPrecBoosts;
    public int UnbdPrecBoosts;

    // Improved dual simplex statistics
    public int CallsReducedProb;
    public int IterationsInit;
    public int IterationsRedProb;
    public int IterationsCompProb;
    public int NumRedProbRows;
    public int NumRedProbCols;
    public int DegenPivotsPrimal;
    public int DegenPivotsDual;
    public int DegenPivotCandPrimal;
    public int DegenPivotCandDual;
    public R SumDualDegen;
    public R SumPrimalDegen;
    public R TotalBoundViol;
    public R TotalRowViol;
    public R MaxBoundViol;
    public R MaxRowViol;
    public int RedProbStatus;
    public int CompProbStatus;
    public R FinalCompObj;

    // Numerics
    /// <summary>condition number estimate of the optimal basis matrix</summary>
    public R FinalBasisCondition;

    public SoPlexStatistics(Timer.TimerType ttype = Timer.TimerType.UserTime)
    {
        TimerType = ttype;
        ReadingTime = TimerFactory.CreateTimer(TimerType);
        SolvingTime = TimerFactory.CreateTimer(TimerType);
        PreprocessingTime = TimerFactory.CreateTimer(TimerType);
        SimplexTime = TimerFactory.CreateTimer(TimerType);
        SyncTime = TimerFactory.CreateTimer(TimerType);
        TransformTime = TimerFactory.CreateTimer(TimerType);
        RationalTime = TimerFactory.CreateTimer(TimerType);
        InitialPrecisionTime = TimerFactory.CreateTimer(TimerType);
        ExtendedPrecisionTime = TimerFactory.CreateTimer(TimerType);
        ReconstructionTime = TimerFactory.CreateTimer(TimerType);
        BoostingStepTime = TimerFactory.CreateTimer(TimerType);
        ClearAllData();
    }

    public SoPlexStatistics(SoPlexStatistics<R> other) : this(other.TimerType) { }

    /// <summary>assignment operator</summary>
    public SoPlexStatistics<R> Assign(SoPlexStatistics<R> rhs)
    {
        ReadingTime = rhs.ReadingTime.Clone();
        SolvingTime = rhs.SolvingTime.Clone();
        PreprocessingTime = rhs.PreprocessingTime.Clone();
        SimplexTime = rhs.SimplexTime.Clone();
        SyncTime = rhs.SyncTime.Clone();
        TransformTime = rhs.TransformTime.Clone();
        RationalTime = rhs.RationalTime.Clone();
        InitialPrecisionTime = rhs.InitialPrecisionTime.Clone();
        ExtendedPrecisionTime = rhs.ExtendedPrecisionTime.Clone();
        ReconstructionTime = rhs.ReconstructionTime.Clone();
        BoostingStepTime = rhs.BoostingStepTime.Clone();
        TimerType = rhs.TimerType;

        MultTimeSparse = rhs.MultTimeSparse;
        MultTimeFull = rhs.MultTimeFull;
        MultTimeColwise = rhs.MultTimeColwise;
        MultTimeUnsetup = rhs.MultTimeUnsetup;
        MultSparseCalls = rhs.MultSparseCalls;
        MultFullCalls = rhs.MultFullCalls;
        MultColwiseCalls = rhs.MultColwiseCalls;
        MultUnsetupCalls = rhs.MultUnsetupCalls;
        LuFactorizationTimeReal = rhs.LuFactorizationTimeReal;
        LuSolveTimeReal = rhs.LuSolveTimeReal;
        LuFactorizationTimeRational = rhs.LuFactorizationTimeRational;
        LuSolveTimeRational = rhs.LuSolveTimeRational;
        FpTime = rhs.FpTime;
        Iterations = rhs.Iterations;
        IterationsPrimal = rhs.IterationsPrimal;
        IterationsFromBasis = rhs.IterationsFromBasis;
        IterationsPolish = rhs.IterationsPolish;
        IterationsFP = rhs.IterationsFP;
        Boundflips = rhs.Boundflips;
        BoostedIterations = rhs.BoostedIterations;
        BoostedIterationsPrimal = rhs.BoostedIterationsPrimal;
        BoostedIterationsFromBasis = rhs.BoostedIterationsFromBasis;
        BoostedIterationsPolish = rhs.BoostedIterationsPolish;
        BoostedBoundflips = rhs.BoostedBoundflips;
        LuFactorizationsReal = rhs.LuFactorizationsReal;
        LuSolvesReal = rhs.LuSolvesReal;
        LuFactorizationsRational = rhs.LuFactorizationsRational;
        RationalReconstructions = rhs.RationalReconstructions;
        Refinements = rhs.Refinements;
        StallRefinements = rhs.StallRefinements;
        PivotRefinements = rhs.PivotRefinements;
        FeasRefinements = rhs.FeasRefinements;
        UnbdRefinements = rhs.UnbdRefinements;
        PrecBoosts = rhs.PrecBoosts;
        StallPrecBoosts = rhs.StallPrecBoosts;
        PivotPrecBoosts = rhs.PivotPrecBoosts;
        FeasPrecBoosts = rhs.FeasPrecBoosts;
        UnbdPrecBoosts = rhs.UnbdPrecBoosts;

        return this;
    }

    /// <summary>clears all statistics</summary>
    public void ClearAllData()
    {
        ReadingTime.Reset();
        ClearSolvingData();
    }

    /// <summary>clears statistics on solving process</summary>
    public void ClearSolvingData()
    {
        SolvingTime.Reset();
        PreprocessingTime.Reset();
        SimplexTime.Reset();
        SyncTime.Reset();
        TransformTime.Reset();
        RationalTime.Reset();
        InitialPrecisionTime.Reset();
        ExtendedPrecisionTime.Reset();
        ReconstructionTime.Reset();
        BoostingStepTime.Reset();
        MultTimeSparse = 0.0;
        MultTimeFull = 0.0;
        MultTimeColwise = 0.0;
        MultTimeUnsetup = 0.0;
        MultSparseCalls = 0;
        MultFullCalls = 0;
        MultColwiseCalls = 0;
        MultUnsetupCalls = 0;
        LuFactorizationTimeReal = 0.0;
        LuSolveTimeReal = 0.0;
        LuFactorizationTimeRational = 0.0;
        LuSolveTimeRational = 0.0;
        FpTime = 0.0;
        Iterations = 0;
        IterationsPrimal = 0;
        IterationsFromBasis = 0;
        IterationsPolish = 0;
        IterationsFP = 0;
        Boundflips = 0;
        BoostedIterations = 0;
        BoostedIterationsPrimal = 0;
        BoostedIterationsFromBasis = 0;
        BoostedIterationsPolish = 0;
        BoostedBoundflips = 0;
        LuFactorizationsReal = 0;
        LuSolvesReal = 0;
        LuFactorizationsRational = 0;
        RationalReconstructions = 0;
        Refinements = 0;
        StallRefinements = 0;
        PivotRefinements = 0;
        FeasRefinements = 0;
        UnbdRefinements = 0;
        PrecBoosts = 0;
        StallPrecBoosts = 0;
        PivotPrecBoosts = 0;
        FeasPrecBoosts = 0;
        UnbdPrecBoosts = 0;

        CallsReducedProb = 0;
        IterationsInit = 0;
        IterationsRedProb = 0;
        IterationsCompProb = 0;
        NumRedProbRows = 0;
        NumRedProbCols = 0;
        DegenPivotsPrimal = 0;
        DegenPivotsDual = 0;
        DegenPivotCandPrimal = 0;
        DegenPivotCandDual = 0;
        SumDualDegen = R.Zero;
        SumPrimalDegen = R.Zero;
        TotalBoundViol = R.Zero;
        TotalRowViol = R.Zero;
        MaxBoundViol = R.Zero;
        MaxRowViol = R.Zero;
        RedProbStatus = 0;
        CompProbStatus = 0;
        FinalCompObj = R.Zero;
        FinalBasisCondition = R.Zero;
    }

    /// <summary>prints statistics</summary>
    public void Print(OStream os)
    {
        double solTime = SolvingTime.Time();
        double totTime = ReadingTime.Time() + solTime;
        double otherTime = solTime - SyncTime.Time() - TransformTime.Time() - PreprocessingTime.Time() -
                           SimplexTime.Time() - RationalTime.Time();

        R avgPrimalDegeneracy = IterationsPrimal > 0 ? SumPrimalDegen / R.CreateTruncating(IterationsPrimal) : R.Zero;
        R avgDualDegeneracy = (Iterations - IterationsPrimal) > 0
            ? (SumDualDegen / R.CreateTruncating(Iterations - IterationsPrimal)) : R.Zero;

        SPxOut.SetFixed(os, 2);

        os.Write("Total time          : ").Write(totTime).Write("\n")
          .Write("  Reading           : ").Write(ReadingTime.Time()).Write("\n")
          .Write("  Solving           : ").Write(solTime).Write("\n")
          .Write("  Preprocessing     : ").Write(PreprocessingTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * (PreprocessingTime.Time() / solTime)).Write("% of solving time)");

        os.Write("\n  Simplex           : ").Write(SimplexTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * (SimplexTime.Time() / solTime)).Write("% of solving time)");

        os.Write("\n  Synchronization   : ").Write(SyncTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * (SyncTime.Time() / solTime)).Write("% of solving time)");

        os.Write("\n  Transformation    : ").Write(TransformTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * TransformTime.Time() / solTime).Write("% of solving time)");

        os.Write("\n  Rational          : ").Write(RationalTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * RationalTime.Time() / solTime).Write("% of solving time)");

        os.Write("\n  InitialPrecision  : ").Write(InitialPrecisionTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * InitialPrecisionTime.Time() / solTime).Write("% of solving time)");

        os.Write("\n  ExtendedPrecision : ").Write(ExtendedPrecisionTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * ExtendedPrecisionTime.Time() / solTime).Write("% of solving time)");

        os.Write("\n  BoostingStep      : ").Write(BoostingStepTime.Time());

        if (solTime > 0)
            os.Write(" (").Write(100 * BoostingStepTime.Time() / solTime).Write("% of solving time)");

        os.Write("\n  FpTime            : ").Write(FpTime);

        if (solTime > 0)
            os.Write(" (").Write(100 * FpTime / solTime).Write("% of solving time)");

        os.Write("\n  Other             : ").Write(otherTime);

        if (solTime > 0)
            os.Write(" (").Write(100 * otherTime / solTime).Write("% of solving time)");

        os.Write("\nRefinements         : ").Write(Refinements).Write("\n")
          .Write("  Stalling          : ").Write(StallRefinements).Write("\n")
          .Write("  Pivoting          : ").Write(PivotRefinements).Write("\n")
          .Write("  Feasibility       : ").Write(FeasRefinements).Write("\n")
          .Write("  Unboundedness     : ").Write(UnbdRefinements).Write("\n");

        os.Write("Precision boosts    : ").Write(PrecBoosts).Write("\n")
          .Write("  Stalling          : ").Write(StallPrecBoosts).Write("\n")
          .Write("  Pivoting          : ").Write(PivotPrecBoosts).Write("\n")
          .Write("  Feasibility       : ").Write(FeasPrecBoosts).Write("\n")
          .Write("  Unboundedness     : ").Write(UnbdPrecBoosts).Write("\n");

        os.Write("Iterations          : ").Write(Iterations).Write("\n")
          .Write("  From scratch      : ").Write(Iterations - IterationsFromBasis);

        if (Iterations > 0)
            os.Write(" (").Write(100 * (double)(Iterations - IterationsFromBasis) / Iterations).Write("%)");

        os.Write("\n  From basis        : ").Write(IterationsFromBasis);

        if (Iterations > 0)
            os.Write(" (").Write(100 * (double)IterationsFromBasis / Iterations).Write("%)");

        os.Write("\n  Primal            : ").Write(IterationsPrimal);

        if (Iterations > 0)
            os.Write(" (").Write(100 * (double)IterationsPrimal / Iterations).Write("%)");

        os.Write("\n  Dual              : ").Write(Iterations - IterationsPrimal - IterationsPolish);

        if (Iterations > 0)
            os.Write(" (").Write(100 * (double)(Iterations - IterationsPrimal) / Iterations).Write("%)");

        os.Write("\n  Bound flips       : ").Write(Boundflips);
        os.Write("\n  Sol. polishing    : ").Write(IterationsPolish);
        os.Write("\n  First FP solve    : ").Write(IterationsFP);

        os.Write("\nIterationsBoosted   : ").Write(BoostedIterations).Write("\n")
          .Write("  From scratch      : ").Write(BoostedIterations - BoostedIterationsFromBasis);

        if (BoostedIterations > 0)
            os.Write(" (").Write(100 * (double)(BoostedIterations - BoostedIterationsFromBasis) / BoostedIterations).Write("%)");

        os.Write("\n  From basis        : ").Write(BoostedIterationsFromBasis);

        if (BoostedIterations > 0)
            os.Write(" (").Write(100 * (double)BoostedIterationsFromBasis / BoostedIterations).Write("%)");

        os.Write("\n  Primal            : ").Write(BoostedIterationsPrimal);

        if (BoostedIterations > 0)
            os.Write(" (").Write(100 * (double)BoostedIterationsPrimal / BoostedIterations).Write("%)");

        os.Write("\n  Dual              : ").Write(BoostedIterations - BoostedIterationsPrimal - BoostedIterationsPolish);

        if (BoostedIterations > 0)
            os.Write(" (").Write(100 * (double)(BoostedIterations - BoostedIterationsPrimal) / BoostedIterations).Write("%)");

        os.Write("\n  Bound flips       : ").Write(BoostedBoundflips);
        os.Write("\n  Sol. polishing    : ").Write(BoostedIterationsPolish);

        os.Write("\nLU factorizations   : ").Write(LuFactorizationsReal).Write("\n")
          .Write("  Factor. frequency : ");

        if (LuFactorizationsReal > 0)
            os.Write((double)Iterations / LuFactorizationsReal).Write(" iterations per factorization\n");
        else
            os.Write("-\n");

        os.Write("  Factor. time      : ").Write(LuFactorizationTimeReal).Write("\n");

        os.Write("LU solves           : ").Write(LuSolvesReal).Write("\n")
          .Write("  Solve frequency   : ");

        if (Iterations > 0)
            os.Write((double)LuSolvesReal / Iterations).Write(" solves per iteration\n");
        else
            os.Write("-\n");

        os.Write("  Solve time        : ").Write(LuSolveTimeReal).Write("\n");

        os.Write("Matrix-Vector ops   : \n")
          .Write("  Sparse    time    : ").Write(MultTimeSparse);

        if (solTime > 0)
            os.Write(" (").Write(100 * (MultTimeSparse / solTime)).Write("% of solving time)");

        os.Write("\n            calls   : ").Write(MultSparseCalls);
        os.Write(" (").Write(100 * (MultSparseCalls / (0.01 + Iterations))).Write("% of iterations)");
        os.Write("\n  Full      time    : ").Write(MultTimeFull);

        if (solTime > 0)
            os.Write(" (").Write(100 * (MultTimeFull / solTime)).Write("% of solving time)");

        os.Write("\n            calls   : ").Write(MultFullCalls);
        os.Write(" (").Write(100 * (MultFullCalls / (0.01 + Iterations))).Write("% of iterations)");
        os.Write("\n  Colwise   time    : ").Write(MultTimeColwise);

        if (solTime > 0)
            os.Write(" (").Write(100 * (MultTimeColwise / solTime)).Write("% of solving time)");

        os.Write("\n            calls   : ").Write(MultColwiseCalls);
        os.Write(" (").Write(100 * (MultColwiseCalls / (0.01 + Iterations))).Write("% of iterations)");
        os.Write("\n  Unsetup   time    : ").Write(MultTimeUnsetup);

        if (solTime > 0)
            os.Write(" (").Write(100 * (MultTimeUnsetup / solTime)).Write("% of solving time)");

        os.Write("\n            calls   : ").Write(MultUnsetupCalls);
        os.Write(" (").Write(100 * (MultUnsetupCalls / (0.01 + Iterations))).Write("% of iterations)");
        os.Write("\n");

        os.Write("Rat. factorizations : ").Write(LuFactorizationsRational).Write("\n")
          .Write("  Rat. factor. time : ").Write(LuFactorizationTimeRational).Write("\n")
          .Write("  Rat. solve time   : ").Write(LuSolveTimeRational).Write("\n");

        os.Write("Rat. reconstructions: ").Write(RationalReconstructions).Write("\n")
          .Write("  Rat. rec. time    : ").Write(ReconstructionTime.Time()).Write("\n");

        os.Write("Degeneracy          : \n");
        os.Write("  Primal Pivots     : ").Write(DegenPivotsPrimal).Write("\n");
        os.Write("  Dual Pivots       : ").Write(DegenPivotsDual).Write("\n");
        os.Write("  Primal Candidates : ").Write(DegenPivotCandPrimal).Write("\n");
        os.Write("  Dual Candidates   : ").Write(DegenPivotCandDual).Write("\n");
        os.Write("  Average Primal    : ").Write(avgPrimalDegeneracy).Write("\n");
        os.Write("  Average Dual      : ").Write(avgDualDegeneracy).Write("\n");

        if (IterationsInit > 0)
        {
            os.Write("Algorithm Iterations: ").Write(CallsReducedProb).Write("\n");
            os.Write("  Total             : ").Write(IterationsInit + IterationsRedProb).Write("\n");
            os.Write("  Initial           : ").Write(IterationsInit).Write("\n");
            os.Write("  Reduced Problem   : ").Write(IterationsRedProb).Write("\n");
            os.Write("  Comp. Problem     : ").Write(IterationsCompProb).Write("\n");
            os.Write("Red. Problem Size   : \n");
            os.Write("  Rows              : ").Write(NumRedProbRows).Write("\n");
            os.Write("  Columns           : ").Write(NumRedProbCols).Write("\n");

            SPxOut.SetScientific(os, 16);
            SPxOut.SetFixed(os, 2);

            os.Write("Red. Problem Status : ").Write(RedProbStatus).Write("\n");
            os.Write("Comp. Problem Status: ").Write(CompProbStatus).Write("\n");

            SPxOut.SetScientific(os, 16);
            os.Write("Comp. Problem Obj.  : ").Write(FinalCompObj).Write("\n");
        }

        SPxOut.SetScientific(os);

        os.Write("Numerics            :\n");
        os.Write("  Condition Number  : ").Write(FinalBasisCondition).Write("\n");
    }
}
