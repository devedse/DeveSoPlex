// Port of soplex.hpp (SoPlex 9.0.0): parameters and statistics accessors.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Text;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    // ------------------------------------------------------------------------------------------------------------
    // Statistics
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>number of iterations since last call to solve</summary>
    public int NumIterations => _statistics.Iterations;

    /// <summary>number of iterative refinements</summary>
    public int NumRefinements => _statistics.Refinements;

    /// <summary>number of precision boosts since last call to solve</summary>
    public int NumPrecisionBoosts => _statistics.PrecBoosts;

    /// <summary>number of iterations in higher precision since last call to solve</summary>
    public int NumIterationsBoosted => _statistics.BoostedIterations;

    /// <summary>time spent in higher precision since last call to solve</summary>
    public double PrecisionBoostTime => _statistics.ExtendedPrecisionTime.Time();

    /// <summary>time spent in last call to solve</summary>
    public double SolveTime => _statistics.SolvingTime.Time();

    /// <summary>statistical information in form of a string</summary>
    public string StatisticString()
    {
        var sb = new StringBuilder();
        var s = OStream.ForString(sb);
        s.Write("Factorizations     : ").SetW(10).Write(_statistics.LuFactorizationsReal).Endl()
         .Write("  Time spent       : ").SetW(10).Fixed().SetPrecision(2).Write(_statistics.LuFactorizationTimeReal).Endl()
         .Write("Solves             : ").SetW(10).Write(_statistics.LuSolvesReal).Endl()
         .Write("  Time spent       : ").SetW(10).Write(_statistics.LuSolveTimeReal).Endl()
         .Write("Solution time      : ").SetW(10).Fixed().SetPrecision(2).Write(SolveTime).Endl()
         .Write("Iterations         : ").SetW(10).Write(NumIterations).Endl();
        return sb.ToString();
    }

    /// <summary>name of starter</summary>
    public string GetStarterName() => _starter != null ? _starter.GetName() : "none";

    /// <summary>name of simplifier</summary>
    public string GetSimplifierName() => _simplifier != null ? _simplifier.GetName() : "none";

    /// <summary>name of scaling method after simplifier</summary>
    public string GetScalerName() => _scaler != null ? _scaler.GetName() : "none";

    /// <summary>name of currently loaded pricer</summary>
    public string GetPricerName() => _solver.GetPricer()!.GetName();

    /// <summary>name of currently loaded ratiotester</summary>
    public string GetRatiotesterName() => _solver.RatioTester()!.GetName();

    // ------------------------------------------------------------------------------------------------------------
    // Parameters
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>returns boolean parameter value</summary>
    public bool GetBoolParam(BoolParam param)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.BoolParamCount);
        return _currentSettings._boolParamValues[(int)param];
    }

    /// <summary>returns integer parameter value</summary>
    public int GetIntParam(IntParam param)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.IntParamCount);
        return _currentSettings._intParamValues[(int)param];
    }

    /// <summary>returns real parameter value</summary>
    public double GetRealParam(RealParam param)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.RealParamCount);
        return _currentSettings._realParamValues[(int)param];
    }

    /// <summary>sets boolean parameter value; returns true on success</summary>
    public bool SetBoolParam(BoolParam param, bool value, bool init = true)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.BoolParamCount);
        Debug.Assert(init || IsConsistent());

        if (!init && value == GetBoolParam(param))
            return true;

        switch (param)
        {
            case BoolParam.Lifting:
            case BoolParam.EqTrans:
            case BoolParam.TestDualInf:
            case BoolParam.RatFac:
            case BoolParam.AcceptCycling:
            case BoolParam.RatRec:
            case BoolParam.PowerScaling:
            case BoolParam.RatFacJump:
                break;

            case BoolParam.RowBoundFlips:
                _ratiotesterBoundFlipping.UseBoundFlipsRow(value);
                break;

            case BoolParam.PersistentScaling:
                break;

            case BoolParam.FullPerturbation:
                _solver.UseFullPerturbation(value);
                break;

            case BoolParam.EnsureRay:
            case BoolParam.ForceBasic:
                break;

            // PaPILO is not available in this port
            case BoolParam.SimplifierSingletonCols:
            case BoolParam.SimplifierConstraintPropagation:
            case BoolParam.SimplifierParallelRowDetection:
            case BoolParam.SimplifierParallelColDetection:
            case BoolParam.SimplifierSingletonStuffing:
            case BoolParam.SimplifierDualFix:
            case BoolParam.SimplifierFixContinuous:
            case BoolParam.SimplifierDominatedCols:
                if (_currentSettings._boolParamValues[(int)param] != value)
                {
                    spxout.Info1("Changing Parameter " + SoPlexSettings.BoolParamInfo.Name[(int)param]
                                 + " is only possible if SoPlex is build with PaPILO\n");
                    return false;
                }

                break;

            case BoolParam.IterativeRefinement:
            case BoolParam.AdaptTolsToMultiprecision:
                break;

            case BoolParam.PrecisionBoosting:
                if (!Spx.HasMpfr && _currentSettings._boolParamValues[(int)param] != value)
                {
                    spxout.Info1("Changing Parameter precision_boosting is only possible if SoPlex is build with MPFR\n");
                    return false;
                }

                break;

            case BoolParam.BoostedWarmStart:
            case BoolParam.RecoveryMechanism:
                break;

            default:
                return false;
        }

        _currentSettings._boolParamValues[(int)param] = value;
        return true;
    }

    /// <summary>sets integer parameter value; returns true on success</summary>
    public bool SetIntParam(IntParam param, int value, bool init = true)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.IntParamCount);
        Debug.Assert(init || IsConsistent());

        if (!init && value == GetIntParam(param))
            return true;

        // check for a valid parameter value wrt bounds
        if (value < SoPlexSettings.IntParamInfo.Lower[(int)param] || value > SoPlexSettings.IntParamInfo.Upper[(int)param])
            return false;

        switch (param)
        {
            // objective sense
            case IntParam.ObjSense:
                if (value != SoPlexConst.ObjSenseMaximize && value != SoPlexConst.ObjSenseMinimize)
                    return false;

                _realLP.ChangeSense(value == SoPlexConst.ObjSenseMaximize ? SPxSense.Maximize : SPxSense.Minimize);

                _rationalLP?.ChangeSense(value == SoPlexConst.ObjSenseMaximize ? SPxSense.Maximize : SPxSense.Minimize);

                InvalidateSolution();
                break;

            // type of computational form, i.e., column or row representation
            case IntParam.Representation:
                if (value != SoPlexConst.RepresentationColumn && value != SoPlexConst.RepresentationRow
                    && value != SoPlexConst.RepresentationAuto)
                    return false;

                break;

            // type of algorithm, i.e., primal or dual: decide upon entering/leaving at solve time depending on
            // representation
            case IntParam.Algorithm:
                break;

            // type of LU update
            case IntParam.FactorUpdateType:
                if (value != SoPlexConst.FactorUpdateTypeEta && value != SoPlexConst.FactorUpdateTypeFt)
                    return false;

                _slufactor.SetUtype(value == SoPlexConst.FactorUpdateTypeEta ? SLUFactor<R>.UpdateType.Eta
                                                                             : SLUFactor<R>.UpdateType.ForestTomlin);
                break;

            // maximum number of updates before fresh factorization
            case IntParam.FactorUpdateMax:
                _solver.Basis.SetMaxUpdates(value == 0 ? RefactorInterval : value);
                break;

            // iteration limit, refinement limit, stalling refinement limit (-1 if unlimited)
            case IntParam.IterLimit:
            case IntParam.RefLimit:
            case IntParam.StallRefLimit:
                break;

            // display frequency
            case IntParam.DisplayFreq:
                _solver.SetDisplayFreq(value);
                break;

            // verbosity level
            case IntParam.Verbosity:
                switch (value)
                {
                    case 0:
                        spxout.SetVerbosity(SPxOut.Verbosity.Error);
                        break;
                    case 1:
                        spxout.SetVerbosity(SPxOut.Verbosity.Warning);
                        break;
                    case 2:
                        spxout.SetVerbosity(SPxOut.Verbosity.Debug);
                        break;
                    case 3:
                        spxout.SetVerbosity(SPxOut.Verbosity.Info1);
                        break;
                    case 4:
                        spxout.SetVerbosity(SPxOut.Verbosity.Info2);
                        break;
                    case 5:
                        spxout.SetVerbosity(SPxOut.Verbosity.Info3);
                        break;
                }

                break;

            // type of simplifier
            case IntParam.Simplifier:
                switch (value)
                {
                    case SoPlexConst.SimplifierOff:
                        _simplifier = null;
                        _boostedSimplifier = null;
                        break;

                    case SoPlexConst.SimplifierInternal:
                    case SoPlexConst.SimplifierAuto:
                        _simplifier = _simplifierMainSM;
                        _boostedSimplifier = _boostedSimplifierMainSM;
                        break;

                    case SoPlexConst.SimplifierPapilo:
                        // SoPlex without PaPILO: use the internal simplifier, but reject the value
                        _simplifier = _simplifierMainSM;
                        _boostedSimplifier = _boostedSimplifierMainSM;
                        return false;

                    default:
                        return false;
                }

                _simplifier?.SetTolerances(_tolerances);
                _boostedSimplifier?.SetTolerances(_tolerances);
                break;

            // type of scaler
            case IntParam.Scaler:
                switch (value)
                {
                    case SoPlexConst.ScalerOff:
                        _scaler = null;
                        _boostedScaler = null;
                        break;
                    case SoPlexConst.ScalerUniequi:
                        _scaler = _scalerUniequi;
                        _boostedScaler = _boostedScalerUniequi;
                        break;
                    case SoPlexConst.ScalerBiequi:
                        _scaler = _scalerBiequi;
                        _boostedScaler = _boostedScalerBiequi;
                        break;
                    case SoPlexConst.ScalerGeo1:
                        _scaler = _scalerGeo1;
                        _boostedScaler = _boostedScalerGeo1;
                        break;
                    case SoPlexConst.ScalerGeo8:
                        _scaler = _scalerGeo8;
                        _boostedScaler = _boostedScalerGeo8;
                        break;
                    case SoPlexConst.ScalerLeastsq:
                        _scaler = _scalerLeastsq;
                        _boostedScaler = _boostedScalerLeastsq;
                        break;
                    case SoPlexConst.ScalerGeoequi:
                        _scaler = _scalerGeoequi;
                        _boostedScaler = _boostedScalerGeoequi;
                        break;
                    default:
                        return false;
                }

                _scaler?.SetTolerances(_tolerances);
                _boostedScaler?.SetTolerances(_tolerances);
                break;

            // type of starter used to create crash basis
            case IntParam.Starter:
                switch (value)
                {
                    case SoPlexConst.StarterOff:
                        _starter = null;
                        break;
                    case SoPlexConst.StarterWeight:
                        _starter = _starterWeight;
                        break;
                    case SoPlexConst.StarterSum:
                        _starter = _starterSum;
                        break;
                    case SoPlexConst.StarterVector:
                        _starter = _starterVector;
                        break;
                    default:
                        return false;
                }

                _starter?.SetTolerances(_tolerances);
                _solver.SetStarter(_starter, false);
                break;

            // type of pricer
            case IntParam.Pricer:
                switch (value)
                {
                    case SoPlexConst.PricerAuto:
                        _solver.SetPricer(_pricerAuto);
                        _boostedSolver.SetPricer(_boostedPricerAuto);
                        break;
                    case SoPlexConst.PricerDantzig:
                        _solver.SetPricer(_pricerDantzig);
                        _boostedSolver.SetPricer(_boostedPricerDantzig);
                        break;
                    case SoPlexConst.PricerParmult:
                        _solver.SetPricer(_pricerParMult);
                        _boostedSolver.SetPricer(_boostedPricerParMult);
                        break;
                    case SoPlexConst.PricerDevex:
                        _solver.SetPricer(_pricerDevex);
                        _boostedSolver.SetPricer(_boostedPricerDevex);
                        break;
                    case SoPlexConst.PricerQuicksteep:
                        _solver.SetPricer(_pricerQuickSteep);
                        _boostedSolver.SetPricer(_boostedPricerQuickSteep);
                        break;
                    case SoPlexConst.PricerSteep:
                        _solver.SetPricer(_pricerSteep);
                        _boostedSolver.SetPricer(_boostedPricerSteep);
                        break;
                    default:
                        return false;
                }

                break;

            // mode for synchronizing real and rational LP
            case IntParam.SyncMode:
                switch (value)
                {
                    case SoPlexConst.SyncModeOnlyReal:
                        _rationalLP = null;
                        break;

                    case SoPlexConst.SyncModeAuto:
                        if (GetIntParam(param) == SoPlexConst.SyncModeOnlyReal)
                            SyncLPRationalInternal();

                        break;

                    case SoPlexConst.SyncModeManual:
                        EnsureRationalLP();
                        _rationalLP!.ChangeSense(_realLP.SpxSense() == SPxSense.Minimize ? SPxSense.Minimize : SPxSense.Maximize);
                        break;

                    default:
                        return false;
                }

                break;

            // mode for reading LP files; nothing to do but change the value if valid
            case IntParam.ReadMode:
                switch (value)
                {
                    case SoPlexConst.ReadModeReal:
                    case SoPlexConst.ReadModeRational:
                        break;
                    default:
                        return false;
                }

                break;

            // mode for iterative refinement strategy; nothing to do but change the value if valid
            case IntParam.SolveMode:
                switch (value)
                {
                    case SoPlexConst.SolveModeReal:
                    case SoPlexConst.SolveModeAuto:
                    case SoPlexConst.SolveModeRational:
                        break;
                    default:
                        return false;
                }

                break;

            // mode for a posteriori feasibility checks; nothing to do but change the value if valid
            case IntParam.CheckMode:
                switch (value)
                {
                    case SoPlexConst.CheckModeReal:
                    case SoPlexConst.CheckModeAuto:
                    case SoPlexConst.CheckModeRational:
                        break;
                    default:
                        return false;
                }

                break;

            // type of ratio test
            case IntParam.RatioTester:
                switch (value)
                {
                    case SoPlexConst.RatiotesterTextbook:
                        _solver.SetTester(_ratiotesterTextbook);
                        _boostedSolver.SetTester(_boostedRatiotesterTextbook);
                        break;
                    case SoPlexConst.RatiotesterHarris:
                        _solver.SetTester(_ratiotesterHarris);
                        _boostedSolver.SetTester(_boostedRatiotesterHarris);
                        break;
                    case SoPlexConst.RatiotesterFast:
                        _solver.SetTester(_ratiotesterFast);
                        _boostedSolver.SetTester(_boostedRatiotesterFast);
                        break;
                    case SoPlexConst.RatiotesterBoundFlipping:
                        _solver.SetTester(_ratiotesterBoundFlipping);
                        _boostedSolver.SetTester(_boostedRatiotesterBoundFlipping);
                        break;
                    default:
                        return false;
                }

                break;

            // type of timer
            case IntParam.Timer:
                switch (value)
                {
                    case SoPlexConst.TimerOff:
                        _solver.SetTiming(Timer.TimerType.Off);
                        break;
                    case SoPlexConst.TimerCpu:
                        _solver.SetTiming(Timer.TimerType.UserTime);
                        break;
                    case SoPlexConst.TimerWallclock:
                        _solver.SetTiming(Timer.TimerType.WallclockTime);
                        break;
                    default:
                        return false;
                }

                break;

            // mode of hyper pricing
            case IntParam.HyperPricing:
                switch (value)
                {
                    case SoPlexConst.HyperPricingOff:
                    case SoPlexConst.HyperPricingAuto:
                    case SoPlexConst.HyperPricingOn:
                        break;
                    default:
                        return false;
                }

                break;

            // minimum number of stalling refinements since last pivot to trigger rational factorization
            case IntParam.RatFacMinStalls:
                break;

            // maximum number of conjugate gradient iterations in least square scaling
            case IntParam.LeastSqMaxRounds:
                _scaler?.SetIntParam(value);
                break;

            // mode of solution polishing
            case IntParam.SolutionPolishing:
                switch (value)
                {
                    case SoPlexConst.PolishingOff:
                        _solver.SetSolutionPolishing(SolutionPolish.Off);
                        break;
                    case SoPlexConst.PolishingIntegrality:
                        _solver.SetSolutionPolishing(SolutionPolish.Integrality);
                        break;
                    case SoPlexConst.PolishingFractionality:
                        _solver.SetSolutionPolishing(SolutionPolish.Fractionality);
                        break;
                    default:
                        return false;
                }

                break;

            // printing of condition n
            case IntParam.PrintBasisMetric:
                _solver.SetMetricInformation(value);
                break;

            case IntParam.StatTimer:
                SetTimings((Timer.TimerType)value);
                break;

            // maximum number of digits for the multiprecision type
            case IntParam.MultiprecisionLimit:
                break;

            case IntParam.StoreBasisSimplexFreq:
                // attributes in solvers need to be updated
                _solver.SetStoreBasisFreqForBoosting(value);
                _boostedSolver.SetStoreBasisFreqForBoosting(value);
                break;

            default:
                return false;
        }

        _currentSettings._intParamValues[(int)param] = value;
        return true;
    }

    /// <summary>sets real parameter value; returns true on success</summary>
    public bool SetRealParam(RealParam param, double value, bool init = true)
    {
        Debug.Assert((int)param >= 0 && (int)param < SoPlexSettings.RealParamCount);
        Debug.Assert(init || IsConsistent());

        if (!init && value == GetRealParam(param))
            return true;

        if (value < SoPlexSettings.RealParamInfo.Lower[(int)param] || value > SoPlexSettings.RealParamInfo.Upper[(int)param])
            return false;

        // required to set a different feastol or opttol
        double tmpValue = value;

        switch (param)
        {
            // primal feasibility tolerance; passed to the floating point solver only when calling solve()
            case RealParam.FeasTol:
                _rationalFeastol = new Rational(value);
                _tolerances.Feastol = value;
                break;

            // dual feasibility tolerance; passed to the floating point solver only when calling solve()
            case RealParam.OptTol:
                _rationalOpttol = new Rational(value);
                _tolerances.Opttol = value;
                break;

            // general zero tolerance
            case RealParam.EpsilonZero:
                _tolerances.Epsilon = value;
                break;

            // zero tolerance used in factorization
            case RealParam.EpsilonFactorization:
                _tolerances.EpsilonFactorization = value;
                break;

            // zero tolerance used in update of the factorization
            case RealParam.EpsilonUpdate:
                _tolerances.EpsilonUpdate = value;
                break;

            // pivot zero tolerance used in factorization (declare numerical singularity for small LU pivots)
            case RealParam.EpsilonPivot:
                _tolerances.EpsilonPivot = value;
                break;

            // infinity threshold
            case RealParam.Infty:
                _rationalPosInfty = new Rational(value);
                _rationalNegInfty = -_rationalPosInfty;

                if (GetIntParam(IntParam.SyncMode) != SoPlexConst.SyncModeOnlyReal)
                    RecomputeRangeTypesRational();

                break;

            // time limit in seconds (INFTY if unlimited)
            case RealParam.TimeLimit:
                break;

            // lower/upper limit on objective value is set in solveReal()
            case RealParam.ObjLimitLower:
            case RealParam.ObjLimitUpper:
                _solver.ToggleTerminationValue(true);
                break;

            // working tolerance for feasibility in floating-point solver
            case RealParam.FpFeasTol:
                _tolerances.FloatingPointFeastol = value;
                break;

            // working tolerance for optimality in floating-point solver
            case RealParam.FpOptTol:
                _tolerances.FloatingPointOpttol = value;
                break;

            // maximum increase of scaling factors between refinements
            case RealParam.MaxScaleIncr:
                _rationalMaxscaleincr = new Rational(value);
                break;

            case RealParam.LiftMinVal:
            case RealParam.LiftMaxVal:
            case RealParam.SparsityThreshold:
            case RealParam.RepresentationSwitch:
            case RealParam.RatRecFreq:
            case RealParam.MinRed:
            case RealParam.RefacBasisNnz:
            case RealParam.RefacUpdateFill:
            case RealParam.RefacMemFactor:
                break;

            // accuracy of conjugate gradient method in least squares scaling (higher value leads to more iterations)
            case RealParam.LeastSqAcrcy:
                _scaler?.SetRealParam(Num<R>.From(value));
                break;

            // objective offset
            case RealParam.ObjOffset:
                _realLP.ChangeObjOffset(Num<R>.From(value));
                _rationalLP?.ChangeObjOffset(new Rational(value));
                break;

            case RealParam.MinMarkowitz:
                _slufactor.SetMarkowitz(Num<R>.From(value));
                break;

            case RealParam.SimplifierModifyRowFac:
                if (_currentSettings._realParamValues[(int)param] != value)
                {
                    spxout.Info1("Setting Parameter simplifier_modifyrowfac is only possible if SoPlex is build with PaPILO\n");
                    return false;
                }

                break;

            // factor by which the precision of the floating-point solver is multiplied
            case RealParam.PrecisionBoostingFactor:
                break;

            default:
                return false;
        }

        _currentSettings._realParamValues[(int)param] = tmpValue;
        return true;
    }

    /// <summary>sets parameter settings; returns true on success</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool SetSettings(SoPlexSettings newSettings, bool init = true)
    {
        Debug.Assert(init || IsConsistent());

        bool success = true;

        if (!ReferenceEquals(newSettings, _currentSettings))
            _currentSettings.Assign(newSettings);

        for (int i = 0; i < SoPlexSettings.BoolParamCount; i++)
            success &= SetBoolParam((BoolParam)i, _currentSettings._boolParamValues[i], init);

        for (int i = 0; i < SoPlexSettings.IntParamCount; i++)
            success &= SetIntParam((IntParam)i, _currentSettings._intParamValues[i], init);

        for (int i = 0; i < SoPlexSettings.RealParamCount; i++)
            success &= SetRealParam((RealParam)i, _currentSettings._realParamValues[i], init);

        Debug.Assert(IsConsistent());

        return success;
    }

    /// <summary>resets default parameter settings</summary>
    public void ResetSettings(bool quiet = false, bool init = true)
    {
        for (int i = 0; i < SoPlexSettings.BoolParamCount; i++)
            SetBoolParam((BoolParam)i, SoPlexSettings.BoolParamInfo.DefaultValue[i], init);

        for (int i = 0; i < SoPlexSettings.IntParamCount; i++)
            SetIntParam((IntParam)i, SoPlexSettings.IntParamInfo.DefaultValue[i], init);

        for (int i = 0; i < SoPlexSettings.RealParamCount; i++)
            SetRealParam((RealParam)i, SoPlexSettings.RealParamInfo.DefaultValue[i], init);
    }

    /// <summary>print non-default parameter values</summary>
    public void PrintUserSettings()
    {
        bool printedValue = false;
        OStream os = spxout.GetCurrentStream();

        SPxOut.SetFixed(os);

        for (int i = 0; i < SoPlexSettings.BoolParamCount; i++)
        {
            if (_currentSettings._boolParamValues[i] == SoPlexSettings.BoolParamInfo.DefaultValue[i])
                continue;

            os.Write("bool:").Write(SoPlexSettings.BoolParamInfo.Name[i]).Write(" = ")
              .Write(_currentSettings._boolParamValues[i] ? "true\n" : "false\n");
            printedValue = true;
        }

        for (int i = 0; i < SoPlexSettings.IntParamCount; i++)
        {
            if (_currentSettings._intParamValues[i] == SoPlexSettings.IntParamInfo.DefaultValue[i])
                continue;

            os.Write("int:").Write(SoPlexSettings.IntParamInfo.Name[i]).Write(" = ")
              .Write(_currentSettings._intParamValues[i]).Write("\n");
            printedValue = true;
        }

        SPxOut.SetScientific(os);

        for (int i = 0; i < SoPlexSettings.RealParamCount; i++)
        {
            if (_currentSettings._realParamValues[i] == SoPlexSettings.RealParamInfo.DefaultValue[i])
                continue;

            os.Write("real:").Write(SoPlexSettings.RealParamInfo.Name[i]).Write(" = ")
              .Write(_currentSettings._realParamValues[i]).Write("\n");
            printedValue = true;
        }

        if (_solver.Random.Seed != SoPlexConst.DefaultRandomSeed)
        {
            os.Write("uint:random_seed = ").Write(_solver.Random.Seed).Write("\n");
            printedValue = true;
        }

        if (printedValue)
            os.Endl();
    }

    /// <summary>set the random seed of the solver instance</summary>
    public void SetRandomSeed(uint seed) => _solver.Random.SetSeed(seed);

    /// <summary>returns the current random seed of the solver instance</summary>
    public uint RandomSeed => _solver.Random.Seed;
}
