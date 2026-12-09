// Port of the precision boosting parts of soplex.h / soplex.hpp / solverational.hpp (SoPlex 9.0.0, SOPLEX_HAS_MPFR):
// when the double precision floating-point solver fails during exact solving, SoPlex switches to a second simplex
// solver working in multiple precision (C++: boost::multiprecision over MPFR, here BigFloat) and increases the
// precision until iterative refinement succeeds.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    // -------------------------------------------------------------------------------------------------------------
    // boosted solver (C++ BP = BoostedReal)
    // -------------------------------------------------------------------------------------------------------------

    /// <summary>boosted solver object</summary>
    private readonly SPxSolverBase<BigFloat> _boostedSolver = new();

    /// <summary>initial number of digits for multiprecision</summary>
    private const int InitialPrecision = 50;

    /// <summary>true if BigFloat.DefaultPrecision would exceed the maximum authorized number of digits</summary>
    private bool _boostingLimitReached;

    /// <summary>number of previous stalling precision boosts</summary>
    private int _lastStallPrecBoosts;

    /// <summary>false if the current basis has already been factorized (no new iterations have been done)</summary>
    private bool _factorSolNewBasisPrecBoost;

    /// <summary>the iteration during or after which rational reconstruction can be performed</summary>
    private int _nextRatrecPrecBoost;

    /// <summary>number of iterations before a given precision boost (used to detect stalling)</summary>
    private int _prevIterations;

    // ratios for computing the tolerances for precision boosting: the proportion of precision used by the tolerance,
    // e.g. ratio = 0.65, precision = 100 digits, new tol = 10^(0.65*100)
    private const double TolPrecisionRatio = 0.65;
    private const double EpsZeroPrecisionRatio = 1.0;
    private const double EpsFactorPrecisionRatio = 1.25;
    private const double EpsUpdatePrecisionRatio = 1.0;
    private const double EpsPivotPrecisionRatio = 0.625;

    private readonly SLUFactor<BigFloat> _boostedSlufactor = new();

    private readonly SPxAutoPR<BigFloat> _boostedPricerAuto = new();
    private readonly SPxDantzigPR<BigFloat> _boostedPricerDantzig = new();
    private readonly SPxParMultPR<BigFloat> _boostedPricerParMult = new();
    private readonly SPxDevexPR<BigFloat> _boostedPricerDevex = new();
    private readonly SPxSteepPR<BigFloat> _boostedPricerQuickSteep = new();
    private readonly SPxSteepExPR<BigFloat> _boostedPricerSteep = new();

    private readonly SPxDefaultRT<BigFloat> _boostedRatiotesterTextbook = new();
    private readonly SPxHarrisRT<BigFloat> _boostedRatiotesterHarris = new();
    private readonly SPxFastRT<BigFloat> _boostedRatiotesterFast = new();
    private readonly SPxBoundFlippingRT<BigFloat> _boostedRatiotesterBoundFlipping = new();

    private SPxScaler<BigFloat>? _boostedScaler;
    private SPxSimplifier<BigFloat>? _boostedSimplifier;

    private readonly SPxEquiliSC<BigFloat> _boostedScalerUniequi = new(false);
    private readonly SPxEquiliSC<BigFloat> _boostedScalerBiequi = new(true);
    private readonly SPxGeometSC<BigFloat> _boostedScalerGeo1 = new(false, 1);
    private readonly SPxGeometSC<BigFloat> _boostedScalerGeo8 = new(false, 8);
    private readonly SPxGeometSC<BigFloat> _boostedScalerGeoequi = new(true);
    private readonly SPxLeastSqSC<BigFloat> _boostedScalerLeastsq = new();

    private readonly SPxMainSM<BigFloat> _boostedSimplifierMainSM = new();

    // basis status arrays for the boosted solver: copy _basisStatusRows(Cols) here before calling
    // _boostedSolver.SetBasis, and back after _boostedSolver.GetBasis
    private readonly DataArray<VarStatus> _tmpBasisStatusRows = new();
    private readonly DataArray<VarStatus> _tmpBasisStatusCols = new();

    /// <summary>part of the constructor concerning the boosted solver (SOPLEX_HAS_MPFR blocks of C++ SoPlexBase())</summary>
    private void InitBoostedSolverTolerances()
    {
        _boostedSolver.SetTolerances(_tolerances);

        _boostedScalerUniequi.SetTolerances(_tolerances);
        _boostedScalerBiequi.SetTolerances(_tolerances);
        _boostedScalerGeo1.SetTolerances(_tolerances);
        _boostedScalerGeo8.SetTolerances(_tolerances);
        _boostedScalerGeoequi.SetTolerances(_tolerances);
        _boostedScalerLeastsq.SetTolerances(_tolerances);

        _boostedRatiotesterBoundFlipping.SetTolerances(_tolerances);
        _boostedRatiotesterFast.SetTolerances(_tolerances);
        _boostedRatiotesterHarris.SetTolerances(_tolerances);
        _boostedRatiotesterTextbook.SetTolerances(_tolerances);

        _boostedSlufactor.SetTolerances(_tolerances);
    }

    private void InitBoostedSolver()
    {
        // set initial precision
        BigFloat.DefaultPrecision = InitialPrecision;

        _boostedSolver.SetOutstream(spxout);
        _boostedScalerUniequi.SetOutstream(spxout);
        _boostedScalerBiequi.SetOutstream(spxout);
        _boostedScalerGeo1.SetOutstream(spxout);
        _boostedScalerGeo8.SetOutstream(spxout);
        _boostedScalerGeoequi.SetOutstream(spxout);
        _boostedScalerLeastsq.SetOutstream(spxout);

        _boostedSolver.SetBasisSolver(_boostedSlufactor);

        _lastStallPrecBoosts = 0;
        _factorSolNewBasisPrecBoost = true;
        _nextRatrecPrecBoost = 0;
        _prevIterations = 0;
        _switchedToBoosted = false;
        _certificateMode = 0;
        _hasOldBasis = false;
        _hasOldFeasBasis = false;
        _hasOldUnbdBasis = false;
        _boostingLimitReached = false;
    }

    /// <summary>checks consistency of the boosted solve</summary>
    private bool IsBoostedConsistent()
    {
        Debug.Assert(_rationalLP != null || GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeOnlyReal);
        Debug.Assert(!_hasBasis || _basisStatusRows.Size == NumRows);
        Debug.Assert(!_hasBasis || _basisStatusCols.Size == NumCols);
        Debug.Assert(_rationalLP == null || _colTypes.Size == NumColsRational());
        Debug.Assert(_rationalLP == null || _rowTypes.Size == NumRowsRational());
        return true;
    }

    // -------------------------------------------------------------------------------------------------------------
    // precision control
    // -------------------------------------------------------------------------------------------------------------

    /// <summary>disable initial precision solver and switch to boosted solver</summary>
    private void SwitchToBoosted()
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));

        if (!_switchedToBoosted)
        {
            spxout.Info1("Numerical troubles with initial precision solver. Disabling it and switching to multiprecision.\n");

            // switch timer
            _statistics.InitialPrecisionTime.Stop();
            _statistics.ExtendedPrecisionTime.Start();

            _switchedToBoosted = true;
            _hasBasis = _boostedSolver.Basis.Status > SPxBasisStatus.NoProblem;

            // invalidate rational basis factorization
            _rationalLUSolver.Clear();
        }
        else
        {
            spxout.Info1("Numerical troubles with multiprecision solver. Increase precision.\n");
        }
    }

    /// <summary>setup boosted solver before launching iteration</summary>
    private void SetupBoostedSolver()
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));

        _statistics.BoostingStepTime.Start();

        // load the data from the rational LP
        _boostedSolver.LoadLP(SPxLPBase<BigFloat>.From(_rationalLP!), false);

        // if no warm-start, load available advanced basis
        if (!IsBoostedStartingFromSlack())
            LoadBasisFromOldBasis(true);

        _hasBasis = _boostedSolver.Basis.Status > SPxBasisStatus.NoProblem;

        if (_hasBasis)
        {
            _tmpBasisStatusRows.ReSize(_boostedSolver.NRows);
            _tmpBasisStatusCols.ReSize(_boostedSolver.NCols);

            _boostedSolver.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(), _tmpBasisStatusRows.Size,
                _tmpBasisStatusCols.Size);
            ConvertVarStatus(_tmpBasisStatusRows, _basisStatusRows);
            ConvertVarStatus(_tmpBasisStatusCols, _basisStatusCols);
        }

        _statistics.BoostingStepTime.Stop();
    }

    /// <summary>increase the multiprecision, return false if maximum precision is reached, true otherwise</summary>
    private bool BoostPrecision()
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));
        Debug.Assert(_switchedToBoosted);

        _statistics.BoostingStepTime.Start();

        _statistics.PrecBoosts++;
        // remember the number of iterations for the next comparison
        _prevIterations = _statistics.Iterations;

        // leave out quad precision and immediately go to 167 bits: floor(log10(2^192)) = 57 digits
        if (_statistics.PrecBoosts == 1)
        {
            int nbDigitsSecondBoost = (int)Math.Floor(192 * Math.Log10(2.0));

            if (GetIntParam(IntParam.MultiprecisionLimit) >= nbDigitsSecondBoost)
            {
                BigFloat.DefaultPrecision = nbDigitsSecondBoost;
            }
            else
            {
                spxout.Info1("Maximum number of digits for the multiprecision type reached.\n"
                             + "To increase this limit, modify the parameter multiprecision_limit.\n"
                             + "Giving up.\n");
                _boostingLimitReached = true;
            }
        }
        else if (_statistics.PrecBoosts >= 2)
        {
            // general case: increase the number of decimal digits by the boosting factor
            int newNbDigits = (int)Math.Floor(BigFloat.DefaultPrecision * GetRealParam(RealParam.PrecisionBoostingFactor));

            if (GetIntParam(IntParam.MultiprecisionLimit) >= newNbDigits)
            {
                BigFloat.DefaultPrecision = newNbDigits;
            }
            else
            {
                spxout.Info1("Maximum number of digits for the multiprecision type reached.\n"
                             + "To increase this limit, modify the parameter multiprecision_limit.\n"
                             + "Giving up.\n");
                _boostingLimitReached = true;
            }
        }

        _statistics.BoostingStepTime.Stop();
        return !_boostingLimitReached;
    }

    /// <summary>reset the boosted precision to the initial precision</summary>
    private void ResetBoostedPrecision()
    {
        _statistics.PrecBoosts = 0;
        BigFloat.DefaultPrecision = InitialPrecision;
    }

    /// <summary>setup recovery mechanism using multiprecision, return false if maximum precision reached, true
    /// otherwise</summary>
    private bool SetupBoostedSolverAfterRecovery()
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));

        SwitchToBoosted();

        if (!BoostPrecision())
            return false;

        return true;
    }

    /// <summary>return true if slack basis has to be loaded for boosted solver</summary>
    private bool IsBoostedStartingFromSlack(bool initialSolve = true)
        => !GetBoolParam(BoolParam.BoostedWarmStart) && initialSolve;

    /// <summary>converts basis status arrays between the solvers (the C++ VarStatus types of SPxSolverBase&lt;R&gt; and
    /// SPxSolverBase&lt;BP&gt; are distinct; here they share one enum)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void ConvertVarStatus(DataArray<VarStatus> source, DataArray<VarStatus> copy)
    {
        copy.ReSize(source.Size);

        for (int i = 0; i < source.Size; i++)
            copy[i] = source[i];
    }

    /// <summary>store last basis met in boosted solver for a potential iteration with increased precision</summary>
    private void StoreBasisAsOldBasisBoosted(DataArray<VarStatus> rows, DataArray<VarStatus> cols)
    {
        if (InStandardMode())
        {
            spxout.Info1("Store basis as old basis (from boosted solver)\n");
            ConvertVarStatus(rows, _oldBasisStatusRows);
            ConvertVarStatus(cols, _oldBasisStatusCols);
            _hasOldBasis = true;
        }
        else if (InFeasMode())
        {
            spxout.Info1("Store basis as old basis (from boosted solver - testing feasibility)\n");
            ConvertVarStatus(rows, _oldFeasBasisStatusRows);
            ConvertVarStatus(cols, _oldFeasBasisStatusCols);
            _hasOldFeasBasis = true;
        }
        else if (InUnbdMode())
        {
            spxout.Info1("Store basis as old basis (from boosted solver - testing unboundedness)\n");
            ConvertVarStatus(rows, _oldUnbdBasisStatusRows);
            ConvertVarStatus(cols, _oldUnbdBasisStatusCols);
            _hasOldUnbdBasis = true;
        }
    }

    /// <summary>load last basis into the solver (boosted: the boosted solver) if there is one available, else return
    /// false</summary>
    private bool LoadBasisFromOldBasis(bool boosted)
    {
        if (!boosted)
            return LoadBasisFromOldBasis();

        if (InStandardMode() && _hasOldBasis)
        {
            spxout.Info1("Load basis from old basis (in boosted solver)\n");
            ConvertVarStatus(_oldBasisStatusRows, _tmpBasisStatusRows);
            ConvertVarStatus(_oldBasisStatusCols, _tmpBasisStatusCols);
            _boostedSolver.SetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
        }
        else if (InFeasMode() && _hasOldFeasBasis)
        {
            spxout.Info1("Load basis from old basis (in boosted solver - testing feasibility)\n");
            ConvertVarStatus(_oldFeasBasisStatusRows, _tmpBasisStatusRows);
            ConvertVarStatus(_oldFeasBasisStatusCols, _tmpBasisStatusCols);
            _boostedSolver.SetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
        }
        else if (InUnbdMode() && _hasOldUnbdBasis)
        {
            spxout.Info1("Load basis from old basis (in boosted solver - testing unboundedness)\n");
            ConvertVarStatus(_oldUnbdBasisStatusRows, _tmpBasisStatusRows);
            ConvertVarStatus(_oldUnbdBasisStatusCols, _tmpBasisStatusCols);
            _boostedSolver.SetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
        }
        else
        {
            spxout.Info1("No old basis available\n");
            return false;
        }

        return true;
    }

    /// <summary>update statistics for precision boosting</summary>
    private void UpdateBoostingStatistics()
    {
        if (_statistics.Iterations <= _prevIterations)
        {
            _lastStallPrecBoosts++;
            _statistics.StallPrecBoosts++;
        }
        else
        {
            _factorSolNewBasisPrecBoost = true;
            _lastStallPrecBoosts = 0;
            _statistics.PivotPrecBoosts = _statistics.PrecBoosts;
        }

        if (InFeasMode())
            _statistics.FeasPrecBoosts++;
        else if (InUnbdMode())
            _statistics.UnbdPrecBoosts++;
    }

    /// <summary>sets the tolerances for the current boosted precision (part of the C++ boosted solve functions):
    /// epsilons and floating-point tolerances are powers of ten proportional to the number of digits</summary>
    private void SetBoostedTolerances()
    {
        int digits = BigFloat.DefaultPrecision;
        double tolerance = BigFloat.Pow10(-(int)(digits * TolPrecisionRatio)).ToDouble();
        double epsilonZero = BigFloat.Pow10(-(int)(digits * EpsZeroPrecisionRatio)).ToDouble();
        double epsilonFactor = BigFloat.Pow10(-(int)(digits * EpsFactorPrecisionRatio)).ToDouble();
        double epsilonUpdate = BigFloat.Pow10(-(int)(digits * EpsUpdatePrecisionRatio)).ToDouble();
        double epsilonPivot = BigFloat.Pow10(-(int)(digits * EpsPivotPrecisionRatio)).ToDouble();

        _tolerances.Epsilon = epsilonZero;
        _tolerances.EpsilonFactorization = epsilonFactor;
        _tolerances.EpsilonUpdate = epsilonUpdate;
        _tolerances.EpsilonPivot = epsilonPivot;

        // set tolerances of the boosted solver
        if (GetBoolParam(BoolParam.AdaptTolsToMultiprecision))
        {
            _tolerances.FloatingPointFeastol = tolerance;
            _tolerances.FloatingPointOpttol = tolerance;
        }
    }

    // -------------------------------------------------------------------------------------------------------------
    // boosted solves
    // -------------------------------------------------------------------------------------------------------------

    /// <summary>solves current problem with the double precision solver without iterative refinement (used with
    /// precision boosting when iterative_refinement is off: the double precision solver is only used once)</summary>
    private void SolveRealForRationalStable(SolBase<Rational> sol, ref bool primalFeasible, ref bool dualFeasible,
        ref bool infeasible, ref bool unbounded, ref bool stoppedTime, ref bool stoppedIter, ref bool error)
    {
        Debug.Assert(!GetBoolParam(BoolParam.IterativeRefinement));

        // start rational solving timing
        _statistics.RationalTime.Start();

        primalFeasible = false;
        dualFeasible = false;
        infeasible = false;
        unbounded = false;
        stoppedTime = false;
        stoppedIter = false;
        error = false;

        // declare vectors and variables
        SPxSolverStatus result;

        _modLower.ReDim(NumColsRational(), false);
        _modUpper.ReDim(NumColsRational(), false);
        _modLhs.ReDim(NumRowsRational(), false);
        _modRhs.ReDim(NumRowsRational(), false);
        _modObj.ReDim(NumColsRational(), false);

        var primalReal = new VectorBase<R>(NumColsRational());
        var dualReal = new VectorBase<R>(NumRowsRational());

        Rational boundsViolation;
        Rational sideViolation;
        Rational redCostViolation;
        Rational dualViolation;

        // solve original LP
        spxout.Info1("Initial floating-point solve . . .\n");

        if (_hasBasis)
        {
            Debug.Assert(_basisStatusRows.Size == NumRowsRational());
            Debug.Assert(_basisStatusCols.Size == NumColsRational());
            _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
            _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;
        }

        for (int r = NumRowsRational() - 1; r >= 0; r--)
            Debug.Assert(_solver.MaxRowObj(r) == R.Zero);

        _statistics.RationalTime.Stop();

        // if boosted solver is available, double precision solver is only used once; otherwise use the expensive
        // pipeline from SolveRealStable
        result = SolveRealForRational(false, primalReal, dualReal, _basisStatusRows, _basisStatusCols);

        // evaluate result
        if (EvaluateResult(_solver, result, false, sol, dualReal, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error))
            return;

        _statistics.RationalTime.Start();

        int dualSize = 0;

        // stores floating-point solution of original LP as current rational solution; ensure that solution vectors
        // have right dimension; ensure that solution is aligned with basis
        StoreRealSolutionAsRational(sol, primalReal, dualReal, ref dualSize);

        // control progress
        Rational maxViolation;
        Rational errorCorrectionFactor = new(1.1);
        Rational errorCorrection = new(2);

        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;

        int minIRRoundsRemaining = 0;

        do
        {
            // decrement minIRRoundsRemaining counter
            minIRRoundsRemaining--;

            // compute primal violations
            ComputeBoundsViolation(sol, out boundsViolation);
            ComputeSidesViolation(sol, out sideViolation);

            // compute dual violations
            ComputeReducedCostViolation(sol, out redCostViolation, maximizing);
            ComputeDualViolation(sol, out dualViolation, maximizing);

            _modObj.Assign(sol._redCost);

            // output violations; the reduced cost violations for artificially introduced slack columns are actually
            // violations of the dual multipliers
            spxout.Info1("Max. bound violation = " + boundsViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(boundsViolation) + "\n"
                         + "Max. row violation = " + sideViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(sideViolation) + "\n"
                         + "Max. reduced cost violation = " + redCostViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(redCostViolation) + "\n"
                         + "Max. dual violation = " + dualViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(dualViolation) + "\n");

            // terminate if tolerances are satisfied
            primalFeasible = boundsViolation <= _rationalFeastol && sideViolation <= _rationalFeastol;
            dualFeasible = redCostViolation <= _rationalOpttol && dualViolation <= _rationalOpttol;

            if (primalFeasible && dualFeasible)
            {
                spxout.Info1("Tolerances reached.\n");
                return;
            }

            // terminate if some limit is reached
            if (IsSolveStopped(out stoppedTime, out stoppedIter))
                return;

            // compute maximal violation
            maxViolation = boundsViolation;

            if (sideViolation > maxViolation)
                maxViolation = sideViolation;

            if (redCostViolation > maxViolation)
                maxViolation = redCostViolation;

            if (dualViolation > maxViolation)
                maxViolation = dualViolation;

            // perform rational reconstruction and/or factorization
            RatrecAndOrRatfac(ref minIRRoundsRemaining, ref _lastStallPrecBoosts, ref _statistics.PrecBoosts,
                ref _factorSolNewBasisPrecBoost, ref _nextRatrecPrecBoost, errorCorrectionFactor, ref errorCorrection,
                ref maxViolation, sol, ref primalFeasible, ref dualFeasible, ref stoppedTime, ref stoppedIter, ref error,
                out bool _, out bool continueAfter);

            if (!continueAfter)
                break;
        }
        while (true);

        // correct basis status for restricted inequalities
        if (_hasBasis)
        {
            for (int r = NumRowsRational() - 1; r >= 0; r--)
            {
                if (_rowTypes[r] != RangeType.Fixed && _basisStatusRows[r] == VarStatus.Fixed)
                    _basisStatusRows[r] = maximizing == (sol._dual[r] < 0) ? VarStatus.OnLower : VarStatus.OnUpper;
            }
        }

        // compute objective function values
        Debug.Assert(sol._isPrimalFeasible == sol._isDualFeasible);

        if (sol._isPrimalFeasible)
        {
            sol._objVal = sol._primal * _rationalLP!.MaxObj();

            if (GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize)
                sol._objVal = -sol._objVal;
        }

        // set objective coefficients for all rows to zero
        _solver.ClearRowObjs();

        // stop rational solving time
        _statistics.RationalTime.Stop();
    }

    /// <summary>solves current problem using the multiprecision floating-point solver without iterative refinement;
    /// sets needNewBoostedIt if a new boosted iteration (with higher precision) is necessary</summary>
    private void SolveRealForRationalBoostedStable(SolBase<Rational> sol, ref bool primalFeasible, ref bool dualFeasible,
        ref bool infeasible, ref bool unbounded, ref bool stoppedTime, ref bool stoppedIter, ref bool error,
        out bool needNewBoostedIt)
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));
        Debug.Assert(!GetBoolParam(BoolParam.IterativeRefinement));

        // start rational solving timing
        _statistics.RationalTime.Start();

        spxout.Info1("Current precision = 1e-" + BigFloat.DefaultPrecision + ", ");

        primalFeasible = false;
        dualFeasible = false;
        infeasible = false;
        unbounded = false;
        stoppedTime = false;
        stoppedIter = false;
        error = false;
        needNewBoostedIt = false;

        // initialize boosted solver
        _boostedSolver.Init();

        _statistics.BoostingStepTime.Start();
        SetBoostedTolerances();
        _statistics.BoostingStepTime.Stop();

        SPxSolverStatus boostedResult = SPxSolverStatus.Unknown;

        _modLower.ReDim(NumColsRational(), false);
        _modUpper.ReDim(NumColsRational(), false);
        _modLhs.ReDim(NumRowsRational(), false);
        _modRhs.ReDim(NumRowsRational(), false);
        _modObj.ReDim(NumColsRational(), false);

        // declare real vectors after boosting precision
        var boostedPrimalReal = new VectorBase<BigFloat>(NumColsRational());
        var boostedDualReal = new VectorBase<BigFloat>(NumRowsRational());

        Rational boundsViolation;
        Rational sideViolation;
        Rational redCostViolation;
        Rational dualViolation;

        // solve original LP
        spxout.Info1("Initial floating-point boosted solve . . .\n");
        spxout.Info1("Boosted iteration " + _statistics.PrecBoosts + "\n");

        for (int r = NumRowsRational() - 1; r >= 0; r--)
            Debug.Assert(BigFloat.IsZero(_boostedSolver.MaxRowObj(r)));

        // solve original LP with boosted solver
        _statistics.RationalTime.Stop();
        SolveRealForRationalBoosted(boostedPrimalReal, boostedDualReal, _basisStatusRows, _basisStatusCols, ref boostedResult, true);

        // special case on the first boosted iteration, otherwise attributes such as _factorSolNewBasisPrecBoost are
        // not updated correctly
        if (_statistics.PrecBoosts == 1)
            UpdateBoostingStatistics();

        // evaluate result
        if (EvaluateResult(_boostedSolver, boostedResult, false, sol, boostedDualReal, ref infeasible, ref unbounded,
                ref stoppedTime, ref stoppedIter, ref error))
            return;

        // stop rational solving time
        _statistics.RationalTime.Start();

        int dualSize = 0;

        // stores floating-point solution of original LP as current rational solution; ensure that solution vectors
        // have right dimension; ensure that solution is aligned with basis
        StoreRealSolutionAsRational(sol, boostedPrimalReal, boostedDualReal, ref dualSize);

        // control progress
        Rational maxViolation;
        Rational errorCorrectionFactor = new(1.1);
        Rational errorCorrection = new(2);

        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;

        int minIRRoundsRemaining = 0;

        do
        {
            // compute primal violations
            ComputeBoundsViolation(sol, out boundsViolation);
            ComputeSidesViolation(sol, out sideViolation);

            // compute dual violations
            ComputeReducedCostViolation(sol, out redCostViolation, maximizing);
            ComputeDualViolation(sol, out dualViolation, maximizing);

            _modObj.Assign(sol._redCost);

            // output violations; the reduced cost violations for artificially introduced slack columns are actually
            // violations of the dual multipliers
            spxout.Info1("Max. bound violation = " + boundsViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(boundsViolation) + "\n"
                         + "Max. row violation = " + sideViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(sideViolation) + "\n"
                         + "Max. reduced cost violation = " + redCostViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(redCostViolation) + "\n"
                         + "Max. dual violation = " + dualViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(dualViolation) + "\n");

            // terminate if tolerances are satisfied
            primalFeasible = boundsViolation <= _rationalFeastol && sideViolation <= _rationalFeastol;
            dualFeasible = redCostViolation <= _rationalOpttol && dualViolation <= _rationalOpttol;

            if (primalFeasible && dualFeasible)
            {
                spxout.Info1("Tolerances reached.\n");
                return;
            }

            // terminate if some limit is reached
            if (IsSolveStopped(out stoppedTime, out stoppedIter))
                return;

            // compute maximal violation
            maxViolation = boundsViolation;

            if (sideViolation > maxViolation)
                maxViolation = sideViolation;

            if (redCostViolation > maxViolation)
                maxViolation = redCostViolation;

            if (dualViolation > maxViolation)
                maxViolation = dualViolation;

            // perform rational reconstruction and/or factorization
            RatrecAndOrRatfac(ref minIRRoundsRemaining, ref _lastStallPrecBoosts, ref _statistics.PrecBoosts,
                ref _factorSolNewBasisPrecBoost, ref _nextRatrecPrecBoost, errorCorrectionFactor, ref errorCorrection,
                ref maxViolation, sol, ref primalFeasible, ref dualFeasible, ref stoppedTime, ref stoppedIter, ref error,
                out bool _, out bool continueAfter);

            if (!continueAfter)
                break;
        }
        while (true);

        if (primalFeasible && dualFeasible)
        {
            needNewBoostedIt = false;

            // correct basis status for restricted inequalities
            if (_hasBasis)
            {
                for (int r = NumRowsRational() - 1; r >= 0; r--)
                {
                    if (_rowTypes[r] != RangeType.Fixed && _basisStatusRows[r] == VarStatus.Fixed)
                        _basisStatusRows[r] = maximizing == (sol._dual[r] < 0) ? VarStatus.OnLower : VarStatus.OnUpper;
                }
            }

            // compute objective function values
            Debug.Assert(sol._isPrimalFeasible == sol._isDualFeasible);

            if (sol._isPrimalFeasible)
            {
                sol._objVal = sol._primal * _rationalLP!.MaxObj();

                if (GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize)
                    sol._objVal = -sol._objVal;
            }

            // set objective coefficients for all rows to zero
            _boostedSolver.ClearRowObjs();

            // stop rational solving time
            _statistics.RationalTime.Stop();
        }
        else
        {
            spxout.Info1("\nNo success. Launch new boosted solve . . .\n");
            needNewBoostedIt = true;

            // stop rational solving time
            _statistics.RationalTime.Stop();
        }
    }

    /// <summary>solves current problem with iterative refinement and recovery mechanism using the multiprecision
    /// solver; sets needNewBoostedIt if a new boosted iteration (with higher precision) is necessary</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PerformOptIRStableBoosted(SolBase<Rational> sol, bool acceptUnbounded, bool acceptInfeasible, int minIRRoundsRemaining,
        ref bool primalFeasible, ref bool dualFeasible, ref bool infeasible, ref bool unbounded,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error, out bool needNewBoostedIt)
    {
        Debug.Assert(GetBoolParam(BoolParam.IterativeRefinement));
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));

        // start rational solving timing
        _statistics.RationalTime.Start();

        spxout.Info1("Current precision = 1e-" + BigFloat.DefaultPrecision + ", ");

        SPxSolverStatus boostedResult = SPxSolverStatus.Unknown;

        _modLower.ReDim(NumColsRational(), false);
        _modUpper.ReDim(NumColsRational(), false);
        _modLhs.ReDim(NumRowsRational(), false);
        _modRhs.ReDim(NumRowsRational(), false);
        _modObj.ReDim(NumColsRational(), false);

        primalFeasible = false;
        dualFeasible = false;
        infeasible = false;
        unbounded = false;
        stoppedTime = false;
        stoppedIter = false;
        error = false;
        needNewBoostedIt = false;

        // initialize boosted solver
        _boostedSolver.Init();

        _statistics.BoostingStepTime.Start();
        SetBoostedTolerances();
        _statistics.BoostingStepTime.Stop();

        // declare real vectors after boosting precision
        var boostedPrimalReal = new VectorBase<BigFloat>(NumColsRational());
        var boostedDualReal = new VectorBase<BigFloat>(NumRowsRational());

        Rational boundsViolation;
        Rational sideViolation;
        Rational redCostViolation;
        Rational dualViolation;
        Rational primalScale;
        Rational dualScale;
        Rational maxScale;

        // solve original LP
        spxout.Info1("Initial floating-point boosted solve . . .\n");
        spxout.Info1("Boosted iteration " + _statistics.PrecBoosts + "\n");

        for (int r = NumRowsRational() - 1; r >= 0; r--)
            Debug.Assert(BigFloat.IsZero(_boostedSolver.MaxRowObj(r)));

        // solve original LP with boosted solver
        _statistics.RationalTime.Stop();
        SolveRealForRationalBoosted(boostedPrimalReal, boostedDualReal, _basisStatusRows, _basisStatusCols, ref boostedResult, true);

        // evaluate result
        if (EvaluateResult(_boostedSolver, boostedResult, false, sol, boostedDualReal, ref infeasible, ref unbounded,
                ref stoppedTime, ref stoppedIter, ref error))
            return;

        _statistics.RationalTime.Start();

        int dualSize = 0;

        // stores floating-point solution of original LP as current rational solution; ensure that solution vectors
        // have right dimension; ensure that solution is aligned with basis
        StoreRealSolutionAsRational(sol, boostedPrimalReal, boostedDualReal, ref dualSize);

        // initial scaling factors are one
        primalScale = _rationalPosone;
        dualScale = _rationalPosone;

        // control progress
        Rational maxViolation;
        Rational bestViolation = _rationalPosInfty;
        Rational violationImprovementFactor = new(16);
        Rational errorCorrectionFactor = new(1.1);
        Rational errorCorrection = new(2);
        int numFailedRefinements = 0;

        // refinement loop
        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;
        int maxDimRational = NumColsRational() > NumRowsRational() ? NumColsRational() : NumRowsRational();
        bool factorSolNewBasis = true;
        int lastStallRefinements = 0;
        int nextRatrecRefinement = 0;

        do
        {
            // decrement minIRRoundsRemaining counter
            minIRRoundsRemaining--;

            // compute primal violations
            ComputeBoundsViolation(sol, out boundsViolation);
            ComputeSidesViolation(sol, out sideViolation);

            // compute dual violations
            ComputeReducedCostViolation(sol, out redCostViolation, maximizing);
            ComputeDualViolation(sol, out dualViolation, maximizing);

            _modObj.Assign(sol._redCost);

            // output violations; the reduced cost violations for artificially introduced slack columns are actually
            // violations of the dual multipliers
            spxout.Info1("Max. bound violation = " + boundsViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(boundsViolation) + "\n"
                         + "Max. row violation = " + sideViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(sideViolation) + "\n"
                         + "Max. reduced cost violation = " + redCostViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(redCostViolation) + "\n"
                         + "Max. dual violation = " + dualViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(dualViolation) + "\n");

            // check termination criteria for refinement loop
            if (IsRefinementOver(ref primalFeasible, ref dualFeasible, boundsViolation, sideViolation, redCostViolation, dualViolation,
                    minIRRoundsRemaining, ref stoppedTime, ref stoppedIter, numFailedRefinements))
                break;

            // check refinement progress
            CheckRefinementProgress(boundsViolation, sideViolation, redCostViolation, dualViolation, out maxViolation,
                ref bestViolation, violationImprovementFactor, ref numFailedRefinements);

            // perform rational reconstruction and/or factorization
            RatrecAndOrRatfac(ref minIRRoundsRemaining, ref lastStallRefinements, ref _statistics.Refinements, ref factorSolNewBasis,
                ref nextRatrecRefinement, errorCorrectionFactor, ref errorCorrection, ref maxViolation, sol, ref primalFeasible,
                ref dualFeasible, ref stoppedTime, ref stoppedIter, ref error, out bool breakAfter, out bool continueAfter);

            if (breakAfter)
                break;
            else if (continueAfter)
                continue;

            // start refinement

            // compute primal scaling factor; limit increase in scaling by tolerance used in floating point solve
            ComputePrimalScalingFactor(out maxScale, ref primalScale, boundsViolation, sideViolation, redCostViolation);

            // apply scaled bounds and sides
            ApplyScaledBounds(_boostedSolver, ref primalScale);
            ApplyScaledSides(_boostedSolver, primalScale);

            // compute dual scaling factor; limit increase in scaling by tolerance used in floating point solve
            ComputeDualScalingFactor(out maxScale, primalScale, ref dualScale, redCostViolation, dualViolation);

            // apply scaled objective function
            ApplyScaledObj(_boostedSolver, dualScale, sol);

            spxout.Info1("Refined floating-point solve . . .\n");

            // ensure that artificial slack columns are basic and inequality constraints are nonbasic; otherwise we
            // may end up with dual violation on inequality constraints after removing the slack columns; do not
            // change this in the floating-point solver, though, because the solver may require its original basis
            // to detect optimality
            if (_slackCols.Num > 0 && _hasBasis)
            {
                int numOrigCols = NumColsRational() - _slackCols.Num;
                Debug.Assert(_slackCols.Num <= 0 || GetBoolParam(BoolParam.EqTrans));

                for (int i = 0; i < _slackCols.Num; i++)
                {
                    int row = _slackCols.ColVector(i).Index(0);
                    int col = numOrigCols + i;

                    Debug.Assert(row >= 0);
                    Debug.Assert(row < NumRowsRational());

                    if (_basisStatusRows[row] == VarStatus.Basic && _basisStatusCols[col] != VarStatus.Basic)
                    {
                        _basisStatusRows[row] = _basisStatusCols[col];
                        _basisStatusCols[col] = VarStatus.Basic;
                        _rationalLUSolver.Clear();
                    }
                }
            }

            // load basis (C++ uses the last basis copied to the boosted solver arrays here)
            if (_hasBasis && _boostedSolver.Basis.Status < SPxBasisStatus.Regular)
            {
                _boostedSolver.SetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
                _hasBasis = _boostedSolver.Basis.Status > SPxBasisStatus.NoProblem;
            }

            // solve modified problem
            int prevIterations = _statistics.Iterations;
            _statistics.RationalTime.Stop();

            // turn off simplifier if scaling factors are too high
            int simplifier = GetIntParam(IntParam.Simplifier);

            if (primalScale > 1e20 || dualScale > 1e20)
                SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

            SolveRealForRationalBoosted(boostedPrimalReal, boostedDualReal, _basisStatusRows, _basisStatusCols, ref boostedResult, false);

            // reset simplifier param to previous value
            SetIntParam(IntParam.Simplifier, simplifier);

            // count refinements and remember whether we moved to a new basis
            _statistics.Refinements++;

            if (_statistics.Iterations <= prevIterations)
            {
                lastStallRefinements++;
                _statistics.StallRefinements++;
            }
            else
            {
                _rationalLUSolver.Clear();
                factorSolNewBasis = true;
                lastStallRefinements = 0;
                _statistics.PivotRefinements = _statistics.Refinements;
            }

            // evaluate result; if modified problem was not solved to optimality, stop refinement
            if (EvaluateResult(_boostedSolver, boostedResult, true, sol, boostedDualReal, ref infeasible, ref unbounded,
                    ref stoppedTime, ref stoppedIter, ref error))
                return;

            _statistics.RationalTime.Start();

            // correct primal solution and align with basis
            CorrectPrimalSolution(sol, primalScale, out int primalSize, maxDimRational, boostedPrimalReal);

            // update or recompute slacks depending on which looks faster
            UpdateSlacks(sol, primalSize);

            int numCorrectedPrimals = _primalDualDiff.Size;

            // correct dual solution and align with basis
            CorrectDualSolution(sol, maximizing, boostedDualReal, dualScale, out dualSize, maxDimRational);

            // update or recompute reduced cost values depending on which looks faster
            UpdateReducedCosts(sol, dualSize, numCorrectedPrimals);
        }
        while (true);

        if (primalFeasible && dualFeasible)
        {
            needNewBoostedIt = false;

            // correct basis status for restricted inequalities
            if (_hasBasis)
            {
                for (int r = NumRowsRational() - 1; r >= 0; r--)
                {
                    if (_rowTypes[r] != RangeType.Fixed && _basisStatusRows[r] == VarStatus.Fixed)
                        _basisStatusRows[r] = maximizing == (sol._dual[r] < 0) ? VarStatus.OnLower : VarStatus.OnUpper;
                }
            }

            // compute objective function values
            Debug.Assert(sol._isPrimalFeasible == sol._isDualFeasible);

            if (sol._isPrimalFeasible)
            {
                sol._objVal = sol._primal * _rationalLP!.MaxObj();

                if (GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize)
                    sol._objVal = -sol._objVal;
            }

            // set objective coefficients for all rows to zero
            _boostedSolver.ClearRowObjs();

            // stop rational solving time
            _statistics.RationalTime.Stop();
        }
        else
        {
            spxout.Info1("\nNo success. Launch new boosted solve . . .\n");
            needNewBoostedIt = true;

            // stop rational solving time
            _statistics.RationalTime.Stop();
        }
    }

    /// <summary>solves real LP with the boosted solver during iterative refinement</summary>
    private void SolveRealForRationalBoosted(VectorBase<BigFloat> primal, VectorBase<BigFloat> dual,
        DataArray<VarStatus> basisStatusRows, DataArray<VarStatus> basisStatusCols, ref SPxSolverStatus boostedResult, bool initialSolve)
    {
        Debug.Assert(GetBoolParam(BoolParam.PrecisionBoosting));
        Debug.Assert(IsBoostedConsistent());
        Debug.Assert(_boostedSolver.NRows == NumRowsRational());
        Debug.Assert(_boostedSolver.NCols == NumColsRational());
        Debug.Assert(primal.Dim == NumColsRational());
        Debug.Assert(dual.Dim == NumRowsRational());

        if (IsBoostedStartingFromSlack(initialSolve))
            EnableSimplifierAndScaler();
        else
            DisableSimplifierAndScaler();

        // start timing
        _statistics.SyncTime.Start();

        // if preprocessing is applied, we need to restore the original LP at the end
        SPxLPBase<Rational>? rationalLP = null;

        if (_boostedSimplifier != null || _boostedScaler != null)
            rationalLP = SPxLPBase<Rational>.From(_boostedSolver);

        // with preprocessing or solving from scratch, the basis may change, hence invalidate the rational basis
        // factorization
        if (_boostedSimplifier != null || _boostedScaler != null)
            _rationalLUSolver.Clear();

        // stop timing
        _statistics.SyncTime.Stop();

        try
        {
            // apply problem simplification
            SimplifierResult simplificationStatus = SimplifierResult.Okay;

            // save previous number of iterations
            int oldIterations = _statistics.Iterations;

            if (_boostedSimplifier != null)
            {
                // do not remove bounds of boxed variables or sides of ranged rows if bound flipping is used
                bool keepbounds = GetIntParam(IntParam.RatioTester) == SoPlexConst.RatiotesterBoundFlipping;
                double remainingTime = _boostedSolver.GetMaxTime() - _boostedSolver.Time();
                simplificationStatus = _boostedSimplifier.Simplify(_boostedSolver, remainingTime, keepbounds, _boostedSolver.Random.Seed);
            }

            // apply scaling after the simplification
            if (_boostedScaler != null && simplificationStatus == SimplifierResult.Okay)
                _boostedScaler.Scale(_boostedSolver, false);

            // run the simplex method if problem has not been solved by the simplifier
            if (simplificationStatus == SimplifierResult.Okay)
            {
                if (spxout.Begin(SPxOut.Verbosity.Info1, out var old1))
                {
                    spxout.Out.Endl();
                    spxout.End(old1);
                }

                SolveBoostedRealLPAndRecordStatistics(null);

                if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
                {
                    spxout.Out.Endl();
                    spxout.End(old2);
                }
            }

            // evaluate status flag
            if (simplificationStatus == SimplifierResult.Infeasible)
                boostedResult = SPxSolverStatus.Infeasible;
            else if (simplificationStatus == SimplifierResult.DualInfeasible)
                boostedResult = SPxSolverStatus.INForUNBD;
            else if (simplificationStatus == SimplifierResult.Unbounded)
                boostedResult = SPxSolverStatus.Unbounded;
            else if (simplificationStatus == SimplifierResult.Vanished || simplificationStatus == SimplifierResult.Okay)
            {
                boostedResult = simplificationStatus == SimplifierResult.Vanished ? SPxSolverStatus.Optimal : _boostedSolver.Status();

                switch (boostedResult)
                {
                    case SPxSolverStatus.Optimal:
                        // unsimplify if simplifier is active and LP is solved to optimality; this must be done here
                        // and not at solution query, because we want to have the basis for the original problem
                        if (_boostedSimplifier != null)
                        {
                            Debug.Assert(!_boostedSimplifier.IsUnsimplified());

                            bool vanished = simplificationStatus == SimplifierResult.Vanished;

                            // get solution vectors for transformed problem
                            var tmpPrimal = new VectorBase<BigFloat>(vanished ? 0 : _boostedSolver.NCols);
                            var tmpSlacks = new VectorBase<BigFloat>(vanished ? 0 : _boostedSolver.NRows);
                            var tmpDual = new VectorBase<BigFloat>(vanished ? 0 : _boostedSolver.NRows);
                            var tmpRedCost = new VectorBase<BigFloat>(vanished ? 0 : _boostedSolver.NCols);

                            if (!vanished)
                            {
                                Debug.Assert(_boostedSolver.Status() == SPxSolverStatus.Optimal);

                                _boostedSolver.GetPrimalSol(tmpPrimal);
                                _boostedSolver.GetSlacks(tmpSlacks);
                                _boostedSolver.GetDualSol(tmpDual);
                                _boostedSolver.GetRedCostSol(tmpRedCost);

                                // unscale vectors
                                if (_boostedScaler != null)
                                {
                                    _boostedScaler.UnscalePrimal(_boostedSolver, tmpPrimal);
                                    _boostedScaler.UnscaleSlacks(_boostedSolver, tmpSlacks);
                                    _boostedScaler.UnscaleDual(_boostedSolver, tmpDual);
                                    _boostedScaler.UnscaleRedCost(_boostedSolver, tmpRedCost);
                                }

                                // get basis of transformed problem
                                _tmpBasisStatusRows.ReSize(_boostedSolver.NRows);
                                _tmpBasisStatusCols.ReSize(_boostedSolver.NCols);
                                _boostedSolver.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(),
                                    _tmpBasisStatusRows.Size, _tmpBasisStatusCols.Size);
                                ConvertVarStatus(_tmpBasisStatusRows, basisStatusRows);
                                ConvertVarStatus(_tmpBasisStatusCols, basisStatusCols);
                            }

                            ConvertVarStatus(basisStatusRows, _tmpBasisStatusRows);
                            ConvertVarStatus(basisStatusCols, _tmpBasisStatusCols);

                            try
                            {
                                _boostedSimplifier.Unsimplify(tmpPrimal, tmpDual, tmpSlacks, tmpRedCost,
                                    _tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
                            }
                            catch (SPxInternalCodeException)
                            {
                                // error message has already been printed
                                throw new SPxInternalCodeException("Error storing the basis");
                            }

                            // store basis for original problem
                            _tmpBasisStatusRows.ReSize(NumRowsRational());
                            _tmpBasisStatusCols.ReSize(NumColsRational());
                            _boostedSimplifier.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(),
                                _tmpBasisStatusRows.Size, _tmpBasisStatusCols.Size);
                            ConvertVarStatus(_tmpBasisStatusRows, basisStatusRows);
                            ConvertVarStatus(_tmpBasisStatusCols, basisStatusCols);
                            _hasBasis = true;

                            primal.Assign(_boostedSimplifier.UnsimplifiedPrimal());
                            dual.Assign(_boostedSimplifier.UnsimplifiedDual());
                        }
                        else
                        {
                            _boostedSolver.GetPrimalSol(primal);
                            _boostedSolver.GetDualSol(dual);

                            // unscale vectors
                            if (_boostedScaler != null)
                            {
                                _boostedScaler.UnscalePrimal(_boostedSolver, primal);
                                _boostedScaler.UnscaleDual(_boostedSolver, dual);
                            }

                            // get basis of transformed problem
                            _tmpBasisStatusRows.ReSize(_boostedSolver.NRows);
                            _tmpBasisStatusCols.ReSize(_boostedSolver.NCols);
                            _boostedSolver.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(),
                                _tmpBasisStatusRows.Size, _tmpBasisStatusCols.Size);
                            ConvertVarStatus(_tmpBasisStatusRows, basisStatusRows);
                            ConvertVarStatus(_tmpBasisStatusCols, basisStatusCols);
                            _hasBasis = true;
                        }

                        // store optimal basis as old basis
                        if (oldIterations < _statistics.Iterations)
                            StoreBasisAsOldBasisBoosted(_tmpBasisStatusRows, _tmpBasisStatusCols);

                        break;

                    case SPxSolverStatus.AbortCycling:
                        if (_boostedSimplifier == null && GetBoolParam(BoolParam.AcceptCycling))
                        {
                            _boostedSolver.GetPrimalSol(primal);
                            _boostedSolver.GetDualSol(dual);

                            // unscale vectors
                            if (_boostedScaler != null)
                            {
                                _boostedScaler.UnscalePrimal(_boostedSolver, primal);
                                _boostedScaler.UnscaleDual(_boostedSolver, dual);
                            }
                        }

                        break;

                    case SPxSolverStatus.AbortTime:
                    case SPxSolverStatus.AbortIter:
                    case SPxSolverStatus.AbortValue:
                    case SPxSolverStatus.Regular:
                    case SPxSolverStatus.Running:
                    case SPxSolverStatus.Unbounded:
                        _hasBasis = _boostedSolver.Basis.Status > SPxBasisStatus.NoProblem;

                        // (C++ checks the simplifier of the double precision solver here)
                        if (_hasBasis && _simplifier == null)
                        {
                            _tmpBasisStatusRows.ReSize(_boostedSolver.NRows);
                            _tmpBasisStatusCols.ReSize(_boostedSolver.NCols);
                            _boostedSolver.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(),
                                _tmpBasisStatusRows.Size, _tmpBasisStatusCols.Size);
                            ConvertVarStatus(_tmpBasisStatusRows, basisStatusRows);
                            ConvertVarStatus(_tmpBasisStatusCols, basisStatusCols);

                            if (oldIterations < _statistics.Iterations)
                                StoreBasisAsOldBasisBoosted(_tmpBasisStatusRows, _tmpBasisStatusCols);
                        }
                        else
                        {
                            _hasBasis = false;
                            _rationalLUSolver.Clear();
                        }

                        break;

                    case SPxSolverStatus.Infeasible:
                        // if simplifier is active we can currently not return a Farkas ray or basis
                        if (_boostedSimplifier != null)
                        {
                            _hasBasis = false;
                            _rationalLUSolver.Clear();
                            break;
                        }

                        // return Farkas ray as dual solution
                        _boostedSolver.GetDualfarkas(dual);

                        // unscale vectors
                        if (_boostedScaler != null)
                            _boostedScaler.UnscaleDual(_boostedSolver, dual);

                        // get basis of transformed problem
                        _tmpBasisStatusRows.ReSize(_boostedSolver.NRows);
                        _tmpBasisStatusCols.ReSize(_boostedSolver.NCols);
                        _boostedSolver.GetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan(),
                            _tmpBasisStatusRows.Size, _tmpBasisStatusCols.Size);
                        ConvertVarStatus(_tmpBasisStatusRows, basisStatusRows);
                        ConvertVarStatus(_tmpBasisStatusCols, basisStatusCols);
                        _hasBasis = true;

                        if (oldIterations < _statistics.Iterations)
                            StoreBasisAsOldBasisBoosted(_tmpBasisStatusRows, _tmpBasisStatusCols);

                        break;

                    default:
                        _hasBasis = false;
                        _rationalLUSolver.Clear();
                        break;
                }
            }
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            spxout.Info1("Exception thrown during floating-point solve.\n");
            boostedResult = SPxSolverStatus.Error;
            _hasBasis = false;
            _rationalLUSolver.Clear();
        }

        // restore original LP if necessary
        if (_boostedSimplifier != null || _boostedScaler != null)
        {
            Debug.Assert(rationalLP != null);
            _boostedSolver.LoadLP(SPxLPBase<BigFloat>.From(rationalLP!));

            if (_hasBasis)
            {
                ConvertVarStatus(basisStatusRows, _tmpBasisStatusRows);
                ConvertVarStatus(basisStatusCols, _tmpBasisStatusCols);
                _boostedSolver.SetBasis(_tmpBasisStatusRows.AsSpan(), _tmpBasisStatusCols.AsSpan());
            }
        }
    }

    /// <summary>call the boosted floating-point solver and update statistics on iterations etc.</summary>
    private void SolveBoostedRealLPAndRecordStatistics(Func<bool>? interrupt)
    {
        bool hadBasis = _hasBasis;

        // set time and iteration limit
        if (GetIntParam(IntParam.IterLimit) < GetRealParam(RealParam.Infty))
            _boostedSolver.SetTerminationIter(GetIntParam(IntParam.IterLimit) - _statistics.Iterations);
        else
            _boostedSolver.SetTerminationIter(-1);

        if (GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty))
            _boostedSolver.SetTerminationTime(GetRealParam(RealParam.TimeLimit) - _statistics.SolvingTime.Time());
        else
            _boostedSolver.SetTerminationTime(GetRealParam(RealParam.Infty));

        // ensure that tolerances are not too small (C++ uses the epsilon of the double precision solver here)
        double mintol = 1e4 * _solver.Epsilon();

        if (_tolerances.FloatingPointFeastol < mintol)
            _tolerances.FloatingPointFeastol = mintol;

        if (_tolerances.FloatingPointOpttol < mintol)
            _tolerances.FloatingPointOpttol = mintol;

        // set correct representation
        int representation = GetIntParam(IntParam.Representation);
        double repSwitch = GetRealParam(RealParam.RepresentationSwitch);

        if ((representation == SoPlexConst.RepresentationColumn
             || (representation == SoPlexConst.RepresentationAuto
                 && (_boostedSolver.NCols + 1) * repSwitch >= _boostedSolver.NRows + 1))
            && _boostedSolver.Rep != Representation.Column)
        {
            _boostedSolver.SetRep(Representation.Column);
        }
        else if ((representation == SoPlexConst.RepresentationRow
                  || (representation == SoPlexConst.RepresentationAuto
                      && (_boostedSolver.NCols + 1) * repSwitch < _boostedSolver.NRows + 1))
                 && _boostedSolver.Rep != Representation.Row)
        {
            _boostedSolver.SetRep(Representation.Row);
        }

        // set correct type
        int algorithm = GetIntParam(IntParam.Algorithm);

        if (((algorithm == SoPlexConst.AlgorithmPrimal && _boostedSolver.Rep == Representation.Column)
             || (algorithm == SoPlexConst.AlgorithmDual && _boostedSolver.Rep == Representation.Row))
            && _boostedSolver.Type != SimplexType.Enter)
        {
            _boostedSolver.SetType(SimplexType.Enter);
        }
        else if (((algorithm == SoPlexConst.AlgorithmDual && _boostedSolver.Rep == Representation.Column)
                  || (algorithm == SoPlexConst.AlgorithmPrimal && _boostedSolver.Rep == Representation.Row))
                 && _boostedSolver.Type != SimplexType.Leave)
        {
            _boostedSolver.SetType(SimplexType.Leave);
        }

        // set pricing modes
        _boostedSolver.SetSparsePricingFactor(Num<BigFloat>.From(GetRealParam(RealParam.SparsityThreshold)));

        if (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingOn
            || (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingAuto
                && _boostedSolver.NRows + _boostedSolver.NCols > SPxSolverBase<BigFloat>.HyperPricingThreshold))
            _boostedSolver.HyperPricing(true);
        else if (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingOff)
            _boostedSolver.HyperPricing(false);

        _boostedSolver.SetNonzeroFactor(Num<BigFloat>.From(GetRealParam(RealParam.RefacBasisNnz)));
        _boostedSolver.SetFillFactor(Num<BigFloat>.From(GetRealParam(RealParam.RefacUpdateFill)));
        _boostedSolver.SetMemFactor(Num<BigFloat>.From(GetRealParam(RealParam.RefacMemFactor)));

        // call floating-point solver and catch exceptions
        _statistics.SimplexTime.Start();

        try
        {
            _boostedSolver.Solve(interrupt);
        }
        catch (SPxException e)
        {
            spxout.Info1("Caught exception <" + e.Message + "> while solving Real LP.\n");
            _status = SPxSolverStatus.Error;
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            spxout.Info1("Caught unknown exception while solving Real LP.\n");
            _status = SPxSolverStatus.Error;
        }

        _statistics.SimplexTime.Stop();

        // invalidate rational factorization of basis if pivots have been performed
        if (_boostedSolver.Iterations() > 0)
            _rationalLUSolver.Clear();

        // record statistics (C++ records the LU statistics of the double precision factorization here)
        _statistics.Iterations += _boostedSolver.Iterations();
        _statistics.IterationsPrimal += _boostedSolver.PrimalIterations();
        _statistics.IterationsFromBasis += hadBasis ? _boostedSolver.Iterations() : 0;
        _statistics.IterationsPolish += _boostedSolver.PolishIterations();
        _statistics.Boundflips += _boostedSolver.BoundFlips();
        _statistics.BoostedIterations += _boostedSolver.Iterations();
        _statistics.BoostedIterationsPrimal += _boostedSolver.PrimalIterations();
        _statistics.BoostedIterationsFromBasis += hadBasis ? _boostedSolver.Iterations() : 0;
        _statistics.BoostedIterationsPolish += _boostedSolver.PolishIterations();
        _statistics.BoostedBoundflips += _boostedSolver.BoundFlips();
        _statistics.MultTimeSparse += _boostedSolver.MultTimeSparse.Time();
        _statistics.MultTimeFull += _boostedSolver.MultTimeFull.Time();
        _statistics.MultTimeColwise += _boostedSolver.MultTimeColwise.Time();
        _statistics.MultTimeUnsetup += _boostedSolver.MultTimeUnsetup.Time();
        _statistics.MultSparseCalls += _boostedSolver.MultSparseCalls;
        _statistics.MultFullCalls += _boostedSolver.MultFullCalls;
        _statistics.MultColwiseCalls += _boostedSolver.MultColwiseCalls;
        _statistics.MultUnsetupCalls += _boostedSolver.MultUnsetupCalls;
        _statistics.LuFactorizationTimeReal += _slufactor.GetFactorTime();
        _statistics.LuSolveTimeReal += _slufactor.GetSolveTime();
        _statistics.LuFactorizationsReal += _slufactor.GetFactorCount();
        _statistics.LuSolvesReal += _slufactor.GetSolveCount();
        _slufactor.ResetCounters();

        _statistics.DegenPivotsPrimal += _boostedSolver.PrimalDegeneratePivots();
        _statistics.DegenPivotsDual += _boostedSolver.DualDegeneratePivots();
        _statistics.SumDualDegen += Conv<R, BigFloat>(_boostedSolver.SumDualDegeneracy());
        _statistics.SumPrimalDegen += Conv<R, BigFloat>(_boostedSolver.SumPrimalDegeneracy());
    }
}
