// Port of solverational.hpp (SoPlex 9.0.0), part 1: main loop of the exact rational solve and iterative refinement.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
//
// The precision boosting parts (SOPLEX_HAS_MPFR) are in SoPlexBase.Boosted.cs.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    /// <summary>0 = standard mode, 1 = feasibility mode, 2 = unboundedness mode</summary>
    private int _certificateMode;

    /// <summary>did we switch to the boosted solver? (always false without MPFR)</summary>
    private bool _switchedToBoosted;

    /// <summary>solves rational LP</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void OptimizeRational(Func<bool>? interrupt)
    {
        bool hasUnboundedRay = false;
        bool infeasibilityNotCertified = false;
        bool unboundednessNotCertified = false;

        // start timing
        _statistics.SolvingTime.Start();
        _statistics.PreprocessingTime.Start();
        _statistics.InitialPrecisionTime.Start();

        // remember that last solve was rational
        _lastSolveMode = SoPlexConst.SolveModeRational;

        // ensure that the solver has the original problem
        ResetBoostedPrecision();

        if (!_isRealLPLoaded)
        {
            Debug.Assert(!ReferenceEquals(_realLP, _solver));

            _solver.LoadLP(_realLP);
            _realLP = _solver;
            _isRealLPLoaded = true;
        }
        // during the rational solve, we always store basis information in the basis arrays
        else if (_hasBasis)
        {
            _basisStatusRows.ReSize(NumRows);
            _basisStatusCols.ReSize(NumCols);
            _solver.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);
        }

        // a preceding floating-point solve may have scaled the real LP persistently; iterative refinement assumes the
        // unscaled LP (C++ does not unscale here: the refinement then mixes scaled and unscaled data, see PORTING.md)
        if (_realLP.IsScaled)
        {
            _solver.UnscaleLPandReloadBasis();
            _isRealLPScaled = false;
            ++_unscaleCalls;
        }

        // store objective, bounds, and sides of real LP in case they will be modified during iterative refinement
        StoreLPReal();

        // deactivate objective limit in floating-point solver
        if (GetRealParam(RealParam.ObjLimitLower) > -GetRealParam(RealParam.Infty)
            || GetRealParam(RealParam.ObjLimitUpper) < GetRealParam(RealParam.Infty))
        {
            spxout.Info2("Deactivating objective limit.\n");
        }

        _solver.SetTerminationValue(Num<R>.From(GetRealParam(RealParam.Infty)));

        _statistics.PreprocessingTime.Stop();

        // apply lifting to reduce range of nonzero matrix coefficients
        if (GetBoolParam(BoolParam.Lifting))
            Lift();

        // force column representation
        int oldRepresentation = GetIntParam(IntParam.Representation);
        SetIntParam(IntParam.Representation, SoPlexConst.RepresentationColumn);

        // force ratio test (avoid bound flipping)
        int oldRatiotester = GetIntParam(IntParam.RatioTester);

        if (oldRatiotester == SoPlexConst.RatiotesterBoundFlipping)
            SetIntParam(IntParam.RatioTester, SoPlexConst.RatiotesterFast);

        // introduce slack variables to transform inequality constraints into equations
        if (GetBoolParam(BoolParam.EqTrans))
            TransformEquality();

        _storedBasis = false;

        bool stoppedTime;
        bool stoppedIter;

        do
        {
            bool primalFeasible = false;
            bool dualFeasible = false;
            bool infeasible = false;
            bool unbounded = false;
            bool error = false;

            stoppedTime = false;
            stoppedIter = false;

            // solve problem with iterative refinement and recovery mechanism
            SwitchToStandardMode();
            PerformOptIRWrapper(_solRational, !unboundednessNotCertified, !infeasibilityNotCertified, 0,
                ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error);

            // case: an unrecoverable error occured, and precision boosting has reached its limit
            if (error && _boostingLimitReached)
            {
                _status = SPxSolverStatus.Error;
                break;
            }
            // case: an error occured, boost precision
            else if (error)
            {
                _status = SPxSolverStatus.Error;

                if (GetBoolParam(BoolParam.PrecisionBoosting))
                {
                    if (SetupBoostedSolverAfterRecovery())
                        continue;
                    break; // precision boosting has reached its limit
                }

                break;
            }
            // case: stopped due to some limit
            else if (stoppedTime)
            {
                _status = SPxSolverStatus.AbortTime;
                break;
            }
            else if (stoppedIter)
            {
                _status = SPxSolverStatus.AbortIter;
                break;
            }
            // case: unboundedness detected for the first time
            else if (unbounded && !unboundednessNotCertified)
            {
                var solUnbounded = new SolBase<Rational>();

                SwitchToUnbdMode();
                PerformUnboundedIRStable(solUnbounded, ref hasUnboundedRay, ref stoppedTime, ref stoppedIter, ref error);

                Debug.Assert(!hasUnboundedRay || solUnbounded.HasPrimalRay());
                Debug.Assert(!solUnbounded.HasPrimalRay() || hasUnboundedRay);

                if (error)
                {
                    spxout.Info1("Error while testing for unboundedness.\n");
                    _status = SPxSolverStatus.Error;

                    if (GetBoolParam(BoolParam.PrecisionBoosting))
                    {
                        if (SetupBoostedSolverAfterRecovery())
                            continue;
                        break; // precision boosting has reached its limit
                    }

                    break;
                }

                if (hasUnboundedRay)
                    spxout.Info1("Dual infeasible.  Primal unbounded ray available.\n");
                else
                    spxout.Info1("Dual feasible.  Rejecting primal unboundedness.\n");

                unboundednessNotCertified = !hasUnboundedRay;

                if (stoppedTime)
                {
                    _status = SPxSolverStatus.AbortTime;
                    break;
                }
                else if (stoppedIter)
                {
                    _status = SPxSolverStatus.AbortIter;
                    break;
                }

                SwitchToFeasMode();
                PerformFeasIRStable(_solRational, ref infeasible, ref stoppedTime, ref stoppedIter, ref error);

                // if the LP was infeasible and the ray is available, we store it in the solution
                if (hasUnboundedRay)
                {
                    _solRational._primalRay.Assign(solUnbounded._primalRay);
                    _solRational._hasPrimalRay = true;
                }

                if (error)
                {
                    spxout.Info1("Error while testing for feasibility.\n");
                    _status = SPxSolverStatus.Error;

                    if (GetBoolParam(BoolParam.PrecisionBoosting))
                    {
                        if (SetupBoostedSolverAfterRecovery())
                            continue;
                        break; // precision boosting has reached its limit
                    }

                    break;
                }
                else if (stoppedTime)
                {
                    _status = SPxSolverStatus.AbortTime;
                    break;
                }
                else if (stoppedIter)
                {
                    _status = SPxSolverStatus.AbortIter;
                    break;
                }
                else if (infeasible)
                {
                    spxout.Info1("Primal infeasible.  Dual Farkas ray available.\n");
                    _status = SPxSolverStatus.Infeasible;
                    break;
                }
                else if (hasUnboundedRay)
                {
                    spxout.Info1("Primal feasible and unbounded.\n");
                    _status = SPxSolverStatus.Unbounded;
                    break;
                }
                else
                {
                    spxout.Info1("Primal feasible and bounded.\n");

                    if (GetBoolParam(BoolParam.PrecisionBoosting))
                    {
                        if (SetupBoostedSolverAfterRecovery())
                            continue;
                        break; // precision boosting has reached its limit
                    }

                    continue;
                }
            }
            // case: infeasibility detected
            else if (infeasible && !infeasibilityNotCertified)
            {
                StoreBasis();

                SwitchToFeasMode();
                PerformFeasIRStable(_solRational, ref infeasible, ref stoppedTime, ref stoppedIter, ref error);

                if (error)
                {
                    spxout.Info1("Error while testing for infeasibility.\n");
                    _status = SPxSolverStatus.Error;
                    RestoreBasis();

                    if (GetBoolParam(BoolParam.PrecisionBoosting))
                    {
                        if (SetupBoostedSolverAfterRecovery())
                            continue;
                        break; // precision boosting has reached its limit
                    }

                    break;
                }

                infeasibilityNotCertified = !infeasible;

                if (stoppedTime)
                {
                    _status = SPxSolverStatus.AbortTime;
                    RestoreBasis();
                    break;
                }
                else if (stoppedIter)
                {
                    _status = SPxSolverStatus.AbortIter;
                    RestoreBasis();
                    break;
                }

                if (infeasible && GetBoolParam(BoolParam.TestDualInf))
                {
                    var solUnbounded = new SolBase<Rational>();

                    SwitchToUnbdMode();
                    PerformUnboundedIRStable(solUnbounded, ref hasUnboundedRay, ref stoppedTime, ref stoppedIter, ref error);

                    Debug.Assert(!hasUnboundedRay || solUnbounded.HasPrimalRay());
                    Debug.Assert(!solUnbounded.HasPrimalRay() || hasUnboundedRay);

                    if (error)
                    {
                        spxout.Info1("Error while testing for dual infeasibility.\n");
                        _status = SPxSolverStatus.Error;
                        RestoreBasis();

                        if (GetBoolParam(BoolParam.PrecisionBoosting))
                        {
                            if (SetupBoostedSolverAfterRecovery())
                                continue;
                            break; // precision boosting has reached its limit
                        }

                        break;
                    }

                    if (hasUnboundedRay)
                    {
                        spxout.Info1("Dual infeasible.  Primal unbounded ray available.\n");
                        _solRational._primalRay.Assign(solUnbounded._primalRay);
                        _solRational._hasPrimalRay = true;
                    }
                    else if (solUnbounded._isDualFeasible)
                    {
                        spxout.Info1("Dual feasible.  Storing dual multipliers.\n");
                        _solRational._dual.Assign(solUnbounded._dual);
                        _solRational._redCost.Assign(solUnbounded._redCost);
                        _solRational._isDualFeasible = true;
                    }
                    else
                    {
                        Debug.Fail("Not dual infeasible.");
                        spxout.Info1("Not dual infeasible.\n");
                    }
                }

                RestoreBasis();

                if (infeasible)
                {
                    spxout.Info1("Primal infeasible.  Dual Farkas ray available.\n");
                    _status = SPxSolverStatus.Infeasible;
                    break;
                }
                else if (hasUnboundedRay)
                {
                    spxout.Info1("Primal feasible and unbounded.\n");
                    _status = SPxSolverStatus.Unbounded;
                    break;
                }
                else
                {
                    spxout.Info1("Primal feasible.  Optimizing again.\n");

                    if (GetBoolParam(BoolParam.PrecisionBoosting))
                    {
                        if (SetupBoostedSolverAfterRecovery())
                            continue;
                        break; // precision boosting has reached its limit
                    }

                    continue;
                }
            }
            else if (primalFeasible && dualFeasible)
            {
                spxout.Info1("Solved to optimality.\n");
                _status = SPxSolverStatus.Optimal;
                break;
            }
            else
            {
                if (GetBoolParam(BoolParam.PrecisionBoosting))
                {
                    if (SetupBoostedSolverAfterRecovery())
                        continue;
                    break; // precision boosting has reached its limit
                }

                spxout.Info1("Terminating without success.\n");
                break;
            }
        }
        while (!IsSolveStopped(out stoppedTime, out stoppedIter));

        // reset old basis flags for future optimization runs
        _switchedToBoosted = false;
        _hasOldBasis = false;
        _hasOldFeasBasis = false;
        _hasOldUnbdBasis = false;

        // ensure that the solution is not lost when the problem is modified afterwards
        if (_status == SPxSolverStatus.Optimal || _status == SPxSolverStatus.Infeasible || _status == SPxSolverStatus.Unbounded)
            _hasSolRational = true;

        // restore original problem
        if (GetBoolParam(BoolParam.EqTrans))
            UntransformEquality(_solRational);

        // reset representation and ratio test
        SetIntParam(IntParam.Representation, oldRepresentation);
        SetIntParam(IntParam.RatioTester, oldRatiotester);

        // undo lifting
        if (GetBoolParam(BoolParam.Lifting))
            Project(_solRational);

        // restore objective, bounds, and sides of real LP in case they have been modified during iterative refinement
        RestoreLPReal();

        // since the real LP may have been changed back to the original LP, we have to reset the basis
        if (_hasBasis)
        {
            Debug.Assert(_isRealLPLoaded);
            _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
            _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;

            // since setBasis always sets the basis status to regular, we need to set it manually here
            switch (_status)
            {
                case SPxSolverStatus.Optimal:
                    _solver.SetBasisStatus(SPxBasisStatus.Optimal);
                    break;

                case SPxSolverStatus.Infeasible:
                    _solver.SetBasisStatus(SPxBasisStatus.Infeasible);
                    break;

                case SPxSolverStatus.Unbounded:
                    _solver.SetBasisStatus(SPxBasisStatus.Unbounded);
                    break;
            }
        }

        // stop timing
        _statistics.InitialPrecisionTime.Stop();
        _statistics.ExtendedPrecisionTime.Stop();
        _statistics.SolvingTime.Stop();
    }

    /// <summary>solves the problem with iterative refinement and/or precision boosting, depending on the parameters
    /// iterative_refinement and precision_boosting</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PerformOptIRWrapper(SolBase<Rational> sol, bool acceptUnbounded, bool acceptInfeasible, int minIRRoundsRemaining,
        ref bool primalFeasible, ref bool dualFeasible, ref bool infeasible, ref bool unbounded,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error)
    {
        _solver.SetSolvingForBoosted(GetBoolParam(BoolParam.PrecisionBoosting));
        _boostedSolver.SetSolvingForBoosted(GetBoolParam(BoolParam.PrecisionBoosting));

        if (GetBoolParam(BoolParam.IterativeRefinement))
        {
            // no precision boosting or initial precision -> solve with plain iterative refinement
            if (!GetBoolParam(BoolParam.PrecisionBoosting) || !_switchedToBoosted)
            {
                PerformOptIRStable(sol, acceptUnbounded, acceptInfeasible, minIRRoundsRemaining,
                    ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error);
            }
            else
            {
                while (true)
                {
                    // setup boosted solver for the new iteration
                    SetupBoostedSolver();

                    // solve problem with iterative refinement and recovery mechanism, using multiprecision
                    PerformOptIRStableBoosted(sol, acceptUnbounded, acceptInfeasible, minIRRoundsRemaining,
                        ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error,
                        out bool needNewBoostedIt);

                    // update statistics for precision boosting
                    UpdateBoostingStatistics();

                    // boost precision if no success
                    if (needNewBoostedIt)
                    {
                        if (!BoostPrecision())
                        {
                            // error message already displayed
                            error = true;
                            break;
                        }
                    }
                    else
                        break;
                }
            }
        }
        else if (GetBoolParam(BoolParam.PrecisionBoosting))
        {
            // initial precision solve
            if (!_switchedToBoosted)
            {
                SolveRealForRationalStable(sol, ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded,
                    ref stoppedTime, ref stoppedIter, ref error);
            }
            else
            {
                while (true)
                {
                    // setup boosted solver for the new iteration
                    SetupBoostedSolver();

                    // solve problem using multiprecision
                    SolveRealForRationalBoostedStable(sol, ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded,
                        ref stoppedTime, ref stoppedIter, ref error, out bool needNewBoostedIt);

                    // update statistics for precision boosting (if == 1 statistics have already been updated in
                    // SolveRealForRationalBoostedStable)
                    if (_statistics.PrecBoosts > 1)
                        UpdateBoostingStatistics();

                    // boost precision if no success
                    if (needNewBoostedIt)
                    {
                        if (!BoostPrecision())
                        {
                            // error message already displayed
                            error = true;
                            break;
                        }
                    }
                    else
                        break;
                }
            }
        }
        else
        {
            SPxOut.Error("ERROR: at least iterative_refinement or precision_boosting must be activated for rational solving\n");
            error = true;
        }
    }

    /// <summary>stores floating-point solution of original LP as current rational solution and ensure that solution
    /// vectors have right dimension; ensure that solution is aligned with basis</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void StoreRealSolutionAsRational<T>(SolBase<Rational> sol, VectorBase<T> primalReal, VectorBase<T> dualReal, ref int dualSize)
        where T : struct, INumber<T>
    {
        sol._primal.ReDim(NumColsRational(), false);
        sol._slacks.ReDim(NumRowsRational(), false);
        sol._dual.ReDim(NumRowsRational(), false);
        sol._redCost.ReDim(NumColsRational(), false);
        sol._isPrimalFeasible = true;
        sol._isDualFeasible = true;

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            VarStatus basisStatusCol = _basisStatusCols[c];

            if (basisStatusCol == VarStatus.OnLower)
                sol._primal[c] = LowerRational(c);
            else if (basisStatusCol == VarStatus.OnUpper)
                sol._primal[c] = UpperRational(c);
            else if (basisStatusCol == VarStatus.Fixed)
            {
                // it may happen that lower and upper are only equal in the real LP but different in the rational LP;
                // we do not check this to avoid rational comparisons, but simply switch the basis status to the lower
                // bound; this is necessary, because for fixed variables any reduced cost is feasible
                sol._primal[c] = LowerRational(c);
                _basisStatusCols[c] = VarStatus.OnLower;
            }
            else if (basisStatusCol == VarStatus.Zero)
                sol._primal[c] = Rational.Zero;
            else
                sol._primal[c] = Conv<Rational, T>(primalReal[c]);
        }

        _rationalLP!.ComputePrimalActivity(sol._primal, sol._slacks);

        Debug.Assert(dualSize == 0);

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            // it may happen that left-hand and right-hand side are different in the rational, but equal in the real
            // LP, leading to a fixed basis status; this is critical because rows with fixed basis status are ignored
            // in the computation of the dual violation; to avoid rational comparisons we do not check this but
            // simply switch to the left-hand side status
            if (_basisStatusRows[r] == VarStatus.Fixed)
                _basisStatusRows[r] = VarStatus.OnLower;

            sol._dual[r] = Conv<Rational, T>(dualReal[r]);

            if (dualReal[r] != T.Zero)
                dualSize++;
        }

        // we assume that the objective function vector has less nonzeros than the reduced cost vector, and so
        // multiplying with -1 first and subtracting the dual activity should be faster than adding the dual
        // activity and negating afterwards
        _rationalLP.GetObj(sol._redCost);
        _rationalLP.SubDualActivity(sol._dual, sol._redCost);
    }

    /// <summary>computes violation of bounds during the refinement loop</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeBoundsViolation(SolBase<Rational> sol, out Rational boundsViolation)
    {
        boundsViolation = Rational.Zero;

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            // lower bound
            Debug.Assert((LowerRational(c) > _rationalNegInfty) == LowerFinite(_colTypes[c]));

            if (LowerFinite(_colTypes[c]))
            {
                if (LowerRational(c).Sign == 0)
                {
                    _modLower[c] = sol._primal[c];
                    _modLower[c] = -_modLower[c];

                    if (_modLower[c] > boundsViolation)
                        boundsViolation = _modLower[c];
                }
                else
                {
                    _modLower[c] = LowerRational(c);
                    _modLower[c] -= sol._primal[c];

                    if (_modLower[c] > boundsViolation)
                        boundsViolation = _modLower[c];
                }
            }

            // upper bound
            Debug.Assert((UpperRational(c) < _rationalPosInfty) == UpperFinite(_colTypes[c]));

            if (UpperFinite(_colTypes[c]))
            {
                if (UpperRational(c).Sign == 0)
                {
                    _modUpper[c] = sol._primal[c];
                    _modUpper[c] = -_modUpper[c];

                    if (_modUpper[c] < -boundsViolation)
                        boundsViolation = -_modUpper[c];
                }
                else
                {
                    _modUpper[c] = UpperRational(c);
                    _modUpper[c] -= sol._primal[c];

                    if (_modUpper[c] < -boundsViolation)
                        boundsViolation = -_modUpper[c];
                }
            }
        }
    }

    /// <summary>computes violation of sides during the refinement loop</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeSidesViolation(SolBase<Rational> sol, out Rational sideViolation)
    {
        sideViolation = Rational.Zero;

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            VarStatus basisStatusRow = _basisStatusRows[r];

            // left-hand side
            Debug.Assert((LhsRational(r) > _rationalNegInfty) == LowerFinite(_rowTypes[r]));

            if (LowerFinite(_rowTypes[r]))
            {
                if (LhsRational(r).Sign == 0)
                {
                    _modLhs[r] = sol._slacks[r];
                    _modLhs[r] = -_modLhs[r];
                }
                else
                {
                    _modLhs[r] = LhsRational(r);
                    _modLhs[r] -= sol._slacks[r];
                }

                if (_modLhs[r] > sideViolation)
                    sideViolation = _modLhs[r];
                // if the activity is feasible, but too far from the bound, this violates complementary slackness;
                // we count it as side violation here
                else if (basisStatusRow == VarStatus.OnLower && _modLhs[r] < -sideViolation)
                    sideViolation = -_modLhs[r];
            }

            // right-hand side
            Debug.Assert((RhsRational(r) < _rationalPosInfty) == UpperFinite(_rowTypes[r]));

            if (UpperFinite(_rowTypes[r]))
            {
                if (RhsRational(r).Sign == 0)
                {
                    _modRhs[r] = sol._slacks[r];
                    _modRhs[r] = -_modRhs[r];
                }
                else
                {
                    _modRhs[r] = RhsRational(r);
                    _modRhs[r] -= sol._slacks[r];
                }

                if (_modRhs[r] < -sideViolation)
                    sideViolation = -_modRhs[r];
                // if the activity is feasible, but too far from the bound, this violates complementary slackness;
                // we count it as side violation here
                else if (basisStatusRow == VarStatus.OnUpper && _modRhs[r] > sideViolation)
                    sideViolation = _modRhs[r];
            }
        }
    }

    /// <summary>computes violation of reduced costs during the refinement loop</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeReducedCostViolation(SolBase<Rational> sol, out Rational redCostViolation, bool maximizing)
    {
        redCostViolation = Rational.Zero;

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            Debug.Assert((LowerRational(c) == UpperRational(c)) == (_colTypes[c] == RangeType.Fixed));

            if (_colTypes[c] == RangeType.Fixed)
                continue;

            VarStatus basisStatusCol = _basisStatusCols[c];
            Debug.Assert(basisStatusCol != VarStatus.Fixed);

            if (((maximizing && basisStatusCol != VarStatus.OnLower) || (!maximizing && basisStatusCol != VarStatus.OnUpper))
                && sol._redCost[c] < -redCostViolation)
            {
                redCostViolation = -sol._redCost[c];
            }

            if (((maximizing && basisStatusCol != VarStatus.OnUpper) || (!maximizing && basisStatusCol != VarStatus.OnLower))
                && sol._redCost[c] > redCostViolation)
            {
                redCostViolation = sol._redCost[c];
            }
        }
    }

    /// <summary>computes violation of dual multipliers during the refinement loop</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeDualViolation(SolBase<Rational> sol, out Rational dualViolation, bool maximizing)
    {
        dualViolation = Rational.Zero;

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            Debug.Assert((LhsRational(r) == RhsRational(r)) == (_rowTypes[r] == RangeType.Fixed));

            if (_rowTypes[r] == RangeType.Fixed)
                continue;

            VarStatus basisStatusRow = _basisStatusRows[r];
            Debug.Assert(basisStatusRow != VarStatus.Fixed);

            if (((maximizing && basisStatusRow != VarStatus.OnLower) || (!maximizing && basisStatusRow != VarStatus.OnUpper))
                && sol._dual[r] < -dualViolation)
            {
                dualViolation = -sol._dual[r];
            }

            if (((maximizing && basisStatusRow != VarStatus.OnUpper) || (!maximizing && basisStatusRow != VarStatus.OnLower))
                && sol._dual[r] > dualViolation)
            {
                dualViolation = sol._dual[r];
            }
        }
    }

    /// <summary>checks termination criteria for refinement loop</summary>
    private bool IsRefinementOver(ref bool primalFeasible, ref bool dualFeasible, Rational boundsViolation, Rational sideViolation,
        Rational redCostViolation, Rational dualViolation, int minIRRoundsRemaining, ref bool stoppedTime, ref bool stoppedIter,
        int numFailedRefinements)
    {
        primalFeasible = boundsViolation <= _rationalFeastol && sideViolation <= _rationalFeastol;
        dualFeasible = redCostViolation <= _rationalOpttol && dualViolation <= _rationalOpttol;

        if (primalFeasible && dualFeasible)
        {
            if (minIRRoundsRemaining < 0)
            {
                spxout.Info1("Tolerances reached.\n");
                return true;
            }
            else
            {
                spxout.Info1("Tolerances reached but minIRRoundsRemaining forcing additional refinement rounds.\n");
            }
        }

        // terminate if some limit is reached or the violations have not decreased sufficiently
        if (IsSolveStopped(out stoppedTime, out stoppedIter) || numFailedRefinements > 2)
            return true;

        return false;
    }

    /// <summary>checks refinement loop progress</summary>
    private void CheckRefinementProgress(Rational boundsViolation, Rational sideViolation, Rational redCostViolation,
        Rational dualViolation, out Rational maxViolation, ref Rational bestViolation, Rational violationImprovementFactor,
        ref int numFailedRefinements)
    {
        maxViolation = boundsViolation;

        if (sideViolation > maxViolation)
            maxViolation = sideViolation;

        if (redCostViolation > maxViolation)
            maxViolation = redCostViolation;

        if (dualViolation > maxViolation)
            maxViolation = dualViolation;

        bestViolation /= violationImprovementFactor;

        if (maxViolation > bestViolation)
        {
            spxout.Info2("Failed to reduce violation significantly.\n");
            bestViolation *= violationImprovementFactor;
            ++numFailedRefinements;
        }
        else
        {
            bestViolation = maxViolation;

            if (_rationalLUSolver.Status() == SLinSolverStatus.Singular)
                ++numFailedRefinements;
        }
    }

    /// <summary>performs rational reconstruction and/or factorizationd</summary>
    private void RatrecAndOrRatfac(ref int minIRRoundsRemaining, ref int lastStallIterations, ref int numberOfIterations,
        ref bool factorSolNewBasis, ref int nextRatrec, Rational errorCorrectionFactor, ref Rational errorCorrection,
        ref Rational maxViolation, SolBase<Rational> sol, ref bool primalFeasible, ref bool dualFeasible,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error, out bool breakAfter, out bool continueAfter)
    {
        breakAfter = false;
        continueAfter = false;

        // decide whether to perform rational reconstruction and/or factorization
        bool forcebasic = GetBoolParam(BoolParam.ForceBasic);
        bool performRatfac = GetBoolParam(BoolParam.RatFac)
                             && lastStallIterations >= GetIntParam(IntParam.RatFacMinStalls) && _hasBasis && factorSolNewBasis;
        bool performRatrec = GetBoolParam(BoolParam.RatRec) && (numberOfIterations >= nextRatrec || performRatfac);

        // if we want to force the solution to be basic we need to call rational factorization
        performRatfac = performRatfac || forcebasic;

        // attempt rational reconstruction
        errorCorrection *= errorCorrectionFactor;

        if (performRatrec && maxViolation > 0)
        {
            spxout.Info1("Performing rational reconstruction . . .\n");

            maxViolation *= errorCorrection; // only used for sign check later
            maxViolation = Rational.Invert(maxViolation);

            if (ReconstructSolutionRational(sol, _basisStatusRows, _basisStatusCols, maxViolation))
            {
                spxout.Info1("Tolerances reached.\n");
                primalFeasible = true;
                dualFeasible = true;

                if (_hasBasis || !forcebasic)
                {
                    breakAfter = true;
                    return;
                }
            }

            nextRatrec = (int)(numberOfIterations * GetRealParam(RealParam.RatRecFreq)) + 1;
        }

        // solve basis systems exactly
        if ((performRatfac && maxViolation > 0) || (!_hasBasis && forcebasic))
        {
            spxout.Info1("Performing rational factorization . . .\n");

            FactorizeColumnRational(sol, _basisStatusRows, _basisStatusCols, ref stoppedTime, ref stoppedIter, ref error, out bool optimal);
            factorSolNewBasis = false;

            if (stoppedTime)
            {
                spxout.Info1("Stopped rational factorization.\n");
            }
            else if (error)
            {
                // message was already printed; reset error flag and continue without factorization
                error = false;
            }
            else if (optimal)
            {
                spxout.Info1("Tolerances reached.\n");
                primalFeasible = true;
                dualFeasible = true;
                breakAfter = true;
                return;
            }
            else if (GetBoolParam(BoolParam.RatFacJump))
            {
                spxout.Info1("Jumping to exact basic solution.\n");
                minIRRoundsRemaining++;
                continueAfter = true;
                return;
            }
        }
    }

    /// <summary>forces value of given nonbasic variable to bound</summary>
    private void ForceNonbasicToBound(SolBase<Rational> sol, int c, int maxDimRational, bool toLower)
    {
        int i = _primalDualDiff.Size;
        EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
        _primalDualDiff.Add(c);

        if (toLower)
            _primalDualDiff.Value(i) = LowerRational(c);
        else
            _primalDualDiff.Value(i) = UpperRational(c);

        _primalDualDiff.Value(i) -= sol._primal[c];

        if (toLower)
            sol._primal[c] = LowerRational(c);
        else
            sol._primal[c] = UpperRational(c);
    }

    /// <summary>computes primal scaling factor; limit increase in scaling by tolerance used in floating point solve</summary>
    private void ComputePrimalScalingFactor(out Rational maxScale, ref Rational primalScale, Rational boundsViolation,
        Rational sideViolation, Rational redCostViolation)
    {
        maxScale = primalScale;
        maxScale *= _rationalMaxscaleincr;

        primalScale = boundsViolation > sideViolation ? boundsViolation : sideViolation;

        if (primalScale < redCostViolation)
            primalScale = redCostViolation;

        Debug.Assert(primalScale >= 0);

        if (primalScale > 0)
        {
            primalScale = Rational.Invert(primalScale);

            if (primalScale > maxScale)
                primalScale = maxScale;
        }
        else
            primalScale = maxScale;

        if (GetBoolParam(BoolParam.PowerScaling))
            primalScale = Rational.PowRound(primalScale);
    }

    /// <summary>computes dual scaling factor; limit increase in scaling by tolerance used in floating point solve</summary>
    private void ComputeDualScalingFactor(out Rational maxScale, Rational primalScale, ref Rational dualScale,
        Rational redCostViolation, Rational dualViolation)
    {
        maxScale = dualScale;
        maxScale *= _rationalMaxscaleincr;

        dualScale = redCostViolation > dualViolation ? redCostViolation : dualViolation;
        Debug.Assert(dualScale >= 0);

        if (dualScale > 0)
        {
            dualScale = Rational.Invert(dualScale);

            if (dualScale > maxScale)
                dualScale = maxScale;
        }
        else
            dualScale = maxScale;

        if (GetBoolParam(BoolParam.PowerScaling))
            dualScale = Rational.PowRound(dualScale);

        if (dualScale > primalScale)
            dualScale = primalScale;

        if (dualScale < 1)
            dualScale = Rational.One;
        else
        {
            spxout.Info2("Scaling dual by " + dualScale.Str() + ".\n");

            // perform dual scaling
            // @todo remove _modObj and use dualScale * sol._redCost directly
            _modObj.MulAssign(dualScale);
        }
    }

    /// <summary>applies scaled bounds</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ApplyScaledBounds<T>(SPxSolverBase<T> solver, ref Rational primalScale) where T : struct, INumber<T>
    {
        if (primalScale < 1)
            primalScale = Rational.One;

        if (primalScale > 1)
            spxout.Info2("Scaling primal by " + primalScale.Str() + ".\n");

        T infty = Num<T>.From(GetRealParam(RealParam.Infty));

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            if (LowerFinite(_colTypes[c]))
            {
                if (primalScale > 1)
                    _modLower[c] *= primalScale;

                if (_modLower[c] <= _rationalNegInfty)
                    solver.ChangeLower(c, -infty);
                else
                    solver.ChangeLower(c, Conv<T, Rational>(_modLower[c]));
            }

            if (UpperFinite(_colTypes[c]))
            {
                if (primalScale > 1)
                    _modUpper[c] *= primalScale;

                if (_modUpper[c] >= _rationalPosInfty)
                    solver.ChangeUpper(c, infty);
                else
                    solver.ChangeUpper(c, Conv<T, Rational>(_modUpper[c]));
            }
        }
    }

    /// <summary>applies scaled sides</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ApplyScaledSides<T>(SPxSolverBase<T> solver, Rational primalScale) where T : struct, INumber<T>
    {
        Debug.Assert(primalScale >= 1);

        T infty = Num<T>.From(GetRealParam(RealParam.Infty));

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LowerFinite(_rowTypes[r]))
            {
                if (primalScale != 1)
                    _modLhs[r] *= primalScale;

                if (_modLhs[r] <= _rationalNegInfty)
                    solver.ChangeLhs(r, -infty);
                else
                    solver.ChangeLhs(r, Conv<T, Rational>(_modLhs[r]));
            }

            if (UpperFinite(_rowTypes[r]))
            {
                if (primalScale != 1)
                    _modRhs[r] *= primalScale;

                if (_modRhs[r] >= _rationalPosInfty)
                    solver.ChangeRhs(r, infty);
                else
                    solver.ChangeRhs(r, Conv<T, Rational>(_modRhs[r]));
            }
        }
    }

    /// <summary>applies scaled objective function</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ApplyScaledObj<T>(SPxSolverBase<T> solver, Rational dualScale, SolBase<Rational> sol) where T : struct, INumber<T>
    {
        T infty = Num<T>.From(GetRealParam(RealParam.Infty));

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            if (_modObj[c] >= _rationalPosInfty)
                solver.ChangeObj(c, infty);
            else if (_modObj[c] <= _rationalNegInfty)
                solver.ChangeObj(c, -infty);
            else
                solver.ChangeObj(c, Conv<T, Rational>(_modObj[c]));
        }

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            Rational newRowObj;

            if (_rowTypes[r] == RangeType.Fixed)
                solver.ChangeRowObj(r, T.Zero);
            else
            {
                newRowObj = sol._dual[r];
                newRowObj *= dualScale;

                if (newRowObj >= _rationalPosInfty)
                    solver.ChangeRowObj(r, -infty);
                else if (newRowObj <= _rationalNegInfty)
                    solver.ChangeRowObj(r, infty);
                else
                    solver.ChangeRowObj(r, -Conv<T, Rational>(newRowObj));
            }
        }
    }

    /// <summary>evaluates result of solve. Return true if the algorithm must to stopped, false otherwise.</summary>
    private bool EvaluateResult<T>(SPxSolverBase<T> solver, SPxSolverStatus result, bool usingRefinedLP, SolBase<Rational> sol,
        VectorBase<T> dualReal, ref bool infeasible, ref bool unbounded, ref bool stoppedTime, ref bool stoppedIter, ref bool error)
        where T : struct, INumber<T>
    {
        // remember the number of iterations and the time of the first floating-point solve
        if (_statistics.FpTime == 0)
            _statistics.FpTime = _statistics.SolvingTime.Time();

        if (_statistics.IterationsFP == 0)
            _statistics.IterationsFP = _statistics.Iterations;

        switch (result)
        {
            case SPxSolverStatus.Optimal:
                spxout.Info1("Floating-point optimal.\n");
                return false;

            case SPxSolverStatus.Infeasible:
                spxout.Info1("Floating-point infeasible.\n");

                // the floating-point solve returns a Farkas ray if and only if the simplifier was not used, which is
                // exactly the case when a basis could be returned
                if (usingRefinedLP || _hasBasis)
                {
                    sol._dualFarkas.Assign(dualReal);
                    sol._hasDualFarkas = true;
                }
                else
                    sol._hasDualFarkas = false;

                if (usingRefinedLP)
                    solver.ClearRowObjs();

                infeasible = true;
                return true;

            case SPxSolverStatus.Unbounded:
                spxout.Info1("Floating-point unbounded.\n");

                if (usingRefinedLP)
                    solver.ClearRowObjs();

                unbounded = true;
                return true;

            case SPxSolverStatus.AbortTime:
                stoppedTime = true;
                return true;

            case SPxSolverStatus.AbortIter:
                if (usingRefinedLP)
                    solver.ClearRowObjs();

                stoppedIter = true;
                return true;

            default:
                if (usingRefinedLP)
                    solver.ClearRowObjs();

                error = true;
                return true;
        }
    }

    /// <summary>corrects primal solution and aligns with basis</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void CorrectPrimalSolution<T>(SolBase<Rational> sol, Rational primalScale, out int primalSize, int maxDimRational,
        VectorBase<T> primalReal) where T : struct, INumber<T>
    {
        primalSize = 0;

        Rational primalScaleInverse = Rational.Invert(primalScale);

        _primalDualDiff.Clear();

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            // force values of nonbasic variables to bounds
            VarStatus basisStatusCol = _basisStatusCols[c];

            if (basisStatusCol == VarStatus.OnLower)
            {
                if (sol._primal[c] != LowerRational(c))
                    ForceNonbasicToBound(sol, c, maxDimRational, true);
            }
            else if (basisStatusCol == VarStatus.OnUpper)
            {
                if (sol._primal[c] != UpperRational(c))
                    ForceNonbasicToBound(sol, c, maxDimRational, false);
            }
            else if (basisStatusCol == VarStatus.Fixed)
            {
                // it may happen that lower and upper are only equal in the real LP but different in the rational LP;
                // we do not check this to avoid rational comparisons, but simply switch the basis status to the lower
                // bound; this is necessary, because for fixed variables any reduced cost is feasible
                _basisStatusCols[c] = VarStatus.OnLower;

                if (sol._primal[c] != LowerRational(c))
                    ForceNonbasicToBound(sol, c, maxDimRational, true);
            }
            else if (basisStatusCol == VarStatus.Zero)
            {
                if (sol._primal[c].Sign != 0)
                {
                    int i = _primalDualDiff.Size;
                    EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
                    _primalDualDiff.Add(c);
                    _primalDualDiff.Value(i) = sol._primal[c];
                    _primalDualDiff.Value(i) = -_primalDualDiff.Value(i);
                    sol._primal[c] = Rational.Zero;
                }
            }
            else
            {
                if (primalReal[c] == T.One)
                {
                    int i = _primalDualDiff.Size;
                    EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
                    _primalDualDiff.Add(c);
                    _primalDualDiff.Value(i) = primalScaleInverse;
                    sol._primal[c] += _primalDualDiff.Value(i);
                }
                else if (primalReal[c] == -T.One)
                {
                    int i = _primalDualDiff.Size;
                    EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
                    _primalDualDiff.Add(c);
                    _primalDualDiff.Value(i) = primalScaleInverse;
                    _primalDualDiff.Value(i) = -_primalDualDiff.Value(i);
                    sol._primal[c] += _primalDualDiff.Value(i);
                }
                else if (primalReal[c] != T.Zero)
                {
                    int i = _primalDualDiff.Size;
                    EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
                    _primalDualDiff.Add(c);
                    _primalDualDiff.Value(i) = Conv<Rational, T>(primalReal[c]);
                    _primalDualDiff.Value(i) *= primalScaleInverse;
                    sol._primal[c] += _primalDualDiff.Value(i);
                }
            }

            if (sol._primal[c].Sign != 0)
                primalSize++;
        }
    }

    /// <summary>updates or recomputes slacks depending on which looks faster</summary>
    private void UpdateSlacks(SolBase<Rational> sol, int primalSize)
    {
        if (_primalDualDiff.Size < primalSize)
        {
            _rationalLP!.AddPrimalActivity(_primalDualDiff, sol._slacks);
        }
        else
            _rationalLP!.ComputePrimalActivity(sol._primal, sol._slacks);
    }

    /// <summary>corrects dual solution and aligns with basis</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void CorrectDualSolution<T>(SolBase<Rational> sol, bool maximizing, VectorBase<T> dualReal, Rational dualScale,
        out int dualSize, int maxDimRational) where T : struct, INumber<T>
    {
        // (the C++ code checks the floating-point dual solution for violations in debug builds here and prints a
        // warning; this check has no effect on the solve and is omitted)
        Rational dualScaleInverseNeg = Rational.Invert(dualScale);
        dualScaleInverseNeg = -dualScaleInverseNeg;

        _primalDualDiff.Clear();
        dualSize = 0;

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            // it may happen that left-hand and right-hand side are different in the rational, but equal in the real
            // LP, leading to a fixed basis status; this is critical because rows with fixed basis status are ignored
            // in the computation of the dual violation; to avoid rational comparisons we do not check this but
            // simply switch to the left-hand side status
            if (_basisStatusRows[r] == VarStatus.Fixed)
                _basisStatusRows[r] = VarStatus.OnLower;

            if (dualReal[r] != T.Zero)
            {
                int i = _primalDualDiff.Size;
                EnsureDSVectorRationalMemory(_primalDualDiff, maxDimRational);
                _primalDualDiff.Add(r);
                _primalDualDiff.Value(i) = Conv<Rational, T>(dualReal[r]);
                _primalDualDiff.Value(i) *= dualScaleInverseNeg;
                sol._dual[r] -= _primalDualDiff.Value(i);

                dualSize++;
            }
            else
            {
                // we do not check whether the dual value is nonzero, because it probably is; this gives us an
                // overestimation of the number of nonzeros in the dual solution
                dualSize++;
            }
        }
    }

    /// <summary>updates or recomputes reduced cost values depending on which looks faster; adding one to the length
    /// of the dual vector accounts for the objective function vector</summary>
    private void UpdateReducedCosts(SolBase<Rational> sol, int dualSize, int numCorrectedPrimals)
    {
        if (_primalDualDiff.Size < dualSize + 1)
        {
            _rationalLP!.AddDualActivity(_primalDualDiff, sol._redCost);
        }
        else
        {
            // we assume that the objective function vector has less nonzeros than the reduced cost vector, and so
            // multiplying with -1 first and subtracting the dual activity should be faster than adding the dual
            // activity and negating afterwards
            _rationalLP!.GetObj(sol._redCost);
            _rationalLP.SubDualActivity(sol._dual, sol._redCost);
        }

        int numCorrectedDuals = _primalDualDiff.Size;

        if (numCorrectedPrimals + numCorrectedDuals > 0)
        {
            spxout.Info2("Corrected " + numCorrectedPrimals + " primal variables and " + numCorrectedDuals + " dual values.\n");
        }
    }

    /// <summary>solves current problem with iterative refinement and recovery mechanism</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PerformOptIRStable(SolBase<Rational> sol, bool acceptUnbounded, bool acceptInfeasible, int minIRRoundsRemaining,
        ref bool primalFeasible, ref bool dualFeasible, ref bool infeasible, ref bool unbounded,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error)
    {
        Debug.Assert(GetBoolParam(BoolParam.IterativeRefinement));

        // start rational solving time
        _statistics.RationalTime.Start();

        primalFeasible = false;
        dualFeasible = false;
        infeasible = false;
        unbounded = false;
        stoppedTime = false;
        stoppedIter = false;
        error = false;

        // set working tolerances in floating-point solver
        // (in C++ this is done in _solveRealForRational)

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
        Rational primalScale;
        Rational dualScale;
        Rational maxScale;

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

        if (!GetBoolParam(BoolParam.RecoveryMechanism))
            result = SolveRealForRational(false, primalReal, dualReal, _basisStatusRows, _basisStatusCols);
        else
            result = SolveRealStable(acceptUnbounded, acceptInfeasible, primalReal, dualReal, _basisStatusRows, _basisStatusCols);

        // evaluate result
        if (EvaluateResult(_solver, result, false, sol, dualReal, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error))
            return;

        _statistics.RationalTime.Start();

        int dualSize = 0;

        // store floating-point solution of original LP as current rational solution and ensure that solution
        // vectors have right dimension; ensure that solution is aligned with basis
        StoreRealSolutionAsRational(sol, primalReal, dualReal, ref dualSize);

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

        // store basis status in case solving modified problem failed
        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;
        int maxDimRational = NumColsRational() > NumRowsRational() ? NumColsRational() : NumRowsRational();
        bool factorSolNewBasis = true;
        int lastStallRefinements = 0;
        int nextRatrecRefinement = 0;

        // refinement loop
        do
        {
            // decrement minIRRoundsRemaining counter used to force additional refinement rounds
            minIRRoundsRemaining--;

            // compute primal violation
            ComputeBoundsViolation(sol, out boundsViolation);
            ComputeSidesViolation(sol, out sideViolation);

            // compute dual violation
            ComputeReducedCostViolation(sol, out redCostViolation, maximizing);
            ComputeDualViolation(sol, out dualViolation, maximizing);

            _modObj.Assign(sol._redCost);

            // output violations; the reduced cost violations for artificially introduced slack columns are actually
            // violations of the dual multipliers
            spxout.Info1("Max. bound violation = " + boundsViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(boundsViolation) + "\n"
                         + "Max. row violation = " + sideViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(sideViolation) + "\n"
                         + "Max. reduced cost violation = " + redCostViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(redCostViolation) + "\n"
                         + "Max. dual violation = " + dualViolation.Str() + ", ofm = 1e" + Rational.OrderOfMagnitude(dualViolation) + "\n");

            if (IsRefinementOver(ref primalFeasible, ref dualFeasible, boundsViolation, sideViolation, redCostViolation, dualViolation,
                    minIRRoundsRemaining, ref stoppedTime, ref stoppedIter, numFailedRefinements))
                break;

            // check progress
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

            // apply scaled bounds
            ApplyScaledBounds(_solver, ref primalScale);

            // apply scaled sides
            ApplyScaledSides(_solver, primalScale);

            // compute dual scaling factor; limit increase in scaling by tolerance used in floating point solve
            ComputeDualScalingFactor(out maxScale, primalScale, ref dualScale, redCostViolation, dualViolation);

            // apply scaled objective function
            ApplyScaledObj(_solver, dualScale, sol);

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

            // load basis
            if (_hasBasis && _solver.Basis.Status < SPxBasisStatus.Regular)
            {
                _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
                _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;
            }

            // solve modified problem
            int prevIterations = _statistics.Iterations;
            _statistics.RationalTime.Stop();

            if (!GetBoolParam(BoolParam.RecoveryMechanism))
            {
                int simplifier = GetIntParam(IntParam.Simplifier);

                if (primalScale > 1e20 || dualScale > 1e20)
                    SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

                result = SolveRealForRational(false, primalReal, dualReal, _basisStatusRows, _basisStatusCols);
                SetIntParam(IntParam.Simplifier, simplifier);
            }
            else
                result = SolveRealStable(acceptUnbounded, acceptInfeasible, primalReal, dualReal, _basisStatusRows,
                    _basisStatusCols, primalScale > 1e20 || dualScale > 1e20);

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
            if (EvaluateResult(_solver, result, true, sol, dualReal, ref infeasible, ref unbounded, ref stoppedTime, ref stoppedIter, ref error))
                return;

            _statistics.RationalTime.Start();

            // correct primal solution and align with basis
            CorrectPrimalSolution(sol, primalScale, out int primalSize, maxDimRational, primalReal);

            // update or recompute slacks depending on which looks faster
            UpdateSlacks(sol, primalSize);

            int numCorrectedPrimals = _primalDualDiff.Size;

            // correct dual solution and align with basis
            CorrectDualSolution(sol, maximizing, dualReal, dualScale, out dualSize, maxDimRational);

            // update or recompute reduced cost values depending on which looks faster
            UpdateReducedCosts(sol, dualSize, numCorrectedPrimals);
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

    // ------------------------------------------------------------------------------------------------------------
    // Certificate modes and old bases
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>resets the precision of the boosted solver (without MPFR only the counter)</summary>

    /// <summary>indicates if we are testing feasibility, unboundedness or neither</summary>
    private void SwitchToStandardMode() => _certificateMode = 0;

    private void SwitchToFeasMode() => _certificateMode = 1;

    private void SwitchToUnbdMode() => _certificateMode = 2;

    private bool InStandardMode() => _certificateMode == 0;

    private bool InFeasMode() => _certificateMode == 1;

    private bool InUnbdMode() => _certificateMode == 2;

    /// <summary>store last basis as old basis</summary>
    private void StoreBasisAsOldBasis(DataArray<VarStatus> rows, DataArray<VarStatus> cols)
    {
        if (InStandardMode())
        {
            spxout.Info1("Store basis as old basis (from solver)\n");
            _oldBasisStatusRows.Assign(rows);
            _oldBasisStatusCols.Assign(cols);
            _hasOldBasis = true;
        }
        else if (InFeasMode())
        {
            spxout.Info1("Store basis as old basis (from solver - testing feasibility)\n");
            _oldFeasBasisStatusRows.Assign(rows);
            _oldFeasBasisStatusCols.Assign(cols);
            _hasOldFeasBasis = true;
        }
        else if (InUnbdMode())
        {
            spxout.Info1("Store basis as old basis (from solver - testing unboundedness)\n");
            _oldUnbdBasisStatusRows.Assign(rows);
            _oldUnbdBasisStatusCols.Assign(cols);
            _hasOldUnbdBasis = true;
        }
    }

    /// <summary>load old basis in solver; returns false if no old basis is available</summary>
    private bool LoadBasisFromOldBasis()
    {
        if (InStandardMode() && _hasOldBasis)
        {
            spxout.Info1("Load basis from old basis (in solver)\n");
            _solver.SetBasis(_oldBasisStatusRows.AsSpan(), _oldBasisStatusCols.AsSpan());
        }
        else if (InFeasMode() && _hasOldFeasBasis)
        {
            spxout.Info1("Load basis from old basis (in solver - testing feasibility)\n");
            _solver.SetBasis(_oldFeasBasisStatusRows.AsSpan(), _oldFeasBasisStatusCols.AsSpan());
        }
        else if (InUnbdMode() && _hasOldUnbdBasis)
        {
            spxout.Info1("Load basis from old basis (in solver - testing unboundedness)\n");
            _solver.SetBasis(_oldUnbdBasisStatusRows.AsSpan(), _oldUnbdBasisStatusCols.AsSpan());
        }
        else
        {
            spxout.Info1("No old basis available\n");
            return false;
        }

        return true;
    }

    /// <summary>converts a rational to the floating-point type R (correctly rounded)</summary>
    private static R ToReal(Rational v) => Conv<R, Rational>(v);
}
