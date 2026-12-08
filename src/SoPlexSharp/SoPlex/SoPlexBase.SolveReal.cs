// Port of solvereal.hpp (SoPlex 9.0.0): solving the floating-point LP with presolving and scaling.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    private const double AllowedUnscalePercentage = 0.1;
    private const int MinOptCallsWithScaling = 10;

    /// <summary>solves real LP</summary>
    private void OptimizeReal(Func<bool>? interrupt)
    {
        Debug.Assert(ReferenceEquals(_realLP, _solver));

        _solReal.Invalidate();
        ++_optimizeCalls;

        // start timing
        _statistics.SolvingTime.Start();

        if (GetBoolParam(BoolParam.PersistentScaling))
        {
            // scale original problem; overwriting _realLP
            if (_scaler != null && !_realLP.IsScaled && ReapplyPersistentScaling())
            {
                _scaler.Scale(_realLP, true);
                _isRealLPScaled = _realLP.IsScaled; // a scaler might decide not to apply scaling
                _solver.InvalidateBasis();
            }
            // unscale previously scaled problem, overwriting _realLP
            else if (_scaler == null && _realLP.IsScaled)
            {
                _solver.UnscaleLPandReloadBasis();
                _isRealLPScaled = false;
                ++_unscaleCalls;
            }
        }

        // remember that last solve was in floating-point
        _lastSolveMode = SoPlexConst.SolveModeReal;

        // solve and store solution; if we have a starting basis, do not apply preprocessing; if we are solving from
        // scratch, apply preprocessing according to parameter settings
        if (!_hasBasis && GetRealParam(RealParam.ObjLimitLower) == -GetRealParam(RealParam.Infty)
            && GetRealParam(RealParam.ObjLimitUpper) == GetRealParam(RealParam.Infty))
            PreprocessAndSolveReal(true, interrupt);
        else
            PreprocessAndSolveReal(false, interrupt);

        _statistics.FinalBasisCondition = _solver.GetBasisMetric(0);

        // stop timing
        _statistics.SolvingTime.Stop();
    }

    /// <summary>check whether persistent scaling is supposed to be reapplied again after unscaling</summary>
    private bool ReapplyPersistentScaling()
        => !(_unscaleCalls > _optimizeCalls * AllowedUnscalePercentage && _optimizeCalls > MinOptCallsWithScaling);

    /// <summary>checks result of the solving process and solves again without preprocessing if necessary</summary>
    private void EvaluateSolutionReal(SimplifierResult simplificationStatus)
    {
        // if the simplifier detected infeasibility or unboundedness we optimize again just to get the proof (primal
        // or dual ray)
        // todo get infeasibility proof from simplifier
        switch (simplificationStatus)
        {
            case SimplifierResult.Infeasible:
            case SimplifierResult.DualInfeasible:
            case SimplifierResult.Unbounded:
                _hasBasis = false;

                if (GetBoolParam(BoolParam.EnsureRay))
                {
                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                    {
                        spxout.Out.Write("simplifier detected infeasibility or unboundedness - solve again without simplifying").Endl();
                        spxout.End(old);
                    }

                    PreprocessAndSolveReal(false);
                }
                else
                {
                    if (simplificationStatus == SimplifierResult.Infeasible)
                        _status = SPxSolverStatus.Infeasible;
                    else if (simplificationStatus == SimplifierResult.Unbounded)
                        _status = SPxSolverStatus.Unbounded;
                    else
                        _status = SPxSolverStatus.INForUNBD;

                    // load original LP to restore clean solver state
                    LoadRealLP(false);
                }

                return;

            case SimplifierResult.Vanished:
                _status = SPxSolverStatus.Optimal;
                StoreSolutionRealFromPresol();
                return;

            case SimplifierResult.Okay:
                _status = _solver.Status();
                break;
        }

        // process result
        switch (_status)
        {
            case SPxSolverStatus.Optimal:
                StoreSolutionReal(true);

                // apply polishing on original problem
                if (_applyPolishing)
                {
                    int polishing = GetIntParam(IntParam.SolutionPolishing);
                    SetIntParam(IntParam.SolutionPolishing, polishing);
                    PreprocessAndSolveReal(false);
                }

                break;

            case SPxSolverStatus.Unbounded:
            case SPxSolverStatus.Infeasible:
            case SPxSolverStatus.INForUNBD:
                // in case of infeasibility or unboundedness, we currently can not unsimplify, but have to solve the
                // original LP again
                if (!_isRealLPLoaded && GetBoolParam(BoolParam.EnsureRay))
                {
                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                    {
                        spxout.Out.Write(" --- loading original problem").Endl();
                        spxout.End(old);
                    }

                    _solver.ChangeObjOffset(Num<R>.From(GetRealParam(RealParam.ObjOffset)));
                    // we cannot do more to remove violations
                    ResolveWithoutPreprocessing(simplificationStatus);
                }
                else
                {
                    StoreSolutionReal(false);
                }

                break;

            case SPxSolverStatus.Singular:
                // if preprocessing was applied, try to run again without to avoid singularity
                if (!_isRealLPLoaded)
                {
                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                    {
                        spxout.Out.Write("encountered singularity - trying to solve again without simplifying").Endl();
                        spxout.End(old);
                    }

                    PreprocessAndSolveReal(false);
                    return;
                }

                _hasBasis = false;
                break;

            case SPxSolverStatus.AbortValue:
                // If we aborted the solve for some reason and there is still a shift, ensure that the basis status is
                // correct
                if (_solver.Shift() > Num<R>.From(_solver.Epsilon()))
                    _solver.SetBasisStatus(SPxBasisStatus.Regular);

                StoreSolutionReal(true);
                break;

            case SPxSolverStatus.AbortCycling:
                // if preprocessing or scaling was applied, try to run again without to avoid cycling
                if (!_isRealLPLoaded || _isRealLPScaled)
                {
                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                    {
                        spxout.Out.Write("encountered cycling - trying to solve again without simplifying").Endl();
                        spxout.End(old);
                    }

                    // store and unsimplify sub-optimal solution and basis, may trigger re-solve
                    StoreSolutionReal(true);
                    return;
                }

                // restore scaled optimum
                if (_solReal.IsPrimalFeasible() && _solReal.IsDualFeasible())
                {
                    _status = SPxSolverStatus.OptimalUnscaledViolations;
                    _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
                    _solver.SetBasisStatus(SPxBasisStatus.Optimal);
                    break;
                }

                goto case SPxSolverStatus.AbortTime;

            case SPxSolverStatus.AbortTime:
            case SPxSolverStatus.AbortIter:
            case SPxSolverStatus.Regular:
            case SPxSolverStatus.Running:
                // If we aborted the solve for some reason and there is still a shift, ensure that the basis status is
                // correct
                if (_solver.Shift() > Num<R>.From(_solver.Epsilon()))
                    _solver.SetBasisStatus(SPxBasisStatus.Regular);

                StoreSolutionReal(false);
                break;

            default:
                _hasBasis = false;
                break;
        }
    }

    /// <summary>solves real LP with/without preprocessing</summary>
    private void PreprocessAndSolveReal(bool applySimplifier, Func<bool>? interrupt = null)
    {
        _solver.ChangeObjOffset(Num<R>.From(GetRealParam(RealParam.ObjOffset)));
        _statistics.PreprocessingTime.Start();

        _applyPolishing = false;

        if (applySimplifier)
            EnableSimplifierAndScaler();
        else
            DisableSimplifierAndScaler();

        // create a copy of the LP when simplifying or when using internal scaling, i.e. w/o persistent scaling
        bool copyLP = _simplifier != null || (_scaler != null && !_isRealLPScaled);

        // set the objective limit if it was not explicitly disabled for this particular solving call
        if (_solver.IsTerminationValueEnabled())
        {
            _solver.SetTerminationValue(Num<R>.From(GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize
                ? GetRealParam(RealParam.ObjLimitUpper)
                : GetRealParam(RealParam.ObjLimitLower)));
        }
        // reset the objective limit and reenable it for the next solve
        else
        {
            _solver.SetTerminationValue();
            _solver.ToggleTerminationValue(true);
        }

        if (_isRealLPLoaded)
        {
            Debug.Assert(ReferenceEquals(_realLP, _solver));

            // preprocessing is always applied to the LP in the solver; hence we have to create a copy of the original
            // LP if simplifier is turned on
            if (copyLP)
            {
                _realLP = new SPxLPBase<R>(_solver);
                _isRealLPLoaded = false;
            }
        }
        else
        {
            Debug.Assert(!ReferenceEquals(_realLP, _solver));

            // load real LP and basis if available
            if (_hasBasis)
            {
                Debug.Assert(_basisStatusRows.Size == NumRows);
                Debug.Assert(_basisStatusCols.Size == NumCols);

                _solver.LoadLP(_realLP, false);
                _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
            }
            // load real LP without a basis
            else
                _solver.LoadLP(_realLP, false);

            // if there is no simplifier, then the original and the transformed problem are identical and it is more
            // memory-efficient to keep only the problem in the solver
            if (!copyLP)
            {
                _realLP = _solver;
                _isRealLPLoaded = true;
            }
        }

        // assert that we have two problems if and only if we apply the simplifier
        Debug.Assert(ReferenceEquals(_realLP, _solver) || copyLP);
        Debug.Assert(!ReferenceEquals(_realLP, _solver) || !copyLP);

        // apply problem simplification
        SimplifierResult simplificationStatus = SimplifierResult.Okay;

        if (_simplifier != null)
        {
            Debug.Assert(!_isRealLPLoaded);

            // do not remove bounds of boxed variables or sides of ranged rows if bound flipping is used; also respect
            // row-boundflip parameter
            bool keepbounds = GetIntParam(IntParam.RatioTester) == SoPlexConst.RatiotesterBoundFlipping;

            if (GetIntParam(IntParam.Representation) == SoPlexConst.RepresentationRow
                || (GetIntParam(IntParam.Representation) == SoPlexConst.RepresentationAuto
                    && (_solver.NCols + 1) * GetRealParam(RealParam.RepresentationSwitch) < _solver.NRows + 1))
                keepbounds &= GetBoolParam(BoolParam.RowBoundFlips);

            double remainingTime = _solver.GetMaxTime() - _solver.Time();
            simplificationStatus = _simplifier.Simplify(_solver, remainingTime, keepbounds, _solver.Random.Seed);

            // reduce basis to simplified problem
            _solver.Basis.Load(_solver, false);
            _solver.ChangeObjOffset(_simplifier.GetObjoffset() + Num<R>.From(GetRealParam(RealParam.ObjOffset)));
            _solver.SetScalingInfo(false);
            _applyPolishing = true;
            _solver.SetSolutionPolishing(SolutionPolish.Off);
        }

        _statistics.PreprocessingTime.Stop();

        // run the simplex method if problem has not been solved by the simplifier
        if (simplificationStatus == SimplifierResult.Okay)
        {
            if (_scaler != null && !_solver.IsScaled)
            {
                _scaler.Scale(_solver, false);
                _solver.InvalidateBasis();
            }

            SolveRealLPAndRecordStatistics(interrupt);
        }

        EvaluateSolutionReal(simplificationStatus);
    }

    /// <summary>loads original problem into solver and solves again after it has been solved to infeasibility or
    /// unboundedness with preprocessing</summary>
    private void ResolveWithoutPreprocessing(SimplifierResult simplificationStatus)
    {
        Debug.Assert(!_isRealLPLoaded || _scaler != null);
        Debug.Assert(_simplifier != null || _scaler != null);
        Debug.Assert(_status == SPxSolverStatus.Infeasible || _status == SPxSolverStatus.INForUNBD
                     || _status == SPxSolverStatus.Unbounded);

        // if simplifier was active, then we unsimplify to get the basis
        if (_simplifier != null)
        {
            Debug.Assert(!_simplifier.IsUnsimplified());
            Debug.Assert(simplificationStatus == SimplifierResult.Okay);

            // get temporary solution vectors for transformed problem
            var primal = new VectorBase<R>(_solver.NCols);
            var slacks = new VectorBase<R>(_solver.NRows);
            var dual = new VectorBase<R>(_solver.NRows);
            var redCost = new VectorBase<R>(_solver.NCols);

            _basisStatusRows.ReSize(NumRows);
            _basisStatusCols.ReSize(NumCols);
            Debug.Assert(_basisStatusRows.Size >= _solver.NRows);
            Debug.Assert(_basisStatusCols.Size >= _solver.NCols);

            // get solution data from transformed problem
            _solver.GetPrimalSol(primal);
            _solver.GetSlacks(slacks);
            _solver.GetDualSol(dual);
            _solver.GetRedCostSol(redCost);

            // unscale vectors
            if (_scaler != null && _solver.IsScaled)
            {
                _scaler.UnscalePrimal(_solver, primal);
                _scaler.UnscaleSlacks(_solver, slacks);
                _scaler.UnscaleDual(_solver, dual);
                _scaler.UnscaleRedCost(_solver, redCost);
            }

            // get basis of transformed problem
            _solver.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);

            try
            {
                _simplifier.Unsimplify(primal, dual, slacks, redCost, _basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), false);
                _simplifier.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);
                _hasBasis = true;
            }
            catch (SPxException e)
            {
                spxout.Info1("Caught exception <" + e.Message + "> during unsimplification. Resolving without simplifier and scaler.\n");
                _hasBasis = false;
            }
        }
        // if the original problem is not in the solver because of scaling, we also need to store the basis
        else if (_scaler != null)
        {
            _basisStatusRows.ReSize(NumRows);
            _basisStatusCols.ReSize(NumCols);
            Debug.Assert(_basisStatusRows.Size == _solver.NRows);
            Debug.Assert(_basisStatusCols.Size == _solver.NCols);

            _solver.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);
            _hasBasis = true;
        }

        // resolve the original problem
        PreprocessAndSolveReal(false);
    }

    /// <summary>verify computed solution based on status and resolve if claimed primal or dual feasibility is not
    /// fulfilled</summary>
    private void VerifySolutionReal()
    {
        Debug.Assert(_hasSolReal);

        if (spxout.Begin(SPxOut.Verbosity.Info1, out var old0))
        {
            spxout.Out.Write(" --- verifying computed solution").Endl();
            spxout.End(old0);
        }

        GetBoundViolation(out R boundviol, out _);
        GetRowViolation(out R rowviol, out _);
        GetDualViolation(out R dualviol, out _);
        GetRedCostViolation(out R redcostviol, out _);

        R fpFeastol = Num<R>.From(_tolerances.FloatingPointFeastol);
        R fpOpttol = Num<R>.From(_tolerances.FloatingPointOpttol);

        if (boundviol >= fpFeastol || rowviol >= fpFeastol || dualviol >= fpOpttol || redcostviol >= fpOpttol)
        {
            Debug.Assert(ReferenceEquals(_solver, _realLP));
            Debug.Assert(_isRealLPLoaded);

            if (spxout.Begin(SPxOut.Verbosity.Info3, out var old1))
            {
                spxout.Out.Write("bound violation: ").Write(boundviol)
                    .Write(", row violation: ").Write(rowviol)
                    .Write(", dual violation: ").Write(dualviol)
                    .Write(", redcost violation: ").Write(redcostviol).Endl();
                spxout.End(old1);
            }

            // declare original violations
            if (_scaler == null && _simplifier == null)
            {
                if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
                {
                    spxout.Out.Write(" --- detected violations in original problem space -- keep violations unresolved").Endl();
                    spxout.End(old2);
                }

                _status = SPxSolverStatus.OptimalUnscaledViolations;
                return;
            }

            if (spxout.Begin(SPxOut.Verbosity.Info1, out var old3))
            {
                spxout.Out.Write(" --- detected violations in original problem space -- solve again without presolving/scaling").Endl();
                spxout.End(old3);
            }

            if (_isRealLPScaled)
            {
                _solver.UnscaleLPandReloadBasis();
                _isRealLPScaled = false;
                ++_unscaleCalls;
            }

            PreprocessAndSolveReal(false);
        }
    }

    /// <summary>verify computed objective limit and resolve if claimed dual feasibility is not fulfilled</summary>
    private void VerifyObjLimitReal()
    {
        if (spxout.Begin(SPxOut.Verbosity.Info1, out var old0))
        {
            spxout.Out.Write(" --- verifying objective limit").Endl();
            spxout.End(old0);
        }

        bool dualfeasible = true;

        if (!GetDualViolation(out R dualviol, out _))
            dualfeasible = false;

        if (!GetRedCostViolation(out R redcostviol, out _))
            dualfeasible = false;

        R fpOpttol = Num<R>.From(_tolerances.FloatingPointOpttol);

        if (!dualfeasible || dualviol >= fpOpttol || redcostviol >= fpOpttol)
        {
            Debug.Assert(ReferenceEquals(_solver, _realLP));
            Debug.Assert(_isRealLPLoaded);

            if (spxout.Begin(SPxOut.Verbosity.Info3, out var old1))
            {
                spxout.Out.Write(", dual violation: ").Write(dualviol)
                    .Write(", redcost violation: ").Write(redcostviol).Endl();
                spxout.End(old1);
            }

            if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
            {
                spxout.Out.Write(" --- detected violations in original problem space -- solve again without presolving/scaling").Endl();
                spxout.End(old2);
            }

            // if we already disabled simplifier and scaler, next disable the objective limit
            if (_scaler == null && _simplifier == null)
            {
                _solver.ToggleTerminationValue(false);
            }
            else if (_isRealLPScaled)
            {
                _solver.UnscaleLPandReloadBasis();
                _isRealLPScaled = false;
                ++_unscaleCalls;
            }

            PreprocessAndSolveReal(false);
        }
    }

    /// <summary>stores solution data from the solver, possibly after applying unscaling and unsimplifying</summary>
    private void StoreSolutionReal(bool verify)
    {
        // prepare storage for basis (enough to fit the original basis)
        _basisStatusRows.ReSize(NumRows);
        _basisStatusCols.ReSize(NumCols);

        // prepare storage for the solution data (only in transformed space due to unscaling), w/o setting it to zero
        _solReal._primal.ReDim(_solver.NCols, false);
        _solReal._slacks.ReDim(_solver.NRows, false);
        _solReal._dual.ReDim(_solver.NRows, false);
        _solReal._redCost.ReDim(_solver.NCols, false);

        SPxBasisStatus basisStatus = _solver.Basis.Status;
        R shiftLimit = Num<R>.From(10.0 * GetRealParam(RealParam.EpsilonZero));

        // check primal status consistency and query solution status
        Debug.Assert(basisStatus != SPxBasisStatus.Unbounded || Status == SPxSolverStatus.Unbounded);

        _solReal._isPrimalFeasible = Status == SPxSolverStatus.Optimal
                                     || ((basisStatus == SPxBasisStatus.Primal || basisStatus == SPxBasisStatus.Unbounded)
                                         && _solver.Shift() < shiftLimit);

        _solReal._hasPrimalRay = Status == SPxSolverStatus.Unbounded && _isRealLPLoaded;

        // check dual status consistency and query solution status
        Debug.Assert(basisStatus != SPxBasisStatus.Infeasible || Status == SPxSolverStatus.Infeasible);

        _solReal._isDualFeasible = Status == SPxSolverStatus.Optimal
                                   || ((basisStatus == SPxBasisStatus.Dual || basisStatus == SPxBasisStatus.Infeasible)
                                       && _solver.Shift() < shiftLimit);

        _solReal._hasDualFarkas = Status == SPxSolverStatus.Infeasible && _isRealLPLoaded;

        // get infeasibility or unboundedness proof if available
        if (_solReal._hasPrimalRay)
        {
            _solReal._primalRay.ReDim(_solver.NCols, false);
            _solver.GetPrimalray(_solReal._primalRay);
        }

        if (_solReal._hasDualFarkas)
        {
            _solReal._dualFarkas.ReDim(_solver.NRows, false);
            _solver.GetDualfarkas(_solReal._dualFarkas);
        }

        // get solution data from the solver; independent of solution status
        _solver.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);

        _solver.GetPrimalSol(_solReal._primal);
        _solver.GetSlacks(_solReal._slacks);
        _solver.GetDualSol(_solReal._dual);
        _solver.GetRedCostSol(_solReal._redCost);

        _hasBasis = true;

        // get primal and/or dual objective function value depending on status
        _solver.ForceRecompNonbasicValue();
        _solReal._objVal = _solver.ObjValue();

        // infeasible solutions shall also be stored and be accessible
        _hasSolReal = true;

        // unscale vectors
        if (_solver.IsScaled && !_isRealLPLoaded)
            UnscaleSolutionReal(_solver, false);

        // get unsimplified solution data from simplifier
        if (_simplifier != null)
        {
            Debug.Assert(!_simplifier.IsUnsimplified());
            Debug.Assert(_simplifier.Result() == SimplifierResult.Okay);
            Debug.Assert(!ReferenceEquals(_realLP, _solver));

            SPxBasisStatus simplifiedBasisStatus = _solver.GetBasisStatus();

            try
            {
                // pass solution data of transformed problem to simplifier
                _simplifier.Unsimplify(_solReal._primal, _solReal._dual, _solReal._slacks, _solReal._redCost,
                                       _basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), Status == SPxSolverStatus.Optimal);
            }
            catch (SPxException e)
            {
                spxout.Info1("Caught exception <" + e.Message + "> during unsimplification. Resolving without simplifier and scaler.\n");
                _hasBasis = false;
                _solReal.Invalidate();
                PreprocessAndSolveReal(false);
                return;
            }

            // copy unsimplified solution data from simplifier (size and dimension is adapted during copy)
            _solReal._primal.Assign(_simplifier.UnsimplifiedPrimal());
            _solReal._slacks.Assign(_simplifier.UnsimplifiedSlacks());
            _solReal._dual.Assign(_simplifier.UnsimplifiedDual());
            _solReal._redCost.Assign(_simplifier.UnsimplifiedRedCost());

            // overwrite the transformed basis with the unsimplified one
            _simplifier.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);

            // load original problem but don't setup a slack basis
            LoadRealLP(false);

            // since we presolved the problem, we should not allow access to the dual norms
            _solver.WeightsAreSetup = false;

            Debug.Assert(ReferenceEquals(_realLP, _solver));

            // load unsimplified basis into solver and set basis status
            _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
            _solver.SetBasisStatus(simplifiedBasisStatus);

            Debug.Assert(_basisStatusRows.Size == NumRows);
            Debug.Assert(_basisStatusCols.Size == NumCols);
            _hasBasis = true;
        }
        // load realLP into the solver again (internal scaling was applied)
        else if (!ReferenceEquals(_realLP, _solver))
        {
            Debug.Assert(_solver.IsScaled);
            LoadRealLP(false);
        }

        // unscale stored solution (removes persistent scaling)
        if (_isRealLPScaled)
            UnscaleSolutionReal(_realLP, true);

        // check solution for violations and solve again if necessary
        if (verify)
        {
            if (_status == SPxSolverStatus.AbortValue)
                VerifyObjLimitReal();
            else
                VerifySolutionReal();
        }

        Debug.Assert(_solver.NCols == NumCols);
        Debug.Assert(_solver.NRows == NumRows);
    }

    /// <summary>stores solution data from the simplifier because problem vanished in presolving step</summary>
    private void StoreSolutionRealFromPresol()
    {
        Debug.Assert(_simplifier != null);
        Debug.Assert(_simplifier!.Result() == SimplifierResult.Vanished);

        // prepare storage for basis (enough to fit the original basis)
        _basisStatusRows.ReSize(NumRows);
        _basisStatusCols.ReSize(NumCols);

        // prepare storage for the solution data and initialize it to zero
        _solReal._primal.ReDim(NumCols, true);
        _solReal._slacks.ReDim(NumRows, true);
        _solReal._dual.ReDim(NumRows, true);
        _solReal._redCost.ReDim(NumCols, true);

        // load original LP and setup slack basis for unsimplifying
        LoadRealLP(true);

        // store slack basis
        _solver.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);

        Debug.Assert(!_simplifier.IsUnsimplified());

        try
        {
            // unsimplify basis and solution data
            _simplifier.Unsimplify(_solReal._primal, _solReal._dual, _solReal._slacks, _solReal._redCost,
                                   _basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
        }
        catch (SPxException e)
        {
            spxout.Info1("Caught exception <" + e.Message + "> during unsimplification. Resolving without simplifier and scaler.\n");
            PreprocessAndSolveReal(false);
            return;
        }

        // copy unsimplified solution data from simplifier
        _solReal._primal.Assign(_simplifier.UnsimplifiedPrimal());
        _solReal._slacks.Assign(_simplifier.UnsimplifiedSlacks());
        _solReal._dual.Assign(_simplifier.UnsimplifiedDual());
        _solReal._redCost.Assign(_simplifier.UnsimplifiedRedCost());

        // unscale stored solution (removes persistent scaling)
        if (_isRealLPScaled)
            UnscaleSolutionReal(_realLP, true);

        // compute the original objective function value
        var objVal = new StableSum<R>(Num<R>.From(GetRealParam(RealParam.ObjOffset)));

        for (int i = 0; i < NumCols; ++i)
            objVal.Add(_solReal._primal[i] * ObjReal(i));

        _solReal._objVal = objVal.Value;

        // store the unsimplified basis
        _simplifier.GetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan(), _basisStatusRows.Size, _basisStatusCols.Size);
        _hasBasis = true;
        _hasSolReal = true;
        _solReal._isPrimalFeasible = true;
        _solReal._isDualFeasible = true;

        // load unsimplified basis into solver and set basis status
        _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
        _solver.SetBasisStatus(SPxBasisStatus.Optimal);

        // check solution for violations and solve again if necessary
        VerifySolutionReal();
    }

    /// <summary>load original LP and possibly setup a slack basis</summary>
    private void LoadRealLP(bool initBasis)
    {
        _solver.LoadLP(_realLP, initBasis);
        _isRealLPLoaded = true;
        _realLP = _solver;

        if (initBasis)
            _solver.Init();
    }

    /// <summary>unscales stored solution to remove internal or external scaling of LP</summary>
    private void UnscaleSolutionReal(SPxLPBase<R> lp, bool persistent)
    {
        if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
        {
            spxout.Out.Write(" --- unscaling ").Write(persistent ? "external" : "internal").Write(" solution").Endl();
            spxout.End(old);
        }

        Debug.Assert(_scaler != null);
        Debug.Assert(!persistent || (GetBoolParam(BoolParam.PersistentScaling) && _isRealLPScaled));

        _scaler!.UnscalePrimal(lp, _solReal._primal);
        _scaler.UnscaleSlacks(lp, _solReal._slacks);
        _scaler.UnscaleDual(lp, _solReal._dual);
        _scaler.UnscaleRedCost(lp, _solReal._redCost);

        if (_solReal.HasPrimalRay())
            _scaler.UnscalePrimalray(lp, _solReal._primalRay);

        if (_solReal.HasDualFarkas())
            _scaler.UnscaleDualray(lp, _solReal._dualFarkas);
    }
}
