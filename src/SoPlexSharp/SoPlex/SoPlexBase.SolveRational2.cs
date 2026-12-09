// Port of solverational.hpp (SoPlex 9.0.0), part 2: problem transformations, floating-point solves for the rational
// solve, rational factorization and rational reconstruction.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    /// <summary>performs iterative refinement on the auxiliary problem for testing unboundedness</summary>
    private void PerformUnboundedIRStable(SolBase<Rational> sol, ref bool hasUnboundedRay, ref bool stoppedTime,
        ref bool stoppedIter, ref bool error)
    {
        bool primalFeasible = false;
        bool dualFeasible = false;
        bool infeasible = false;
        bool unbounded = false;

        // move objective function to constraints and adjust sides and bounds
        TransformUnbounded();

        // invalidate solution
        sol.Invalidate();

        // remember the number of refinements before
        int oldRefinements = _statistics.Refinements;

        // perform iterative refinement
        PerformOptIRWrapper(sol, false, false, 0, ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded,
            ref stoppedTime, ref stoppedIter, ref error);

        // update unboundedness refinement counter
        _statistics.UnbdRefinements += _statistics.Refinements - oldRefinements;

        // stopped due to some limit
        if (stoppedTime || stoppedIter)
        {
            sol.Invalidate();
            hasUnboundedRay = false;
            error = false;
        }
        // the unbounded problem should always be solved to optimality
        else if (error || unbounded || infeasible || !primalFeasible || !dualFeasible)
        {
            sol.Invalidate();
            hasUnboundedRay = false;
            error = true;
        }
        else
        {
            Rational tau = sol._primal[NumColsRational() - 1];

            Debug.Assert(tau <= 1.0 + 2.0 * GetRealParam(RealParam.FeasTol));
            Debug.Assert(tau >= -GetRealParam(RealParam.FeasTol));

            // because the right-hand side and all bounds (but tau's upper bound) are zero, tau should be
            // approximately zero if basic; otherwise at its upper bound 1
            error = !(tau >= _rationalPosone || tau <= _rationalFeastol);
            Debug.Assert(!error);

            hasUnboundedRay = tau >= 1;
        }

        // restore problem
        UntransformUnbounded(sol, hasUnboundedRay);
    }

    /// <summary>performs iterative refinement on the auxiliary problem for testing feasibility</summary>
    private void PerformFeasIRStable(SolBase<Rational> sol, ref bool withDualFarkas, ref bool stoppedTime,
        ref bool stoppedIter, ref bool error)
    {
        bool primalFeasible = false;
        bool dualFeasible = false;
        bool infeasible = false;
        bool unbounded = false;
        bool success = false;
        error = false;

        // remove objective function, shift, homogenize
        TransformFeasibility();

        // invalidate solution
        sol.Invalidate();

        do
        {
            // remember the number of refinements before
            int oldRefinements = _statistics.Refinements;

            // perform iterative refinement
            PerformOptIRWrapper(sol, false, false, 0, ref primalFeasible, ref dualFeasible, ref infeasible, ref unbounded,
                ref stoppedTime, ref stoppedIter, ref error);

            // update feasible refinement counter
            _statistics.FeasRefinements += _statistics.Refinements - oldRefinements;

            // stopped due to some limit
            if (stoppedTime || stoppedIter)
            {
                sol.Invalidate();
                withDualFarkas = false;
                error = false;
            }
            // the feasibility problem should always be solved to optimality
            else if (error || unbounded || infeasible || !primalFeasible || !dualFeasible)
            {
                sol.Invalidate();
                withDualFarkas = false;
                error = true;
            }
            // else we should have either a refined Farkas proof or an approximate feasible solution to the original
            else
            {
                Rational tau = sol._primal[NumColsRational() - 1];

                Debug.Assert(tau >= -GetRealParam(RealParam.FeasTol));
                Debug.Assert(tau <= 1.0 + GetRealParam(RealParam.FeasTol));

                error = tau < -_rationalFeastol || tau > _rationalPosone + _rationalFeastol;
                withDualFarkas = tau < _rationalPosone;

                if (withDualFarkas)
                {
                    _solRational._hasDualFarkas = true;
                    _solRational._dualFarkas.Assign(_solRational._dual);

                    // @todo check if computeInfeasBox found a sufficient box
                    success = true;
                    sol._isPrimalFeasible = false;
                }
                else
                {
                    sol._isDualFeasible = false;
                    success = true; // successfully found approximate feasible solution
                }
            }
        }
        while (!error && !success && !(stoppedTime || stoppedIter));

        // restore problem
        UntransformFeasibility(sol, withDualFarkas);
    }

    /// <summary>reduces matrix coefficient in absolute value by the lifting procedure of Thiele et al. 2013</summary>
    private void Lift()
    {
        _statistics.TransformTime.Start();

        // remember unlifted state
        _beforeLiftCols = NumColsRational();
        _beforeLiftRows = NumRowsRational();

        // allocate vector memory
        var colVector = new DSVectorBase<Rational>();
        var liftingRowVector = new DSVectorBase<Rational>(2);

        // search each column for large nonzeros entries
        Rational maxValue = new(GetRealParam(RealParam.LiftMaxVal));
        LiftColumns(colVector, liftingRowVector, maxValue, large: true);

        // search each column for small nonzeros entries
        Rational minValue = new(GetRealParam(RealParam.LiftMinVal));
        LiftColumns(colVector, liftingRowVector, minValue, large: false);

        // C++ does not extend the range types here, so _computeBoundsViolation()/_computeSidesViolation() read past
        // the end of _colTypes/_rowTypes (undefined behavior). The lifting columns are free and the lifting rows are
        // equations, which is what the debug assertions of those functions expect.
        _colTypes.Append(NumColsRational() - _beforeLiftCols, RangeType.Free);
        _rowTypes.Append(NumRowsRational() - _beforeLiftRows, RangeType.Fixed);

        // adjust basis
        if (_hasBasis)
        {
            Debug.Assert(NumColsRational() >= _beforeLiftCols);
            Debug.Assert(NumRowsRational() >= _beforeLiftRows);

            _basisStatusCols.Append(NumColsRational() - _beforeLiftCols, VarStatus.Basic);
            _basisStatusRows.Append(NumRowsRational() - _beforeLiftRows, VarStatus.Fixed);
            _rationalLUSolver.Clear();
        }

        _statistics.TransformTime.Stop();

        if (NumColsRational() > _beforeLiftCols || NumRowsRational() > _beforeLiftRows)
        {
            spxout.Info1("Added " + (NumColsRational() - _beforeLiftCols) + " columns and "
                         + (NumRowsRational() - _beforeLiftRows) + " rows to reduce large matrix coefficients\n.");
        }
    }

    /// <summary>one sweep of the lifting procedure (large: entries above value, otherwise entries below value)</summary>
    private void LiftColumns(DSVectorBase<Rational> colVector, DSVectorBase<Rational> liftingRowVector, Rational liftValue, bool large)
    {
        R infty = Num<R>.From(GetRealParam(RealParam.Infty));

        for (int i = 0; i < NumColsRational(); i++)
        {
            colVector.Assign(ColVectorRational(i));

            bool addedLiftingRow = false;
            int liftingColumnIndex = -1;

            // go through nonzero entries of the column
            for (int k = colVector.Size - 1; k >= 0; k--)
            {
                Rational value = colVector.Value(k);

                if (large ? Rational.Abs(value) > liftValue : Rational.Abs(value) < liftValue)
                {
                    // add new column equal to maxValue times original column
                    if (!addedLiftingRow)
                    {
                        Debug.Assert(liftingRowVector.Size == 0);

                        liftingColumnIndex = NumColsRational();
                        liftingRowVector.Add(i, liftValue);
                        liftingRowVector.Add(liftingColumnIndex, Rational.NegativeOne);

                        _rationalLP!.AddRow(new LPRowBase<Rational>(Rational.Zero, liftingRowVector, Rational.Zero));
                        _realLP.AddRow(new LPRowBase<R>(R.Zero, NumConvert.SVector<R, Rational>(liftingRowVector), R.Zero));

                        Debug.Assert(liftingColumnIndex == NumColsRational() - 1);
                        Debug.Assert(liftingColumnIndex == NumCols - 1);

                        _rationalLP.ChangeBounds(liftingColumnIndex, _rationalNegInfty, _rationalPosInfty);
                        _realLP.ChangeBounds(liftingColumnIndex, -infty, infty);

                        liftingRowVector.Clear();
                        addedLiftingRow = true;
                    }

                    // get row index
                    int rowIndex = colVector.Index(k);
                    Debug.Assert(rowIndex >= 0);
                    Debug.Assert(rowIndex < _beforeLiftRows);
                    Debug.Assert(liftingColumnIndex == NumColsRational() - 1);

                    // remove nonzero from original column
                    _rationalLP!.ChangeElement(rowIndex, i, Rational.Zero);
                    _realLP.ChangeElement(rowIndex, i, R.Zero);

                    // add corresponding nonzero divided by maxValue to new column
                    Rational newValue = value;
                    newValue /= liftValue;
                    _rationalLP.ChangeElement(rowIndex, liftingColumnIndex, newValue);
                    _realLP.ChangeElement(rowIndex, liftingColumnIndex, ToReal(newValue));
                }
            }
        }
    }

    /// <summary>undoes lifting</summary>
    private void Project(SolBase<Rational> sol)
    {
        _statistics.TransformTime.Start();

        Debug.Assert(NumColsRational() >= _beforeLiftCols);
        Debug.Assert(NumRowsRational() >= _beforeLiftRows);

        // shrink rational LP to original size
        _rationalLP!.RemoveColRange(_beforeLiftCols, NumColsRational() - 1);
        _rationalLP.RemoveRowRange(_beforeLiftRows, NumRowsRational() - 1);

        // shrink real LP to original size
        _realLP.RemoveColRange(_beforeLiftCols, NumColsReal() - 1);
        _realLP.RemoveRowRange(_beforeLiftRows, NumRowsReal() - 1);
        _colTypes.ReSize(_beforeLiftCols);
        _rowTypes.ReSize(_beforeLiftRows);

        // adjust solution
        if (sol.IsPrimalFeasible())
        {
            sol._primal.ReDim(_beforeLiftCols);
            sol._slacks.ReDim(_beforeLiftRows);
        }

        if (sol.HasPrimalRay())
            sol._primalRay.ReDim(_beforeLiftCols);

        // @todo if we know the mapping between original and lifting columns, we simply need to add the reduced cost
        //       of the lifting column to the reduced cost of the original column; this is not implemented now,
        //       because for optimal solutions the reduced costs of the lifting columns are zero
        Rational maxValue = new(GetRealParam(RealParam.LiftMaxVal));

        for (int i = _beforeLiftCols; i < NumColsRational() && sol._isDualFeasible; i++)
        {
            if (Rational.Abs(maxValue * sol._redCost[i]) > _rationalOpttol)
            {
                spxout.Info1("Warning: lost dual solution during project phase.\n");
                sol._isDualFeasible = false;
            }
        }

        if (sol.IsDualFeasible())
        {
            sol._redCost.ReDim(_beforeLiftCols);
            sol._dual.ReDim(_beforeLiftRows);
        }

        if (sol.HasDualFarkas())
            sol._dualFarkas.ReDim(_beforeLiftRows);

        // adjust basis
        for (int i = _beforeLiftCols; i < NumColsRational() && _hasBasis; i++)
        {
            if (_basisStatusCols[i] != VarStatus.Basic)
            {
                spxout.Info1("Warning: lost basis during project phase because of nonbasic lifting column.\n");
                _hasBasis = false;
                _rationalLUSolver.Clear();
            }
        }

        for (int i = _beforeLiftRows; i < NumRowsRational() && _hasBasis; i++)
        {
            if (_basisStatusRows[i] == VarStatus.Basic)
            {
                spxout.Info1("Warning: lost basis during project phase because of basic lifting row.\n");
                _hasBasis = false;
                _rationalLUSolver.Clear();
            }
        }

        if (_hasBasis)
        {
            _basisStatusCols.ReSize(_beforeLiftCols);
            _basisStatusRows.ReSize(_beforeLiftRows);
            _rationalLUSolver.Clear();
        }

        _statistics.TransformTime.Stop();
    }

    /// <summary>stores objective, bounds, and sides of real LP</summary>
    private void StoreLPReal()
    {
        if (GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
        {
            _manualRealLP.AssignFrom(_realLP);
            return;
        }

        _manualLower.Assign(_realLP.Lower());
        _manualUpper.Assign(_realLP.Upper());
        _manualLhs.Assign(_realLP.Lhs());
        _manualRhs.Assign(_realLP.Rhs());
        _manualObj.ReDim(_realLP.NCols);
        _realLP.GetObj(_manualObj);
    }

    /// <summary>restores objective, bounds, and sides of real LP</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void RestoreLPReal()
    {
        if (GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
        {
            _solver.LoadLP(_manualRealLP);

            if (_hasBasis)
            {
                // in manual sync mode, if the right-hand side of an equality constraint is not floating-point
                // representable, the user might have constructed the constraint in the real LP by rounding down the
                // left-hand side and rounding up the right-hand side; if the basis status is fixed, we need to
                // adjust it
                for (int i = 0; i < _solver.NRows; i++)
                {
                    if (_basisStatusRows[i] == VarStatus.Fixed && _solver.Lhs(i) != _solver.Rhs(i))
                    {
                        if (_hasSolRational && _solRational.IsDualFeasible()
                            && ((GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize && _solRational._dual[i] > 0)
                                || (GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize && _solRational._dual[i] < 0)))
                        {
                            _basisStatusRows[i] = VarStatus.OnUpper;
                        }
                        else
                        {
                            _basisStatusRows[i] = VarStatus.OnLower;
                        }
                    }
                }

                _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
                _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;
            }
        }
        else
        {
            _realLP.ChangeLower(_manualLower);
            _realLP.ChangeUpper(_manualUpper);
            _realLP.ChangeLhs(_manualLhs);
            _realLP.ChangeRhs(_manualRhs);
            _realLP.ChangeObj(_manualObj);
        }
    }

    /// <summary>introduces slack variables to transform inequality constraints into equations for both rational and
    /// real LP, which should be in sync</summary>
    private void TransformEquality()
    {
        _statistics.TransformTime.Start();

        // clear array of slack columns
        _slackCols.Clear();

        // add artificial slack variables to convert inequality to equality constraints
        for (int i = 0; i < NumRowsRational(); i++)
        {
            Debug.Assert((LhsRational(i) == RhsRational(i)) == (_rowTypes[i] == RangeType.Fixed));

            if (_rowTypes[i] != RangeType.Fixed)
            {
                _slackCols.Add(_rationalZero, -RhsRational(i), UnitVectorRational(i), -LhsRational(i));

                if (_rationalLP!.Lhs(i).Sign != 0)
                    _rationalLP.ChangeLhs(i, _rationalZero);

                if (_rationalLP.Rhs(i).Sign != 0)
                    _rationalLP.ChangeRhs(i, _rationalZero);

                Debug.Assert(_rationalLP.Lhs(i).Sign == 0);
                Debug.Assert(_rationalLP.Rhs(i).Sign == 0);
                _realLP.ChangeRange(i, R.Zero, R.Zero);
                _colTypes.Append(SwitchRangeType(_rowTypes[i]));
                _rowTypes[i] = RangeType.Fixed;
            }
        }

        _rationalLP!.AddCols(_slackCols);
        _realLP.AddCols(NumConvert.ColSet<R, Rational>(_slackCols));

        // adjust basis
        if (_hasBasis)
        {
            for (int i = 0; i < _slackCols.Num; i++)
            {
                int row = _slackCols.ColVector(i).Index(0);

                Debug.Assert(row >= 0);
                Debug.Assert(row < NumRowsRational());

                switch (_basisStatusRows[row])
                {
                    case VarStatus.OnLower:
                        _basisStatusCols.Append(VarStatus.OnUpper);
                        break;

                    case VarStatus.OnUpper:
                        _basisStatusCols.Append(VarStatus.OnLower);
                        break;

                    default:
                        _basisStatusCols.Append(_basisStatusRows[row]);
                        break;
                }

                _basisStatusRows[row] = VarStatus.Fixed;
            }

            _rationalLUSolver.Clear();
        }

        _statistics.TransformTime.Stop();

        if (_slackCols.Num > 0)
            spxout.Info1("Added " + _slackCols.Num + " slack columns to transform rows to equality form.\n");
    }

    /// <summary>restores original problem</summary>
    private void UntransformEquality(SolBase<Rational> sol)
    {
        _statistics.TransformTime.Start();

        int numCols = NumColsRational();
        int numOrigCols = NumColsRational() - _slackCols.Num;

        // adjust solution
        if (sol.IsPrimalFeasible())
        {
            for (int i = 0; i < _slackCols.Num; i++)
            {
                int col = numOrigCols + i;
                int row = _slackCols.ColVector(i).Index(0);

                Debug.Assert(row >= 0);
                Debug.Assert(row < NumRowsRational());

                sol._slacks[row] -= sol._primal[col];
            }

            sol._primal.ReDim(numOrigCols);
        }

        if (sol.HasPrimalRay())
            sol._primalRay.ReDim(numOrigCols);

        // adjust basis
        if (_hasBasis)
        {
            for (int i = 0; i < _slackCols.Num; i++)
            {
                int col = numOrigCols + i;
                int row = _slackCols.ColVector(i).Index(0);

                Debug.Assert(row >= 0);
                Debug.Assert(row < NumRowsRational());
                Debug.Assert(_basisStatusRows[row] != VarStatus.Undefined);
                Debug.Assert(_basisStatusRows[row] != VarStatus.Basic || _basisStatusCols[col] != VarStatus.Basic);

                if (_basisStatusRows[row] != VarStatus.Basic)
                {
                    switch (_basisStatusCols[col])
                    {
                        case VarStatus.OnLower:
                            _basisStatusRows[row] = VarStatus.OnUpper;
                            break;

                        case VarStatus.OnUpper:
                            _basisStatusRows[row] = VarStatus.OnLower;
                            break;

                        default:
                            _basisStatusRows[row] = _basisStatusCols[col];
                            break;
                    }
                }
            }

            _basisStatusCols.ReSize(numOrigCols);

            if (_slackCols.Num > 0)
                _rationalLUSolver.Clear();
        }

        // not earlier because of debug message
        if (sol.IsDualFeasible())
            sol._redCost.ReDim(numOrigCols);

        // restore sides and remove slack columns
        for (int i = 0; i < _slackCols.Num; i++)
        {
            int col = numOrigCols + i;
            int row = _slackCols.ColVector(i).Index(0);

            if (UpperRational(col).Sign != 0)
                _rationalLP!.ChangeLhs(row, -UpperRational(col));

            if (LowerRational(col).Sign != 0)
                _rationalLP!.ChangeRhs(row, -LowerRational(col));

            Debug.Assert(_rationalLP!.Lhs(row) == -UpperRational(col));
            Debug.Assert(_rationalLP.Rhs(row) == -LowerRational(col));
            _rowTypes[row] = SwitchRangeType(_colTypes[col]);
        }

        _rationalLP!.RemoveColRange(numOrigCols, numCols - 1);
        _realLP.RemoveColRange(numOrigCols, numCols - 1);
        _colTypes.ReSize(numOrigCols);

        _statistics.TransformTime.Stop();
    }

    /// <summary>transforms LP to unboundedness problem by moving the objective function to the constraints, changing
    /// right-hand side and bounds to zero, and adding an auxiliary variable for the decrease in the objective
    /// function</summary>
    private void TransformUnbounded()
    {
        spxout.Info1("Setting up LP to compute primal unbounded ray.\n");

        _statistics.TransformTime.Start();

        R infty = Num<R>.From(GetRealParam(RealParam.Infty));

        // store bounds
        _unboundedLower.ReDim(NumColsRational());
        _unboundedUpper.ReDim(NumColsRational());

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            if (LowerFinite(_colTypes[c]))
                _unboundedLower[c] = LowerRational(c);

            if (UpperFinite(_colTypes[c]))
                _unboundedUpper[c] = UpperRational(c);
        }

        // store sides
        _unboundedLhs.ReDim(NumRowsRational());
        _unboundedRhs.ReDim(NumRowsRational());

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LowerFinite(_rowTypes[r]))
                _unboundedLhs[r] = LhsRational(r);

            if (UpperFinite(_rowTypes[r]))
                _unboundedRhs[r] = RhsRational(r);
        }

        // make right-hand side zero
        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            Debug.Assert((LhsRational(r) > _rationalNegInfty) == LowerFinite(_rowTypes[r]));

            if (LowerFinite(_rowTypes[r]))
            {
                _rationalLP!.ChangeLhs(r, Rational.Zero);
                _realLP.ChangeLhs(r, R.Zero);
            }
            else if (_realLP.Lhs(r) > -infty)
                _realLP.ChangeLhs(r, -infty);

            Debug.Assert((RhsRational(r) < _rationalPosInfty) == UpperFinite(_rowTypes[r]));

            if (UpperFinite(_rowTypes[r]))
            {
                _rationalLP!.ChangeRhs(r, Rational.Zero);
                _realLP.ChangeRhs(r, R.Zero);
            }
            else if (_realLP.Rhs(r) < infty)
                _realLP.ChangeRhs(r, infty);

            _rowTypes[r] = RangeTypeRational(LhsRational(r), RhsRational(r));
        }

        // transform objective function to constraint and add auxiliary variable
        int numOrigCols = NumColsRational();
        var obj = new DSVectorBase<Rational>(numOrigCols + 1);
        // obj = _rationalLP->maxObj();
        obj.Assign(_rationalLP!.MaxObj());
        obj.Add(numOrigCols, Rational.NegativeOne);
        _rationalLP.AddRow(new LPRowBase<Rational>(Rational.Zero, obj, Rational.Zero));
        _realLP.AddRow(new LPRowBase<R>(R.Zero, NumConvert.SVector<R, Rational>(obj), R.Zero));
        _rowTypes.Append(RangeType.Fixed);

        Debug.Assert(NumColsRational() == numOrigCols + 1);

        // set objective coefficient and bounds for auxiliary variable
        _rationalLP.ChangeMaxObj(numOrigCols, Rational.One);
        _realLP.ChangeMaxObj(numOrigCols, R.One);

        _rationalLP.ChangeBounds(numOrigCols, _rationalNegInfty, Rational.One);
        _realLP.ChangeBounds(numOrigCols, -infty, R.One);
        _colTypes.Append(RangeType.Upper);

        // set objective coefficients to zero and adjust bounds for problem variables
        for (int c = NumColsRational() - 2; c >= 0; c--)
        {
            _rationalLP.ChangeObj(c, Rational.Zero);
            _realLP.ChangeObj(c, R.Zero);

            Debug.Assert((LowerRational(c) > _rationalNegInfty) == LowerFinite(_colTypes[c]));

            if (LowerFinite(_colTypes[c]))
            {
                _rationalLP.ChangeLower(c, Rational.Zero);
                _realLP.ChangeLower(c, R.Zero);
            }
            else if (_realLP.Lower(c) > -infty)
                _realLP.ChangeLower(c, -infty);

            Debug.Assert((UpperRational(c) < _rationalPosInfty) == UpperFinite(_colTypes[c]));

            if (UpperFinite(_colTypes[c]))
            {
                _rationalLP.ChangeUpper(c, Rational.Zero);
                _realLP.ChangeUpper(c, R.Zero);
            }
            else if (_realLP.Upper(c) < infty)
                _realLP.ChangeUpper(c, infty);

            _colTypes[c] = RangeTypeRational(LowerRational(c), UpperRational(c));
        }

        // adjust basis
        if (_hasBasis)
        {
            _basisStatusCols.Append(VarStatus.OnUpper);
            _basisStatusRows.Append(VarStatus.Basic);
            _rationalLUSolver.Clear();
        }

        _statistics.TransformTime.Stop();
    }

    /// <summary>undoes transformation to unboundedness problem</summary>
    private void UntransformUnbounded(SolBase<Rational> sol, bool unbounded)
    {
        _statistics.TransformTime.Start();

        R infty = Num<R>.From(GetRealParam(RealParam.Infty));

        // if the LP is unbounded, the solution of the unboundedness problem is a primal unbounded ray
        int numOrigCols = NumColsRational() - 1;
        int numOrigRows = NumRowsRational() - 1;
        Rational tau = sol._primal[numOrigCols];

        if (unbounded)
        {
            Debug.Assert(tau >= _rationalPosone);

            sol._isPrimalFeasible = false;
            sol._hasPrimalRay = true;
            sol._isDualFeasible = false;
            sol._hasDualFarkas = false;

            if (tau != 1)
                sol._primal.DivAssign(tau);

            sol._primalRay.Assign(sol._primal);
            sol._primalRay.ReDim(numOrigCols);

            _hasBasis = _basisStatusCols[numOrigCols] != VarStatus.Basic && _basisStatusRows[numOrigRows] == VarStatus.Basic;
            _basisStatusCols.ReSize(numOrigCols);
            _basisStatusRows.ReSize(numOrigRows);
        }
        else if (GetBoolParam(BoolParam.TestDualInf) && tau < _rationalFeastol)
        {
            Rational alpha = sol._dual[numOrigRows];

            Debug.Assert(sol._isDualFeasible);
            Debug.Assert(alpha <= _rationalFeastol - _rationalPosone);

            sol._isPrimalFeasible = false;
            sol._hasPrimalRay = false;
            sol._hasDualFarkas = false;

            if (alpha != -1)
            {
                sol._dual.DivAssign(-alpha);
                sol._redCost.DivAssign(-alpha);
            }

            sol._dual.ReDim(numOrigRows);
            sol._redCost.ReDim(numOrigCols);
        }
        else
        {
            sol.Invalidate();
            _hasBasis = false;
            _basisStatusCols.ReSize(numOrigCols);
            _basisStatusCols.ReSize(numOrigRows); // sic (C++ resizes the column statuses twice)
        }

        // recover objective function
        SVectorBase<Rational> objRowVector = _rationalLP!.RowVector(numOrigRows);

        for (int i = objRowVector.Size - 1; i >= 0; i--)
        {
            _rationalLP.ChangeMaxObj(objRowVector.Index(i), objRowVector.Value(i));
            _realLP.ChangeMaxObj(objRowVector.Index(i), ToReal(objRowVector.Value(i)));
        }

        // remove objective function constraint
        _rationalLP.RemoveRow(numOrigRows);
        _realLP.RemoveRow(numOrigRows);
        _rowTypes.ReSize(numOrigRows);

        // remove tau variable
        _rationalLP.RemoveCol(numOrigCols);
        _realLP.RemoveCol(numOrigCols);
        _colTypes.ReSize(numOrigCols);

        // restore original sides
        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LowerFinite(_rowTypes[r]))
            {
                _rationalLP.ChangeLhs(r, _unboundedLhs[r]);
                _realLP.ChangeLhs(r, ToReal(_unboundedLhs[r]));
            }

            if (UpperFinite(_rowTypes[r]))
            {
                _rationalLP.ChangeRhs(r, _unboundedRhs[r]);
                _realLP.ChangeRhs(r, ToReal(_unboundedRhs[r]));
            }

            _rowTypes[r] = RangeTypeRational(LhsRational(r), RhsRational(r));

            Debug.Assert((LhsRational(r) > _rationalNegInfty) == LowerFinite(_rowTypes[r]));
            Debug.Assert((RhsRational(r) < _rationalPosInfty) == UpperFinite(_rowTypes[r]));
            Debug.Assert((LhsReal(r) > -infty) == LowerFinite(_rowTypes[r]));
            Debug.Assert((RhsReal(r) < infty) == UpperFinite(_rowTypes[r]));
        }

        // restore original objective function and bounds
        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            if (LowerFinite(_colTypes[c]))
            {
                _rationalLP.ChangeLower(c, _unboundedLower[c]);
                _realLP.ChangeLower(c, ToReal(_unboundedLower[c]));
            }

            if (UpperFinite(_colTypes[c]))
            {
                _rationalLP.ChangeUpper(c, _unboundedUpper[c]);
                _realLP.ChangeUpper(c, ToReal(_unboundedUpper[c]));
            }

            _colTypes[c] = RangeTypeRational(LowerRational(c), UpperRational(c));

            Debug.Assert((LowerRational(c) > _rationalNegInfty) == LowerFinite(_colTypes[c]));
            Debug.Assert((UpperRational(c) < _rationalPosInfty) == UpperFinite(_colTypes[c]));
            Debug.Assert((LowerReal(c) > -infty) == LowerFinite(_colTypes[c]));
            Debug.Assert((UpperReal(c) < infty) == UpperFinite(_colTypes[c]));
        }

        // invalidate rational basis factorization
        _rationalLUSolver.Clear();

        _statistics.TransformTime.Stop();
    }

    /// <summary>store basis</summary>
    private void StoreBasis()
    {
        Debug.Assert(!_storedBasis);

        if (_hasBasis)
        {
            _storedBasis = true;
            _storedBasisStatusCols.Assign(_basisStatusCols);
            _storedBasisStatusRows.Assign(_basisStatusRows);
        }
        else
            _storedBasis = false;
    }

    /// <summary>restore basis</summary>
    private void RestoreBasis()
    {
        if (_storedBasis)
        {
            _hasBasis = true;
            _basisStatusCols.Assign(_storedBasisStatusCols);
            _basisStatusRows.Assign(_storedBasisStatusRows);
            _storedBasis = false;
        }
    }

    /// <summary>shifts one row of the feasibility problem by shiftValue = colValue * bound</summary>
    private void ShiftRowForFeasibility(int r, Rational shiftValue)
    {
        Debug.Assert((LhsRational(r) > _rationalNegInfty) == LowerFinite(_rowTypes[r]));
        Debug.Assert((RhsRational(r) < _rationalPosInfty) == UpperFinite(_rowTypes[r]));

        if (LowerFinite(_rowTypes[r]) && UpperFinite(_rowTypes[r]))
        {
            Rational shiftValue2 = LhsRational(r);
            shiftValue2 -= shiftValue;
            _rationalLP!.ChangeLhs(r, shiftValue2);
            _realLP.ChangeLhs(r, ToReal(shiftValue2));

            shiftValue -= RhsRational(r);
            shiftValue = -shiftValue;
            _rationalLP.ChangeRhs(r, shiftValue);
            _realLP.ChangeRhs(r, ToReal(shiftValue));
        }
        else if (LowerFinite(_rowTypes[r]))
        {
            shiftValue -= LhsRational(r);
            shiftValue = -shiftValue;
            _rationalLP!.ChangeLhs(r, shiftValue);
            _realLP.ChangeLhs(r, ToReal(shiftValue));
        }
        else if (UpperFinite(_rowTypes[r]))
        {
            shiftValue -= RhsRational(r);
            shiftValue = -shiftValue;
            _rationalLP!.ChangeRhs(r, shiftValue);
            _realLP.ChangeRhs(r, ToReal(shiftValue));
        }
    }

    /// <summary>transforms LP to feasibility problem by removing the objective function, shifting variables, and
    /// homogenizing the right-hand side</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void TransformFeasibility()
    {
        spxout.Info1("Setting up LP to test for feasibility.\n");

        _statistics.TransformTime.Start();

        R infty = Num<R>.From(GetRealParam(RealParam.Infty));

        // store objective function
        _feasObj.ReDim(NumColsRational());

        for (int c = NumColsRational() - 1; c >= 0; c--)
            _feasObj[c] = _rationalLP!.MaxObj(c);

        // store bounds
        _feasLower.ReDim(NumColsRational());
        _feasUpper.ReDim(NumColsRational());

        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            if (LowerFinite(_colTypes[c]))
                _feasLower[c] = LowerRational(c);

            if (UpperFinite(_colTypes[c]))
                _feasUpper[c] = UpperRational(c);
        }

        // store sides
        _feasLhs.ReDim(NumRowsRational());
        _feasRhs.ReDim(NumRowsRational());

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LowerFinite(_rowTypes[r]))
                _feasLhs[r] = LhsRational(r);

            if (UpperFinite(_rowTypes[r]))
                _feasRhs[r] = RhsRational(r);
        }

        // set objective coefficients to zero; shift primal space such as to guarantee that the zero solution is
        // within the bounds
        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            _rationalLP!.ChangeMaxObj(c, Rational.Zero);
            _realLP.ChangeMaxObj(c, R.Zero);

            if (LowerRational(c) > 0)
            {
                SVectorBase<Rational> colVector = ColVectorRational(c);

                for (int i = 0; i < colVector.Size; i++)
                {
                    Rational shiftValue = colVector.Value(i);
                    shiftValue *= LowerRational(c);
                    ShiftRowForFeasibility(colVector.Index(i), shiftValue);
                }

                Debug.Assert((UpperRational(c) < _rationalPosInfty) == UpperFinite(_colTypes[c]));

                if (UpperFinite(_colTypes[c]))
                {
                    _rationalLP.ChangeBounds(c, Rational.Zero, UpperRational(c) - LowerRational(c));
                    _realLP.ChangeBounds(c, R.Zero, ToReal(UpperRational(c)));
                }
                else if (_realLP.Upper(c) < infty)
                {
                    _rationalLP.ChangeLower(c, Rational.Zero);
                    _realLP.ChangeBounds(c, R.Zero, infty);
                }
                else
                {
                    _rationalLP.ChangeLower(c, Rational.Zero);
                    _realLP.ChangeLower(c, R.Zero);
                }
            }
            else if (UpperRational(c) < 0)
            {
                SVectorBase<Rational> colVector = ColVectorRational(c);

                for (int i = 0; i < colVector.Size; i++)
                {
                    Rational shiftValue = colVector.Value(i);
                    shiftValue *= UpperRational(c);
                    ShiftRowForFeasibility(colVector.Index(i), shiftValue);
                }

                Debug.Assert((LowerRational(c) > _rationalNegInfty) == LowerFinite(_colTypes[c]));

                if (LowerFinite(_colTypes[c]))
                {
                    _rationalLP.ChangeBounds(c, LowerRational(c) - UpperRational(c), Rational.Zero);
                    _realLP.ChangeBounds(c, ToReal(LowerRational(c)), R.Zero);
                }
                else if (_realLP.Lower(c) > -infty)
                {
                    _rationalLP.ChangeUpper(c, Rational.Zero);
                    _realLP.ChangeBounds(c, -infty, R.Zero);
                }
                else
                {
                    _rationalLP.ChangeUpper(c, Rational.Zero);
                    _realLP.ChangeUpper(c, R.Zero);
                }
            }
            else
            {
                if (LowerFinite(_colTypes[c]))
                    _realLP.ChangeLower(c, ToReal(LowerRational(c)));
                else if (_realLP.Lower(c) > -infty)
                    _realLP.ChangeLower(c, -infty);

                if (UpperFinite(_colTypes[c]))
                    _realLP.ChangeUpper(c, ToReal(UpperRational(c)));
                else if (_realLP.Upper(c) < infty)
                    _realLP.ChangeUpper(c, infty);
            }

            Debug.Assert(LowerReal(c) <= UpperReal(c));
        }

        // homogenize sides
        _tauColVector.Clear();

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LhsRational(r) > 0)
            {
                _tauColVector.Add(r, LhsRational(r));
                Debug.Assert((RhsRational(r) < _rationalPosInfty) == UpperFinite(_rowTypes[r]));

                if (UpperFinite(_rowTypes[r]))
                {
                    _rationalLP!.ChangeRange(r, Rational.Zero, RhsRational(r) - LhsRational(r));
                    _realLP.ChangeRange(r, R.Zero, ToReal(RhsRational(r)));
                }
                else
                {
                    _rationalLP!.ChangeLhs(r, Rational.Zero);
                    _realLP.ChangeLhs(r, R.Zero);

                    if (_realLP.Rhs(r) < infty)
                        _realLP.ChangeRhs(r, infty);
                }
            }
            else if (RhsRational(r) < 0)
            {
                _tauColVector.Add(r, RhsRational(r));
                Debug.Assert((LhsRational(r) > _rationalNegInfty) == LowerFinite(_rowTypes[r]));

                if (LowerFinite(_rowTypes[r]))
                {
                    _rationalLP!.ChangeRange(r, LhsRational(r) - RhsRational(r), Rational.Zero);
                    _realLP.ChangeRange(r, ToReal(LhsRational(r)), R.Zero);
                }
                else
                {
                    _rationalLP!.ChangeRhs(r, Rational.Zero);
                    _realLP.ChangeRhs(r, R.Zero);

                    if (_realLP.Lhs(r) > -infty)
                        _realLP.ChangeLhs(r, -infty);
                }
            }
            else
            {
                if (LowerFinite(_rowTypes[r]))
                    _realLP.ChangeLhs(r, ToReal(LhsRational(r)));
                else if (_realLP.Lhs(r) > -infty)
                    _realLP.ChangeLhs(r, -infty);

                if (UpperFinite(_rowTypes[r]))
                    _realLP.ChangeRhs(r, ToReal(RhsRational(r)));
                else if (_realLP.Rhs(r) < infty)
                    _realLP.ChangeRhs(r, infty);
            }
        }

        if (_tauColVector.Size == 0)
            spxout.Info3("LP is trivially feasible.\n");

        // add artificial column
        _tauColVector.MulAssign(Rational.NegativeOne);
        bool maximize = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;
        _rationalLP!.AddCol(out SPxColId id,
            new LPColBase<Rational>(maximize ? _rationalPosone : _rationalNegone, _tauColVector, Rational.One, Rational.Zero));
        _realLP.AddCol(out id,
            new LPColBase<R>(maximize ? R.One : -R.One, NumConvert.SVector<R, Rational>(_tauColVector), R.One, R.Zero));
        _colTypes.Append(RangeType.Boxed);

        // adjust basis
        if (_hasBasis)
            _basisStatusCols.Append(VarStatus.OnUpper);

        // invalidate rational basis factorization
        _rationalLUSolver.Clear();

        _statistics.TransformTime.Stop();
    }

    /// <summary>undoes transformation to feasibility problem</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void UntransformFeasibility(SolBase<Rational> sol, bool infeasible)
    {
        _statistics.TransformTime.Start();

        R infty = Num<R>.From(GetRealParam(RealParam.Infty));

        int numOrigCols = NumColsRational() - 1;

        // adjust solution and basis
        if (infeasible)
        {
            Debug.Assert(sol._isDualFeasible);
            Debug.Assert(sol._primal[numOrigCols] < 1);

            sol._isPrimalFeasible = false;
            sol._hasPrimalRay = false;
            sol._isDualFeasible = false;
            sol._hasDualFarkas = true;

            sol._dualFarkas.Assign(sol._dual);

            _hasBasis = false;
            _basisStatusCols.ReSize(numOrigCols);
        }
        else if (sol._isPrimalFeasible)
        {
            Debug.Assert(sol._primal[numOrigCols] >= 1);

            sol._hasPrimalRay = false;
            sol._isDualFeasible = false;
            sol._hasDualFarkas = false;

            if (sol._primal[numOrigCols] != 1)
            {
                sol._slacks.DivAssign(sol._primal[numOrigCols]);

                for (int i = 0; i < numOrigCols; i++)
                    sol._primal[i] /= sol._primal[numOrigCols];

                sol._primal[numOrigCols] = Rational.One;
            }

            sol._primal.ReDim(numOrigCols);
            sol._slacks.MinusAssign(_rationalLP!.ColVector(numOrigCols));

            _hasBasis = _basisStatusCols[numOrigCols] != VarStatus.Basic;
            _basisStatusCols.ReSize(numOrigCols);
        }
        else
        {
            _hasBasis = false;
            _basisStatusCols.ReSize(numOrigCols);
        }

        // restore right-hand side
        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            if (LowerFinite(_rowTypes[r]))
            {
                _rationalLP!.ChangeLhs(r, _feasLhs[r]);
                _realLP.ChangeLhs(r, ToReal(_feasLhs[r]));
            }
            else if (_realLP.Lhs(r) > -infty)
                _realLP.ChangeLhs(r, -infty);

            if (UpperFinite(_rowTypes[r]))
            {
                _rationalLP!.ChangeRhs(r, _feasRhs[r]);
                _realLP.ChangeRhs(r, ToReal(_feasRhs[r]));
            }
            else if (_realLP.Rhs(r) < infty)
                _realLP.ChangeRhs(r, infty);

            Debug.Assert(LhsReal(r) <= RhsReal(r));
        }

        // unshift primal space and restore objective coefficients
        Rational shiftValue = Rational.Zero;

        for (int c = numOrigCols - 1; c >= 0; c--)
        {
            bool shifted = (LowerFinite(_colTypes[c]) && _feasLower[c] > 0) || (UpperFinite(_colTypes[c]) && _feasUpper[c] < 0);

            if (shifted)
            {
                if (LowerFinite(_colTypes[c]))
                {
                    shiftValue = _feasLower[c];
                    shiftValue -= LowerRational(c);
                }
                else if (UpperFinite(_colTypes[c]))
                {
                    shiftValue = _feasUpper[c];
                    shiftValue -= UpperRational(c);
                }

                if (sol._isPrimalFeasible)
                {
                    sol._primal[c] += shiftValue;
                    sol._slacks.MultAdd(shiftValue, _rationalLP!.ColVector(c));
                }
            }

            if (LowerFinite(_colTypes[c]))
            {
                if (shifted)
                    _rationalLP!.ChangeLower(c, _feasLower[c]);

                _realLP.ChangeLower(c, ToReal(_feasLower[c]));
            }
            else if (_realLP.Lower(c) > -infty)
                _realLP.ChangeLower(c, -infty);

            if (UpperFinite(_colTypes[c]))
            {
                if (shifted)
                    _rationalLP!.ChangeUpper(c, _feasUpper[c]);

                _realLP.ChangeUpper(c, ToReal(UpperRational(c)));
            }
            else if (_realLP.Upper(c) < infty)
                _realLP.ChangeUpper(c, infty);

            _rationalLP!.ChangeMaxObj(c, _feasObj[c]);
            _realLP.ChangeMaxObj(c, ToReal(_feasObj[c]));

            Debug.Assert(LowerReal(c) <= UpperReal(c));
        }

        // remove last column
        _rationalLP!.RemoveCol(numOrigCols);
        _realLP.RemoveCol(numOrigCols);
        _colTypes.ReSize(numOrigCols);

        // invalidate rational basis factorization
        _rationalLUSolver.Clear();

        _statistics.TransformTime.Stop();
    }

    /// <summary>solves real LP during iterative refinement</summary>
    private SPxSolverStatus SolveRealForRational(bool fromscratch, VectorBase<R> primal, VectorBase<R> dual,
        DataArray<VarStatus> basisStatusRows, DataArray<VarStatus> basisStatusCols)
    {
        Debug.Assert(IsConsistent());
        Debug.Assert(_solver.NRows == NumRowsRational());
        Debug.Assert(_solver.NCols == NumColsRational());
        Debug.Assert(primal.Dim == NumColsRational());
        Debug.Assert(dual.Dim == NumRowsRational());

        SPxSolverStatus result = SPxSolverStatus.Unknown;

        // only use the simplifier and scaler when solving from scratch or without a basis
        if (fromscratch || !_hasBasis)
            EnableSimplifierAndScaler();
        else
            DisableSimplifierAndScaler();

        // start timing
        if (fromscratch)
            _solver.ReLoad();

        // store original lp
        _statistics.SyncTime.Start();

        SPxLPBase<Rational>? rationalLP = null;

        if (_simplifier != null || _scaler != null)
            rationalLP = SPxLPBase<Rational>.From(_solver);

        // with simplifier or scaler the rational factorization is invalid
        if (_simplifier != null || _scaler != null || fromscratch)
            _rationalLUSolver.Clear();

        _statistics.SyncTime.Stop();

        try
        {
            // apply problem simplification
            SimplifierResult simplificationStatus = SimplifierResult.Okay;

            // save previous number of iterations
            int oldIterations = _statistics.Iterations;

            if (_simplifier != null)
            {
                // do not remove bounds of boxed variables or sides of ranged rows if bound flipping is used
                bool keepbounds = GetIntParam(IntParam.RatioTester) == SoPlexConst.RatiotesterBoundFlipping;
                double remainingTime = _solver.GetMaxTime() - _solver.Time();
                simplificationStatus = _simplifier.Simplify(_solver, remainingTime, keepbounds, _solver.Random.Seed);
            }

            // apply scaling after the simplification
            if (_scaler != null && simplificationStatus == SimplifierResult.Okay)
                _scaler.Scale(_solver, false);

            // run the simplex method if problem has not been solved by the simplifier
            if (simplificationStatus == SimplifierResult.Okay)
            {
                if (spxout.Begin(SPxOut.Verbosity.Info1, out var old1))
                {
                    spxout.Out.Endl();
                    spxout.End(old1);
                }

                SolveRealLPAndRecordStatistics(null);

                if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
                {
                    spxout.Out.Endl();
                    spxout.End(old2);
                }
            }

            // check the result and run again without preprocessing if necessary
            if (simplificationStatus == SimplifierResult.Infeasible)
                result = SPxSolverStatus.Infeasible;
            else if (simplificationStatus == SimplifierResult.DualInfeasible)
                result = SPxSolverStatus.INForUNBD;
            else if (simplificationStatus == SimplifierResult.Unbounded)
                result = SPxSolverStatus.Unbounded;
            else if (simplificationStatus == SimplifierResult.Vanished || simplificationStatus == SimplifierResult.Okay)
            {
                result = simplificationStatus == SimplifierResult.Vanished ? SPxSolverStatus.Optimal : _solver.Status();

                switch (result)
                {
                    case SPxSolverStatus.Optimal:
                        if (_simplifier != null)
                        {
                            Debug.Assert(!_simplifier.IsUnsimplified());

                            bool vanished = simplificationStatus == SimplifierResult.Vanished;

                            // get solution vectors for transformed problem
                            var tmpPrimal = new VectorBase<R>(vanished ? 0 : _solver.NCols);
                            var tmpSlacks = new VectorBase<R>(vanished ? 0 : _solver.NRows);
                            var tmpDual = new VectorBase<R>(vanished ? 0 : _solver.NRows);
                            var tmpRedCost = new VectorBase<R>(vanished ? 0 : _solver.NCols);

                            if (!vanished)
                            {
                                Debug.Assert(_solver.Status() == SPxSolverStatus.Optimal);

                                _solver.GetPrimalSol(tmpPrimal);
                                _solver.GetSlacks(tmpSlacks);
                                _solver.GetDualSol(tmpDual);
                                _solver.GetRedCostSol(tmpRedCost);

                                // unscale vectors
                                if (_scaler != null)
                                {
                                    _scaler.UnscalePrimal(_solver, tmpPrimal);
                                    _scaler.UnscaleSlacks(_solver, tmpSlacks);
                                    _scaler.UnscaleDual(_solver, tmpDual);
                                    _scaler.UnscaleRedCost(_solver, tmpRedCost);
                                }

                                // get basis of transformed problem
                                basisStatusRows.ReSize(_solver.NRows);
                                basisStatusCols.ReSize(_solver.NCols);
                                _solver.GetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan(), basisStatusRows.Size, basisStatusCols.Size);
                            }

                            try
                            {
                                _simplifier.Unsimplify(tmpPrimal, tmpDual, tmpSlacks, tmpRedCost, basisStatusRows.AsSpan(), basisStatusCols.AsSpan());
                            }
                            catch (SPxInternalCodeException)
                            {
                                throw new SPxInternalCodeException("Error storing the basis");
                            }

                            basisStatusRows.ReSize(NumRowsRational());
                            basisStatusCols.ReSize(NumColsRational());
                            _simplifier.GetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan(), basisStatusRows.Size, basisStatusCols.Size);
                            _hasBasis = true;

                            primal.Assign(_simplifier.UnsimplifiedPrimal());
                            dual.Assign(_simplifier.UnsimplifiedDual());
                        }
                        else
                        {
                            _solver.GetPrimalSol(primal);
                            _solver.GetDualSol(dual);

                            // unscale vectors
                            if (_scaler != null)
                            {
                                _scaler.UnscalePrimal(_solver, primal);
                                _scaler.UnscaleDual(_solver, dual);
                            }

                            // get basis of transformed problem
                            basisStatusRows.ReSize(_solver.NRows);
                            basisStatusCols.ReSize(_solver.NCols);
                            _solver.GetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan(), basisStatusRows.Size, basisStatusCols.Size);
                            _hasBasis = true;
                        }

                        if (oldIterations < _statistics.Iterations || _oldBasisStatusRows.Size != basisStatusRows.Size
                            || _oldBasisStatusCols.Size != basisStatusCols.Size)
                            StoreBasisAsOldBasis(basisStatusRows, basisStatusCols);

                        break;

                    case SPxSolverStatus.AbortCycling:
                        // if the cycling solution is accepted, we compute the solution vectors
                        if (_simplifier == null && GetBoolParam(BoolParam.AcceptCycling))
                        {
                            _solver.GetPrimalSol(primal);
                            _solver.GetDualSol(dual);

                            if (_scaler != null)
                            {
                                _scaler.UnscalePrimal(_solver, primal);
                                _scaler.UnscaleDual(_solver, dual);
                            }
                        }

                        break;

                    case SPxSolverStatus.AbortTime:
                    case SPxSolverStatus.AbortIter:
                    case SPxSolverStatus.AbortValue:
                    case SPxSolverStatus.Regular:
                    case SPxSolverStatus.Running:
                    case SPxSolverStatus.Unbounded:
                        _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;

                        if (_hasBasis && _simplifier == null)
                        {
                            basisStatusRows.ReSize(_solver.NRows);
                            basisStatusCols.ReSize(_solver.NCols);
                            _solver.GetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan(), basisStatusRows.Size, basisStatusCols.Size);

                            if (oldIterations < _statistics.Iterations || _oldBasisStatusRows.Size != basisStatusRows.Size
                                || _oldBasisStatusCols.Size != basisStatusCols.Size)
                                StoreBasisAsOldBasis(basisStatusRows, basisStatusCols);
                        }
                        else
                        {
                            _hasBasis = false;
                            _rationalLUSolver.Clear();
                        }

                        break;

                    case SPxSolverStatus.Infeasible:
                        // if simplifier is active we can currently not return a Farkas ray or basis
                        if (_simplifier != null)
                        {
                            _hasBasis = false;
                            _rationalLUSolver.Clear();
                            break;
                        }

                        // return Farkas ray as dual solution
                        _solver.GetDualfarkas(dual);

                        // unscale vectors
                        if (_scaler != null)
                            _scaler.UnscaleDual(_solver, dual);

                        // if the original problem is not in the solver because of scaling, we also need to store
                        // the basis
                        basisStatusRows.ReSize(_solver.NRows);
                        basisStatusCols.ReSize(_solver.NCols);
                        _solver.GetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan(), basisStatusRows.Size, basisStatusCols.Size);
                        _hasBasis = true;

                        if (oldIterations < _statistics.Iterations || _oldBasisStatusRows.Size != basisStatusRows.Size
                            || _oldBasisStatusCols.Size != basisStatusCols.Size)
                            StoreBasisAsOldBasis(basisStatusRows, basisStatusCols);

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
            result = SPxSolverStatus.Error;
            _hasBasis = false;
            _rationalLUSolver.Clear();
        }

        // restore original LP if necessary
        if (_simplifier != null || _scaler != null)
        {
            Debug.Assert(rationalLP != null);
            _solver.LoadLP(SPxLPBase<R>.From(rationalLP!));

            if (_hasBasis)
                _solver.SetBasis(basisStatusRows.AsSpan(), basisStatusCols.AsSpan());
        }

        return result;
    }

    /// <summary>solves real LP with recovery mechanism</summary>
    private SPxSolverStatus SolveRealStable(bool acceptUnbounded, bool acceptInfeasible, VectorBase<R> primal, VectorBase<R> dual,
        DataArray<VarStatus> basisStatusRows, DataArray<VarStatus> basisStatusCols, bool forceNoSimplifier = false)
    {
        SPxSolverStatus result;

        bool fromScratch = false;
        bool solved;
        bool solvedFromScratch = false;
        bool initialSolve = true;
        bool increasedMarkowitz = false;
        bool relaxedTolerances = false;
        bool tightenedTolerances = false;
        bool switchedScaler = false;
        bool switchedSimplifier = false;
        bool switchedRatiotester = false;
        bool switchedPricer = false;
        bool turnedoffPre = false;

        R markowitz = _slufactor.Markowitz();
        int ratiotester = GetIntParam(IntParam.RatioTester);
        int pricer = GetIntParam(IntParam.Pricer);
        int simplifier = GetIntParam(IntParam.Simplifier);
        int scaler = GetIntParam(IntParam.Scaler);
        int type = GetIntParam(IntParam.Algorithm);

        if (forceNoSimplifier)
            SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

        while (true)
        {
            result = SolveRealForRational(fromScratch, primal, dual, basisStatusRows, basisStatusCols);

            solved = result == SPxSolverStatus.Optimal
                     || (result == SPxSolverStatus.Infeasible && acceptInfeasible)
                     || (result == SPxSolverStatus.Unbounded && acceptUnbounded);

            if (solved || result == SPxSolverStatus.AbortTime || result == SPxSolverStatus.AbortIter)
                break;

            if (initialSolve)
            {
                spxout.Info1("Numerical troubles during floating-point solve.\n");
                initialSolve = false;
            }

            if (!turnedoffPre
                && (GetIntParam(IntParam.Simplifier) != SoPlexConst.SimplifierOff
                    || GetIntParam(IntParam.Scaler) != SoPlexConst.ScalerOff))
            {
                spxout.Info1("Turning off preprocessing.\n");

                turnedoffPre = true;

                SetIntParam(IntParam.Scaler, SoPlexConst.ScalerOff);
                SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

                fromScratch = true;
                solvedFromScratch = true;
                continue;
            }

            SetIntParam(IntParam.Scaler, scaler);
            SetIntParam(IntParam.Simplifier, simplifier);

            if (!increasedMarkowitz)
            {
                spxout.Info1("Increasing Markowitz threshold.\n");

                _slufactor.SetMarkowitz(Num<R>.From(0.9));
                increasedMarkowitz = true;

                try
                {
                    _solver.Factorize();
                    continue;
                }
                catch (Exception e) when (e is not OutOfMemoryException)
                {
                    // factorization failed
                }
            }

            if (!solvedFromScratch)
            {
                spxout.Info1("Solving from scratch.\n");

                fromScratch = true;
                solvedFromScratch = true;
                continue;
            }

            SetIntParam(IntParam.RatioTester, ratiotester);
            SetIntParam(IntParam.Pricer, pricer);

            if (!switchedScaler)
            {
                spxout.Info1("Switching scaling.\n");

                if (scaler == SoPlexConst.ScalerOff)
                    SetIntParam(IntParam.Scaler, SoPlexConst.ScalerBiequi);
                else
                    SetIntParam(IntParam.Scaler, SoPlexConst.ScalerOff);

                fromScratch = true;
                solvedFromScratch = true;
                switchedScaler = true;
                continue;
            }

            if (!switchedSimplifier && !forceNoSimplifier)
            {
                spxout.Info1("Switching simplification.\n");

                if (simplifier == SoPlexConst.SimplifierOff)
                    SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierInternal);
                else
                    SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

                fromScratch = true;
                solvedFromScratch = true;
                switchedSimplifier = true;
                continue;
            }

            SetIntParam(IntParam.Simplifier, SoPlexConst.SimplifierOff);

            if (!relaxedTolerances)
            {
                spxout.Info1("Relaxing tolerances.\n");

                SetIntParam(IntParam.Algorithm, SoPlexConst.AlgorithmPrimal);

                if (_solver.EnterTol() > Num<R>.From(1e-6))
                    _solver.ScaleEntertol(Num<R>.From(1e-3) / _solver.EnterTol());
                else
                    _solver.ScaleEntertol(Num<R>.From(1e3));

                if (_solver.LeaveTol() > Num<R>.From(1e-6))
                    _solver.ScaleLeavetol(Num<R>.From(1e-3) / _solver.LeaveTol());
                else
                    _solver.ScaleLeavetol(Num<R>.From(1e3));

                relaxedTolerances = _solver.EnterTol() >= Num<R>.From(1e-3);
                solvedFromScratch = false;
                continue;
            }

            if (!tightenedTolerances && result != SPxSolverStatus.Infeasible)
            {
                spxout.Info1("Tightening tolerances.\n");

                SetIntParam(IntParam.Algorithm, SoPlexConst.AlgorithmDual);

                if (_solver.EnterTol() < Num<R>.From(1e-6))
                    _solver.ScaleEntertol(Num<R>.From(1e-9) / _solver.EnterTol());
                else
                    _solver.ScaleEntertol(Num<R>.From(1e-3));

                tightenedTolerances = _solver.EnterTol() <= Num<R>.From(1e-9);
                solvedFromScratch = false;
                continue;
            }

            SetIntParam(IntParam.Algorithm, type);

            if (!switchedRatiotester)
            {
                spxout.Info1("Switching ratio test.\n");

                _solver.SetType(_solver.Type == SimplexType.Leave ? SimplexType.Enter : SimplexType.Leave);

                if (!ReferenceEquals(_solver.RatioTester(), _ratiotesterTextbook))
                    SetIntParam(IntParam.RatioTester, SoPlexConst.RatiotesterTextbook);
                else
                    SetIntParam(IntParam.RatioTester, SoPlexConst.RatiotesterFast);

                switchedRatiotester = true;
                solvedFromScratch = false;
                continue;
            }

            if (!switchedPricer)
            {
                spxout.Info1("Switching pricer.\n");

                _solver.SetType(_solver.Type == SimplexType.Leave ? SimplexType.Enter : SimplexType.Leave);

                if (!ReferenceEquals(_solver.GetPricer(), _pricerDevex))
                    SetIntParam(IntParam.Pricer, SoPlexConst.PricerDevex);
                else
                    SetIntParam(IntParam.Pricer, SoPlexConst.PricerSteep);

                switchedPricer = true;
                solvedFromScratch = false;
                continue;
            }

            spxout.Info1("Giving up.\n");

            break;
        }

        _slufactor.SetMarkowitz(markowitz);
        SetIntParam(IntParam.RatioTester, ratiotester);
        SetIntParam(IntParam.Pricer, pricer);
        SetIntParam(IntParam.Simplifier, simplifier);
        SetIntParam(IntParam.Scaler, scaler);
        SetIntParam(IntParam.Algorithm, type);

        return result;
    }

    /// <summary>computes rational inverse of basis matrix as defined by _rationalLUSolverBind</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeBasisInverseRationalInternal()
    {
        Debug.Assert(_rationalLUSolver.Status() == SLinSolverStatus.Unloaded || _rationalLUSolver.Status() == SLinSolverStatus.Time);

        int matrixdim = NumRowsRational();
        Debug.Assert(_rationalLUSolverBind.Size == matrixdim);

        var matrix = new SVectorBase<Rational>[matrixdim];
        _rationalLUSolverBind.ReSize(matrixdim);

        for (int i = 0; i < matrixdim; i++)
        {
            if (_rationalLUSolverBind[i] >= 0)
            {
                Debug.Assert(_rationalLUSolverBind[i] < NumColsRational());
                matrix[i] = ColVectorRational(_rationalLUSolverBind[i]);
            }
            else
            {
                Debug.Assert(-1 - _rationalLUSolverBind[i] >= 0);
                Debug.Assert(-1 - _rationalLUSolverBind[i] < NumRowsRational());
                matrix[i] = UnitVectorRational(-1 - _rationalLUSolverBind[i]);
            }
        }

        // load and factorize rational basis matrix
        if (GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty))
            _rationalLUSolver.SetTimeLimit(GetRealParam(RealParam.TimeLimit) - _statistics.SolvingTime.Time());
        else
            _rationalLUSolver.SetTimeLimit(-1.0);

        _rationalLUSolver.Load(matrix, matrixdim);

        // record statistics
        _statistics.LuFactorizationTimeRational += _rationalLUSolver.GetFactorTime();
        _statistics.LuFactorizationsRational += _rationalLUSolver.GetFactorCount();
        _rationalLUSolver.ResetCounters();

        if (_rationalLUSolver.Status() == SLinSolverStatus.Time)
            spxout.Info2("Rational factorization hit time limit.\n");
        else if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            spxout.Info1("Error performing rational LU factorization.\n");
    }

    /// <summary>factorizes rational basis matrix in column representation</summary>
    private void FactorizeColumnRational(SolBase<Rational> sol, DataArray<VarStatus> basisStatusRows, DataArray<VarStatus> basisStatusCols,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error, out bool optimal)
        => FactorizeColumnRational(sol, basisStatusRows, basisStatusCols, ref stoppedTime, ref stoppedIter, ref error, out optimal,
            GetBoolParam(BoolParam.RatFacJump));

    /// <summary>factorizes rational basis matrix in column representation</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void FactorizeColumnRational(SolBase<Rational> sol, DataArray<VarStatus> basisStatusRows, DataArray<VarStatus> basisStatusCols,
        ref bool stoppedTime, ref bool stoppedIter, ref bool error, out bool optimal, bool forceSolutionUpdate)
    {
        // start rational solving time
        _statistics.RationalTime.Start();

        stoppedTime = false;
        stoppedIter = false;
        error = false;
        optimal = false;

        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;
        int matrixdim = NumRowsRational();
        bool loadMatrix = _rationalLUSolver.Status() == SLinSolverStatus.Unloaded || _rationalLUSolver.Status() == SLinSolverStatus.Time;
        int numBasicRows;

        Debug.Assert(loadMatrix || matrixdim == _rationalLUSolver.Dim());
        Debug.Assert(loadMatrix || matrixdim == _rationalLUSolverBind.Size);

        if (!loadMatrix && (matrixdim != _rationalLUSolver.Dim() || matrixdim != _rationalLUSolverBind.Size))
        {
            spxout.Warning("Warning: dimensioning error in rational matrix factorization (recovered).\n");
            loadMatrix = true;
        }

        _workSol._primal.ReDim(matrixdim);
        _workSol._slacks.ReDim(matrixdim);
        _workSol._dual.ReDim(matrixdim);
        _workSol._redCost.ReDim(NumColsRational() > matrixdim ? NumColsRational() : matrixdim);

        if (loadMatrix)
            _rationalLUSolverBind.ReSize(matrixdim);

        VectorBase<Rational> basicPrimalRhs = _workSol._slacks;
        VectorBase<Rational> basicDualRhs = _workSol._redCost;
        VectorBase<Rational> basicPrimal = _workSol._primal;
        VectorBase<Rational> basicDual = _workSol._dual;

        Rational violation;
        Rational primalViolation;
        Rational dualViolation;
        bool primalFeasible;
        bool dualFeasible;

        Debug.Assert(basisStatusCols.Size == NumColsRational());
        Debug.Assert(basisStatusRows.Size == NumRowsRational());

        int j = 0;

        for (int i = 0; i < basisStatusRows.Size; i++)
        {
            if (basisStatusRows[i] == VarStatus.Basic && j < matrixdim)
            {
                basicPrimalRhs[i] = Rational.Zero;
                basicDualRhs[j] = Rational.Zero;

                if (loadMatrix)
                    _rationalLUSolverBind[j] = -1 - i;

                j++;
            }
            else if (basisStatusRows[i] == VarStatus.OnLower)
                basicPrimalRhs[i] = LhsRational(i);
            else if (basisStatusRows[i] == VarStatus.OnUpper)
                basicPrimalRhs[i] = RhsRational(i);
            else if (basisStatusRows[i] == VarStatus.Zero)
                basicPrimalRhs[i] = Rational.Zero;
            else if (basisStatusRows[i] == VarStatus.Fixed)
            {
                Debug.Assert(LhsRational(i) == RhsRational(i));
                basicPrimalRhs[i] = LhsRational(i);
            }
            else if (basisStatusRows[i] == VarStatus.Undefined)
            {
                spxout.Info1("Undefined basis status of row in rational factorization.\n");
                error = true;
                goto Terminate;
            }
            else
            {
                Debug.Assert(basisStatusRows[i] == VarStatus.Basic);
                spxout.Info1("Too many basic rows in rational factorization.\n");
                error = true;
                goto Terminate;
            }
        }

        numBasicRows = j;

        for (int i = 0; i < basisStatusCols.Size; i++)
        {
            if (basisStatusCols[i] == VarStatus.Basic && j < matrixdim)
            {
                basicDualRhs[j] = ObjRational(i);

                if (loadMatrix)
                    _rationalLUSolverBind[j] = i;

                j++;
            }
            else if (basisStatusCols[i] == VarStatus.OnLower)
                basicPrimalRhs.MultAdd(-LowerRational(i), ColVectorRational(i));
            else if (basisStatusCols[i] == VarStatus.OnUpper)
                basicPrimalRhs.MultAdd(-UpperRational(i), ColVectorRational(i));
            else if (basisStatusCols[i] == VarStatus.Zero)
            {
            }
            else if (basisStatusCols[i] == VarStatus.Fixed)
            {
                Debug.Assert(LowerRational(i) == UpperRational(i));
                basicPrimalRhs.MultAdd(-LowerRational(i), ColVectorRational(i));
            }
            else if (basisStatusCols[i] == VarStatus.Undefined)
            {
                spxout.Info1("Undefined basis status of column in rational factorization.\n");
                error = true;
                goto Terminate;
            }
            else
            {
                Debug.Assert(basisStatusCols[i] == VarStatus.Basic);
                spxout.Info1("Too many basic columns in rational factorization.\n");
                error = true;
                goto Terminate;
            }
        }

        if (j != matrixdim)
        {
            spxout.Info1("Too few basic entries in rational factorization.\n");
            error = true;
            goto Terminate;
        }

        // load and factorize rational basis matrix
        if (loadMatrix)
            ComputeBasisInverseRationalInternal();

        if (_rationalLUSolver.Status() == SLinSolverStatus.Time)
        {
            stoppedTime = true;
            return;
        }
        else if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
        {
            error = true;
            return;
        }

        Debug.Assert(_rationalLUSolver.Status() == SLinSolverStatus.OK);

        // solve for primal solution
        if (GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty))
            _rationalLUSolver.SetTimeLimit(GetRealParam(RealParam.TimeLimit) - _statistics.SolvingTime.Time());
        else
            _rationalLUSolver.SetTimeLimit(-1.0);

        _rationalLUSolver.SolveRight(basicPrimal, basicPrimalRhs);

        // record statistics
        _statistics.LuSolveTimeRational += _rationalLUSolver.GetSolveTime();
        _rationalLUSolver.ResetCounters();

        if (IsSolveStopped(out stoppedTime, out stoppedIter))
        {
            spxout.Info2("Rational factorization hit time limit while solving for primal.\n");
            return;
        }

        // check bound violation on basic rows and columns
        j = 0;
        primalViolation = Rational.Zero;
        primalFeasible = true;

        for (int i = 0; i < basisStatusRows.Size; i++)
        {
            if (basisStatusRows[i] == VarStatus.Basic)
            {
                Debug.Assert(j < matrixdim);
                Debug.Assert(_rationalLUSolverBind[j] == -1 - i);
                violation = LhsRational(i);
                violation += basicPrimal[j];

                if (violation > primalViolation)
                {
                    primalFeasible = false;
                    primalViolation = violation;
                }

                violation = RhsRational(i);
                violation += basicPrimal[j];
                violation = -violation;

                if (violation > primalViolation)
                {
                    primalFeasible = false;
                    primalViolation = violation;
                }

                j++;
            }
        }

        for (int i = 0; i < basisStatusCols.Size; i++)
        {
            if (basisStatusCols[i] == VarStatus.Basic)
            {
                Debug.Assert(j < matrixdim);
                Debug.Assert(_rationalLUSolverBind[j] == i);

                if (basicPrimal[j] < LowerRational(i))
                {
                    violation = LowerRational(i);
                    violation -= basicPrimal[j];

                    if (violation > primalViolation)
                    {
                        primalFeasible = false;
                        primalViolation = violation;
                    }
                }

                if (basicPrimal[j] > UpperRational(i))
                {
                    violation = basicPrimal[j];
                    violation -= UpperRational(i);

                    if (violation > primalViolation)
                    {
                        primalFeasible = false;
                        primalViolation = violation;
                    }
                }

                j++;
            }
        }

        if (!primalFeasible)
            spxout.Info1("Rational solution primal infeasible.\n");

        // solve for dual solution
        if (GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty))
            _rationalLUSolver.SetTimeLimit(GetRealParam(RealParam.TimeLimit) - _statistics.SolvingTime.Time());
        else
            _rationalLUSolver.SetTimeLimit(-1.0);

        _rationalLUSolver.SolveLeft(basicDual, basicDualRhs);

        // record statistics
        _statistics.LuSolveTimeRational += _rationalLUSolver.GetSolveTime();
        _rationalLUSolver.ResetCounters();

        if (IsSolveStopped(out stoppedTime, out stoppedIter))
        {
            spxout.Info2("Rational factorization hit time limit while solving for dual.\n");
            return;
        }

        // check dual violation on nonbasic rows
        dualViolation = Rational.Zero;
        dualFeasible = true;

        for (int i = 0; i < basisStatusRows.Size; i++)
        {
            if (_rowTypes[i] == RangeType.Fixed
                && (basisStatusRows[i] == VarStatus.OnLower || basisStatusRows[i] == VarStatus.OnUpper))
            {
                Debug.Assert(LhsRational(i) == RhsRational(i));
                basisStatusRows[i] = VarStatus.Fixed;
            }

            Debug.Assert(basisStatusRows[i] != VarStatus.Basic || basicDual[i].Sign == 0);

            if (basisStatusRows[i] == VarStatus.Basic || basisStatusRows[i] == VarStatus.Fixed)
                continue;
            else if (basicDual[i] < 0)
            {
                if (((maximizing && basisStatusRows[i] != VarStatus.OnLower) || (!maximizing && basisStatusRows[i] != VarStatus.OnUpper))
                    && (basisStatusRows[i] != VarStatus.Zero || RhsRational(i).Sign != 0))
                {
                    dualFeasible = false;
                    violation = -basicDual[i];

                    if (violation > dualViolation)
                        dualViolation = violation;
                }
            }
            else if (basicDual[i] > 0)
            {
                if (((maximizing && basisStatusRows[i] != VarStatus.OnUpper) || (!maximizing && basisStatusRows[i] != VarStatus.OnLower))
                    && (basisStatusRows[i] != VarStatus.Zero || LhsRational(i).Sign == 0))
                {
                    dualFeasible = false;

                    if (basicDual[i] > dualViolation)
                        dualViolation = basicDual[i];
                }
            }
        }

        // check dual violation on nonbasic columns
        for (int i = 0; i < basisStatusCols.Size; i++)
        {
            if (_colTypes[i] == RangeType.Fixed
                && (basisStatusCols[i] == VarStatus.OnLower || basisStatusCols[i] == VarStatus.OnUpper))
            {
                Debug.Assert(LowerRational(i) == UpperRational(i));
                basisStatusCols[i] = VarStatus.Fixed;
            }

            if (basisStatusCols[i] == VarStatus.Basic || basisStatusCols[i] == VarStatus.Fixed)
                continue;

            _workSol._redCost[i] = basicDual * ColVectorRational(i);
            _workSol._redCost[i] -= ObjRational(i);

            if (_workSol._redCost[i] > 0)
            {
                if (((maximizing && basisStatusCols[i] != VarStatus.OnLower) || (!maximizing && basisStatusCols[i] != VarStatus.OnUpper))
                    && (basisStatusCols[i] != VarStatus.Zero || UpperRational(i).Sign != 0))
                {
                    dualFeasible = false;

                    if (_workSol._redCost[i] > dualViolation)
                        dualViolation = _workSol._redCost[i];
                }

                _workSol._redCost[i] = -_workSol._redCost[i];
            }
            else if (_workSol._redCost[i] < 0)
            {
                _workSol._redCost[i] = -_workSol._redCost[i];

                if (((maximizing && basisStatusCols[i] != VarStatus.OnUpper) || (!maximizing && basisStatusCols[i] != VarStatus.OnLower))
                    && (basisStatusCols[i] != VarStatus.Zero || LowerRational(i).Sign != 0))
                {
                    dualFeasible = false;

                    if (_workSol._redCost[i] > dualViolation)
                        dualViolation = _workSol._redCost[i];
                }
            }
            else
                _workSol._redCost[i] = -_workSol._redCost[i];
        }

        if (!dualFeasible)
            spxout.Info1("Rational solution dual infeasible.\n");

        // store solution
        optimal = primalFeasible && dualFeasible;

        if (optimal || forceSolutionUpdate)
        {
            _hasBasis = true;

            if (!ReferenceEquals(basisStatusRows, _basisStatusRows))
                _basisStatusRows.Assign(basisStatusRows);

            if (!ReferenceEquals(basisStatusCols, _basisStatusCols))
                _basisStatusCols.Assign(basisStatusCols);

            sol._primal.ReDim(NumColsRational());
            j = numBasicRows;

            for (int i = 0; i < basisStatusCols.Size; i++)
            {
                if (basisStatusCols[i] == VarStatus.Basic)
                {
                    Debug.Assert(j < matrixdim);
                    Debug.Assert(_rationalLUSolverBind[j] == i);
                    sol._primal[i] = basicPrimal[j];
                    j++;
                }
                else if (basisStatusCols[i] == VarStatus.OnLower)
                    sol._primal[i] = LowerRational(i);
                else if (basisStatusCols[i] == VarStatus.OnUpper)
                    sol._primal[i] = UpperRational(i);
                else if (basisStatusCols[i] == VarStatus.Zero)
                    sol._primal[i] = Rational.Zero;
                else if (basisStatusCols[i] == VarStatus.Fixed)
                {
                    Debug.Assert(LowerRational(i) == UpperRational(i));
                    sol._primal[i] = LowerRational(i);
                }
                else
                {
                    Debug.Assert(basisStatusCols[i] == VarStatus.Undefined);
                    spxout.Info1("Undefined basis status of column in rational factorization.\n");
                    error = true;
                    goto Terminate;
                }
            }

            sol._slacks.ReDim(NumRowsRational());
            _rationalLP!.ComputePrimalActivity(sol._primal, sol._slacks);
            sol._isPrimalFeasible = true;

            sol._dual.Assign(basicDual);

            for (int i = 0; i < NumColsRational(); i++)
            {
                if (basisStatusCols[i] == VarStatus.Basic)
                    sol._redCost[i] = Rational.Zero;
                else if (basisStatusCols[i] == VarStatus.Fixed)
                {
                    sol._redCost[i] = basicDual * ColVectorRational(i);
                    sol._redCost[i] -= ObjRational(i);
                    sol._redCost[i] = -sol._redCost[i];
                }
                else
                    sol._redCost[i] = _workSol._redCost[i];
            }

            sol._isDualFeasible = true;
        }
        else
        {
            _rationalLUSolver.Clear();
        }

    Terminate:
        // stop rational solving time
        _statistics.RationalTime.Stop();
    }

    /// <summary>attempts rational reconstruction of primal-dual solution</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private bool ReconstructSolutionRational(SolBase<Rational> sol, DataArray<VarStatus> basisStatusRows,
        DataArray<VarStatus> basisStatusCols, Rational denomBoundSquared)
    {
        bool success;
        bool isSolBasic;
        var basicIndices = new DIdxSet(NumColsRational());

        success = false;
        isSolBasic = true;

        if (!sol.IsPrimalFeasible() || !sol.IsDualFeasible())
            return success;

        // start timing and increment statistics counter
        _statistics.ReconstructionTime.Start();
        _statistics.RationalReconstructions++;

        // reconstruct primal vector
        _workSol._primal.Assign(sol._primal);

        for (int j = 0; j < NumColsRational(); ++j)
        {
            if (basisStatusCols[j] == VarStatus.Basic)
                basicIndices.AddIdx(j);
        }

        success = RatRecon.ReconstructVector(_workSol._primal, denomBoundSquared, basicIndices);

        if (!success)
        {
            spxout.Info1("Rational reconstruction of primal solution failed.\n");
            _statistics.ReconstructionTime.Stop();
            return success;
        }

        // check violation of bounds
        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            // we want to notify the user whether the reconstructed solution is basic; otherwise, it would be
            // undefined what we return when the basis is requested
            VarStatus basisStatusCol = _basisStatusCols[c];

            if ((basisStatusCol == VarStatus.Fixed && _workSol._primal[c] != LowerRational(c))
                || (basisStatusCol == VarStatus.OnLower && _workSol._primal[c] != LowerRational(c))
                || (basisStatusCol == VarStatus.OnUpper && _workSol._primal[c] != UpperRational(c))
                || (basisStatusCol == VarStatus.Zero && _workSol._primal[c].Sign != 0)
                || (basisStatusCol == VarStatus.Undefined))
            {
                isSolBasic = false;
            }

            if (LowerFinite(_colTypes[c]) && _workSol._primal[c] < LowerRational(c))
            {
                spxout.Info1("Reconstructed solution primal infeasible (1).\n");
                _statistics.ReconstructionTime.Stop();
                return false;
            }

            if (UpperFinite(_colTypes[c]) && _workSol._primal[c] > UpperRational(c))
            {
                spxout.Info1("Reconstructed solution primal infeasible (2).\n");
                _statistics.ReconstructionTime.Stop();
                return false;
            }
        }

        // compute slacks
        _workSol._slacks.ReDim(NumRowsRational());
        _rationalLP!.ComputePrimalActivity(_workSol._primal, _workSol._slacks);

        // check violation of sides
        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            // we want to notify the user whether the reconstructed solution is basic; otherwise, it would be
            // undefined what we return when the basis is requested
            VarStatus basisStatusRow = _basisStatusRows[r];

            if ((basisStatusRow == VarStatus.Fixed && _workSol._slacks[r] != LhsRational(r))
                || (basisStatusRow == VarStatus.OnLower && _workSol._slacks[r] != LhsRational(r))
                || (basisStatusRow == VarStatus.OnUpper && _workSol._slacks[r] != RhsRational(r))
                || (basisStatusRow == VarStatus.Zero && _workSol._slacks[r].Sign != 0)
                || (basisStatusRow == VarStatus.Undefined))
            {
                isSolBasic = false;
            }

            if (LowerFinite(_rowTypes[r]) && _workSol._slacks[r] < LhsRational(r))
            {
                spxout.Info1("Reconstructed solution primal infeasible (3).\n");
                _statistics.ReconstructionTime.Stop();
                return false;
            }

            if (UpperFinite(_rowTypes[r]) && _workSol._slacks[r] > RhsRational(r))
            {
                spxout.Info1("Reconstructed solution primal infeasible (4).\n");
                _statistics.ReconstructionTime.Stop();
                return false;
            }
        }

        // reconstruct dual vector
        _workSol._dual.Assign(sol._dual);

        success = RatRecon.ReconstructVector(_workSol._dual, denomBoundSquared);

        if (!success)
        {
            spxout.Info1("Rational reconstruction of dual solution failed.\n");
            _statistics.ReconstructionTime.Stop();
            return success;
        }

        // check dual multipliers before reduced costs because this check is faster since it does not require the
        // computation of reduced costs
        bool maximizing = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize;

        for (int r = NumRowsRational() - 1; r >= 0; r--)
        {
            int sig = _workSol._dual[r].Sign;

            if ((!maximizing && sig > 0) || (maximizing && sig < 0))
            {
                if (!LowerFinite(_rowTypes[r]) || _workSol._slacks[r] > LhsRational(r))
                {
                    spxout.Info1("Reconstructed solution dual infeasible (1).\n");
                    _statistics.ReconstructionTime.Stop();
                    return false;
                }

                // if the dual multiplier is positive (negative when maximizing), the row must be at its lower bound
                if (_basisStatusRows[r] != VarStatus.OnLower && _basisStatusRows[r] != VarStatus.Fixed)
                {
                    if (_basisStatusRows[r] == VarStatus.Basic || _basisStatusRows[r] == VarStatus.Undefined)
                        isSolBasic = false;
                    else
                        _basisStatusRows[r] = VarStatus.OnLower;
                }
            }
            else if ((!maximizing && sig < 0) || (maximizing && sig > 0))
            {
                if (!UpperFinite(_rowTypes[r]) || _workSol._slacks[r] < RhsRational(r))
                {
                    spxout.Info1("Reconstructed solution dual infeasible (2).\n");
                    _statistics.ReconstructionTime.Stop();
                    return false;
                }

                if (_basisStatusRows[r] != VarStatus.OnUpper && _basisStatusRows[r] != VarStatus.Fixed)
                {
                    if (_basisStatusRows[r] == VarStatus.Basic || _basisStatusRows[r] == VarStatus.Undefined)
                        isSolBasic = false;
                    else
                        _basisStatusRows[r] = VarStatus.OnUpper;
                }
            }
        }

        // compute reduced cost vector; we assume that the objective function vector has less nonzeros than the
        // reduced cost vector, and so multiplying with -1 first and subtracting the dual activity should be faster
        // than adding the dual activity and negating afterwards
        _workSol._redCost.ReDim(NumColsRational());
        _rationalLP.GetObj(_workSol._redCost);
        _rationalLP.SubDualActivity(_workSol._dual, _workSol._redCost);

        // check reduced cost violation
        for (int c = NumColsRational() - 1; c >= 0; c--)
        {
            int sig = _workSol._redCost[c].Sign;

            if ((!maximizing && sig > 0) || (maximizing && sig < 0))
            {
                if (!LowerFinite(_colTypes[c]) || _workSol._primal[c] > LowerRational(c))
                {
                    spxout.Info1("Reconstructed solution dual infeasible (3).\n");
                    _statistics.ReconstructionTime.Stop();
                    return false;
                }

                if (_basisStatusCols[c] != VarStatus.OnLower && _basisStatusCols[c] != VarStatus.Fixed)
                {
                    if (_basisStatusCols[c] == VarStatus.Basic || _basisStatusCols[c] == VarStatus.Undefined)
                        isSolBasic = false;
                    else
                        _basisStatusCols[c] = VarStatus.OnLower;
                }
            }
            else if ((!maximizing && sig < 0) || (maximizing && sig > 0))
            {
                if (!UpperFinite(_colTypes[c]) || _workSol._primal[c] < UpperRational(c))
                {
                    spxout.Info1("Reconstructed solution dual infeasible (4).\n");
                    _statistics.ReconstructionTime.Stop();
                    return false;
                }

                if (_basisStatusCols[c] != VarStatus.OnUpper && _basisStatusCols[c] != VarStatus.Fixed)
                {
                    if (_basisStatusCols[c] == VarStatus.Basic || _basisStatusCols[c] == VarStatus.Undefined)
                        isSolBasic = false;
                    else
                        _basisStatusCols[c] = VarStatus.OnUpper;
                }
            }
        }

        // update solution
        sol._primal.Assign(_workSol._primal);
        sol._slacks.Assign(_workSol._slacks);
        sol._dual.Assign(_workSol._dual);
        sol._redCost.Assign(_workSol._redCost);

        if (!isSolBasic)
        {
            spxout.Warning("Warning: Reconstructed solution not basic.\n");
            _hasBasis = false;
        }

        // stop timing
        _statistics.ReconstructionTime.Stop();

        return success;
    }
}
