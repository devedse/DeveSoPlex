// Port of soplex.hpp (SoPlex 9.0.0): status and solution queries.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    // ------------------------------------------------------------------------------------------------------------
    // Solving and general solution query
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>old name of <see cref="Optimize"/> for backwards compatibility</summary>
    public SPxSolverStatus Solve(Func<bool>? interrupt = null) => Optimize(interrupt);

    /// <summary>returns the current solver status</summary>
    public SPxSolverStatus Status => _status;

    /// <summary>is stored primal solution feasible?</summary>
    public bool IsPrimalFeasible()
        => (_hasSolReal && _solReal.IsPrimalFeasible()) || (_hasSolRational && _solRational.IsPrimalFeasible());

    /// <summary>is a solution available (not necessarily feasible)?</summary>
    public bool HasSol() => _hasSolReal || _hasSolRational;

    /// <summary>deprecated: use <see cref="HasSol"/> instead</summary>
    public bool HasPrimal() => HasSol();

    /// <summary>deprecated: use <see cref="HasSol"/> instead</summary>
    public bool HasDual() => HasSol();

    /// <summary>is a primal unbounded ray available?</summary>
    public bool HasPrimalRay()
        => (_hasSolReal && _solReal.HasPrimalRay()) || (_hasSolRational && _solRational.HasPrimalRay());

    /// <summary>is stored dual solution feasible?</summary>
    public bool IsDualFeasible()
        => (_hasSolReal && _solReal.IsDualFeasible()) || (_hasSolRational && _solRational.IsDualFeasible());

    /// <summary>is Farkas proof of infeasibility available?</summary>
    public bool HasDualFarkas()
        => (_hasSolReal && _solReal.HasDualFarkas()) || (_hasSolRational && _solRational.HasDualFarkas());

    /// <summary>sets the status to OPTIMAL in case the LP has been solved with unscaled violations</summary>
    public bool IgnoreUnscaledViolations()
    {
        if (_status == SPxSolverStatus.OptimalUnscaledViolations)
        {
            _status = SPxSolverStatus.Optimal;
            return true;
        }

        return false;
    }

    /// <summary>returns the current basis status</summary>
    public SPxBasisStatus BasisStatus => !HasBasis ? SPxBasisStatus.NoProblem : _solver.GetBasisStatus();

    // ------------------------------------------------------------------------------------------------------------
    // Query for the real solution data
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>returns the objective value if a primal or dual solution is available</summary>
    public R ObjValueReal()
    {
        Debug.Assert(SoPlexConst.ObjSenseMaximize == 1);
        Debug.Assert(SoPlexConst.ObjSenseMinimize == -1);

        if (Status == SPxSolverStatus.Unbounded)
            return Num<R>.From(GetRealParam(RealParam.Infty) * GetIntParam(IntParam.ObjSense));
        else if (Status == SPxSolverStatus.Infeasible)
            return Num<R>.From(-GetRealParam(RealParam.Infty) * GetIntParam(IntParam.ObjSense));
        else if (HasSol())
        {
            SyncRealSolution();
            return _solReal._objVal;
        }
        else
            return R.Zero;
    }

    /// <summary>gets the primal solution vector if available; returns true on success</summary>
    public bool GetPrimal(VectorBase<R> vector)
    {
        if (HasSol() && vector.Dim >= NumCols)
        {
            SyncRealSolution();
            _solReal.GetPrimalSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the primal solution into an array (SCIP-style interface); returns true on success</summary>
    public bool GetPrimalReal(Span<R> vector)
    {
        if (HasSol() && vector.Length >= NumCols)
        {
            SyncRealSolution();
            _solReal._primal.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the vector of slack values if available; returns true on success</summary>
    public bool GetSlacksReal(VectorBase<R> vector)
    {
        if (HasSol() && vector.Dim >= NumRows)
        {
            SyncRealSolution();
            _solReal.GetSlacks(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the vector of slack values into an array; returns true on success</summary>
    public bool GetSlacksReal(Span<R> vector)
    {
        if (HasSol() && vector.Length >= NumRows)
        {
            SyncRealSolution();
            _solReal._slacks.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the primal ray if available; returns true on success</summary>
    public bool GetPrimalRay(VectorBase<R> vector)
    {
        if (HasPrimalRay() && vector.Dim >= NumCols)
        {
            SyncRealSolution();
            _solReal.GetPrimalRaySol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the primal ray into an array; returns true on success</summary>
    public bool GetPrimalRayReal(Span<R> vector)
    {
        if (HasPrimalRay() && vector.Length >= NumCols)
        {
            SyncRealSolution();
            _solReal._primalRay.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the dual solution vector if available; returns true on success</summary>
    public bool GetDual(VectorBase<R> vector)
    {
        if (HasSol() && vector.Dim >= NumRows)
        {
            SyncRealSolution();
            _solReal.GetDualSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the dual solution into an array; returns true on success</summary>
    public bool GetDualReal(Span<R> vector)
    {
        if (HasSol() && vector.Length >= NumRows)
        {
            SyncRealSolution();
            _solReal._dual.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the vector of reduced cost values if available; returns true on success</summary>
    public bool GetRedCost(VectorBase<R> vector)
    {
        if (HasSol() && vector.Dim >= NumCols)
        {
            SyncRealSolution();
            _solReal.GetRedCostSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the reduced costs into an array; returns true on success</summary>
    public bool GetRedCostReal(Span<R> vector)
    {
        if (HasSol() && vector.Length >= NumCols)
        {
            SyncRealSolution();
            _solReal._redCost.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the Farkas proof if available; returns true on success</summary>
    public bool GetDualFarkas(VectorBase<R> vector)
    {
        if (HasDualFarkas() && vector.Dim >= NumRows)
        {
            SyncRealSolution();
            _solReal.GetDualFarkasSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the Farkas proof into an array; returns true on success</summary>
    public bool GetDualFarkasReal(Span<R> vector)
    {
        if (HasDualFarkas() && vector.Length >= NumRows)
        {
            SyncRealSolution();
            _solReal._dualFarkas.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activity for the i'th row given the current primal solution</summary>
    public bool GetRowActivity(int i, out R value)
    {
        if (HasSol())
        {
            SyncRealSolution();
            value = _realLP.ComputePrimalActivity(i, _solReal._primal);
            return true;
        }

        value = R.Zero;
        return false;
    }

    /// <summary>gets the activities for the rows in indices given the current primal solution; all other elements
    /// of vector are left unchanged; vector must have the same size as the total number of rows</summary>
    public bool GetRowsActivity(IReadOnlyList<int> indices, VectorBase<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            _realLP.ComputePrimalActivity(indices, _solReal._primal, vector);
            Debug.Assert(vector.Dim >= indices.Count);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for the rows in indices into an array</summary>
    public bool GetRowsActivityReal(IReadOnlyList<int> indices, Span<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            var tmp = new VectorBase<R>(vector.Length);
            _realLP.ComputePrimalActivity(indices, _solReal._primal, tmp);
            Debug.Assert(vector.Length >= indices.Count);
            tmp.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all rows given the current primal solution</summary>
    public bool GetRowsActivity(VectorBase<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            _realLP.ComputePrimalActivity(_solReal._primal, vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all rows into an array</summary>
    public bool GetRowsActivityReal(Span<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            var tmp = new VectorBase<R>(vector.Length);
            _realLP.ComputePrimalActivity(_solReal._primal, tmp);
            tmp.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activity for the i'th column given the current dual solution</summary>
    public bool GetColActivity(int i, out R value)
    {
        if (HasSol())
        {
            SyncRealSolution();
            value = _realLP.ComputeDualActivity(i, _solReal._dual);
            return true;
        }

        value = R.Zero;
        return false;
    }

    /// <summary>gets the activities for the columns in indices given the current dual solution</summary>
    public bool GetColsActivity(IReadOnlyList<int> indices, VectorBase<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            _realLP.ComputeDualActivity(indices, _solReal._dual, vector);
            Debug.Assert(vector.Dim >= indices.Count);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for the columns in indices into an array</summary>
    public bool GetColsActivityReal(IReadOnlyList<int> indices, Span<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            var tmp = new VectorBase<R>(vector.Length);
            _realLP.ComputeDualActivity(indices, _solReal._dual, tmp);
            Debug.Assert(vector.Length >= indices.Count);
            tmp.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all columns given the current dual solution</summary>
    public bool GetColsActivity(VectorBase<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            _realLP.ComputeDualActivity(_solReal._dual, vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all columns into an array</summary>
    public bool GetColsActivityReal(Span<R> vector)
    {
        if (HasSol())
        {
            SyncRealSolution();
            var tmp = new VectorBase<R>(vector.Length);
            _realLP.ComputeDualActivity(_solReal._dual, tmp);
            tmp.AsSpan().CopyTo(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets violation of bounds; returns true on success</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool GetBoundViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        if (!IsPrimalFeasible())
            return false;

        SyncRealSolution();
        VectorBase<R> primal = _solReal._primal;
        Debug.Assert(primal.Dim == NumCols);

        for (int i = NumCols - 1; i >= 0; i--)
        {
            R lower = _realLP.LowerUnscaled(i);
            R upper = _realLP.UpperUnscaled(i);
            R viol = lower - primal[i];

            if (viol > R.Zero)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }

            viol = primal[i] - upper;

            if (viol > R.Zero)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }
        }

        return true;
    }

    /// <summary>gets violation of constraints; returns true on success</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool GetRowViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        if (!IsPrimalFeasible())
            return false;

        SyncRealSolution();
        VectorBase<R> primal = _solReal._primal;
        Debug.Assert(primal.Dim == NumCols);

        var activity = new VectorBase<R>(NumRows);
        _realLP.ComputePrimalActivity(primal, activity, true);

        for (int i = NumRows - 1; i >= 0; i--)
        {
            R lhs = _realLP.LhsUnscaled(i);
            R rhs = _realLP.RhsUnscaled(i);

            R viol = lhs - activity[i];

            if (viol > R.Zero)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }

            viol = activity[i] - rhs;

            if (viol > R.Zero)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }
        }

        return true;
    }

    /// <summary>gets violation of dual multipliers; returns true on success</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool GetDualViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        if (!HasBasis)
            return false;

        SyncRealSolution();
        VectorBase<R> dual = _solReal._dual;
        Debug.Assert(dual.Dim == NumRows);

        bool minimize = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize;

        for (int r = NumRows - 1; r >= 0; r--)
        {
            VarStatus rowStatus = BasisRowStatus(r);
            R d = dual[r];

            if (minimize)
            {
                if (rowStatus != VarStatus.OnUpper && rowStatus != VarStatus.Fixed && d < R.Zero)
                {
                    sumviol += -d;

                    if (d < -maxviol)
                        maxviol = -d;
                }

                if (rowStatus != VarStatus.OnLower && rowStatus != VarStatus.Fixed && d > R.Zero)
                {
                    sumviol += d;

                    if (d > maxviol)
                        maxviol = d;
                }
            }
            else
            {
                if (rowStatus != VarStatus.OnUpper && rowStatus != VarStatus.Fixed && d > R.Zero)
                {
                    sumviol += d;

                    if (d > maxviol)
                        maxviol = d;
                }

                if (rowStatus != VarStatus.OnLower && rowStatus != VarStatus.Fixed && d < R.Zero)
                {
                    sumviol += -d;

                    if (d < -maxviol)
                        maxviol = -d;
                }
            }
        }

        return true;
    }

    /// <summary>gets violation of reduced costs; returns true on success</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool GetRedCostViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        if (!HasBasis)
            return false;

        SyncRealSolution();
        VectorBase<R> redcost = _solReal._redCost;
        Debug.Assert(redcost.Dim == NumCols);

        bool minimize = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize;

        for (int c = NumCols - 1; c >= 0; c--)
        {
            VarStatus colStatus = BasisColStatus(c);
            R rc = redcost[c];

            if (minimize)
            {
                if (colStatus != VarStatus.OnUpper && colStatus != VarStatus.Fixed && rc < R.Zero)
                {
                    sumviol += -rc;

                    if (rc < -maxviol)
                        maxviol = -rc;
                }

                if (colStatus != VarStatus.OnLower && colStatus != VarStatus.Fixed && rc > R.Zero)
                {
                    sumviol += rc;

                    if (rc > maxviol)
                        maxviol = rc;
                }
            }
            else
            {
                if (colStatus != VarStatus.OnUpper && colStatus != VarStatus.Fixed && rc > R.Zero)
                {
                    sumviol += rc;

                    if (rc > maxviol)
                        maxviol = rc;
                }

                if (colStatus != VarStatus.OnLower && colStatus != VarStatus.Fixed && rc < R.Zero)
                {
                    sumviol += -rc;

                    if (rc < -maxviol)
                        maxviol = -rc;
                }
            }
        }

        return true;
    }

    // ------------------------------------------------------------------------------------------------------------
    // Query for the rational solution data
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>returns the objective value if a primal or dual solution is available</summary>
    public Rational ObjValueRational()
    {
        if (Status == SPxSolverStatus.Unbounded)
            return GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize ? _rationalPosInfty : _rationalNegInfty;
        else if (Status == SPxSolverStatus.Infeasible)
            return GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMaximize ? _rationalNegInfty : _rationalPosInfty;
        else if (HasSol())
        {
            SyncRationalSolution();
            return _solRational._objVal;
        }
        else
            return _rationalZero;
    }

    /// <summary>gets the primal solution vector if available; returns true on success</summary>
    public bool GetPrimalRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol() && vector.Dim >= NumColsRational())
        {
            SyncRationalSolution();
            _solRational.GetPrimalSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the vector of slack values if available; returns true on success</summary>
    public bool GetSlacksRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol() && vector.Dim >= NumRowsRational())
        {
            SyncRationalSolution();
            _solRational.GetSlacks(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the primal ray if LP is unbounded; returns true on success</summary>
    public bool GetPrimalRayRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasPrimalRay() && vector.Dim >= NumColsRational())
        {
            SyncRationalSolution();
            _solRational.GetPrimalRaySol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the dual solution vector if available; returns true on success</summary>
    public bool GetDualRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol() && vector.Dim >= NumRowsRational())
        {
            SyncRationalSolution();
            _solRational.GetDualSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the vector of reduced cost values if available; returns true on success</summary>
    public bool GetRedCostRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol() && vector.Dim >= NumColsRational())
        {
            SyncRationalSolution();
            _solRational.GetRedCostSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the Farkas proof if LP is infeasible; returns true on success</summary>
    public bool GetDualFarkasRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasDualFarkas() && vector.Dim >= NumRowsRational())
        {
            SyncRationalSolution();
            _solRational.GetDualFarkasSol(vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activity for the i'th row given the current primal solution</summary>
    public bool GetRowActivityRational(int i, out Rational value)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            value = _rationalLP.ComputePrimalActivity(i, _solRational._primal);
            return true;
        }

        value = Rational.Zero;
        return false;
    }

    /// <summary>gets the activities for the rows in indices given the current primal solution</summary>
    public bool GetRowsActivityRational(IReadOnlyList<int> indices, VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            _rationalLP.ComputePrimalActivity(indices, _solRational._primal, vector);
            Debug.Assert(vector.Dim >= indices.Count);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all rows given the current primal solution</summary>
    public bool GetRowsActivityRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            _rationalLP.ComputePrimalActivity(_solRational._primal, vector);
            return true;
        }

        return false;
    }

    /// <summary>gets the activity for the i'th column given the current dual solution</summary>
    public bool GetColActivityRational(int i, out Rational value)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            value = _rationalLP.ComputeDualActivity(i, _solRational._dual);
            return true;
        }

        value = Rational.Zero;
        return false;
    }

    /// <summary>gets the activities for the columns in indices given the current dual solution</summary>
    public bool GetColsActivityRational(IReadOnlyList<int> indices, VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            _rationalLP.ComputeDualActivity(indices, _solRational._dual, vector);
            Debug.Assert(vector.Dim >= indices.Count);
            return true;
        }

        return false;
    }

    /// <summary>gets the activities for all columns given the current dual solution</summary>
    public bool GetColsActivityRational(VectorBase<Rational> vector)
    {
        if (_rationalLP != null && HasSol())
        {
            SyncRationalSolution();
            _rationalLP.ComputeDualActivity(_solRational._dual, vector);
            return true;
        }

        return false;
    }

    /// <summary>gets violation of bounds; returns true on success</summary>
    public bool GetBoundViolationRational(out Rational maxviol, out Rational sumviol)
    {
        maxviol = Rational.Zero;
        sumviol = Rational.Zero;

        if (!IsPrimalFeasible())
            return false;

        // if we have to synchronize, we do not measure time, because this would affect the solving statistics
        if (SyncOnlyReal)
            SyncLPRationalInternal(false);

        SyncRationalSolution();
        VectorBase<Rational> primal = _solRational._primal;
        Debug.Assert(primal.Dim == NumColsRational());

        for (int i = NumColsRational() - 1; i >= 0; i--)
        {
            Rational viol = LowerRational(i) - primal[i];

            if (viol > 0)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }

            viol = primal[i] - UpperRational(i);

            if (viol > 0)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }
        }

        return true;
    }

    /// <summary>gets violation of constraints; returns true on success</summary>
    public bool GetRowViolationRational(out Rational maxviol, out Rational sumviol)
    {
        maxviol = Rational.Zero;
        sumviol = Rational.Zero;

        if (!IsPrimalFeasible())
            return false;

        // if we have to synchronize, we do not measure time, because this would affect the solving statistics
        if (SyncOnlyReal)
            SyncLPRationalInternal(false);

        SyncRationalSolution();
        VectorBase<Rational> primal = _solRational._primal;
        Debug.Assert(primal.Dim == NumColsRational());

        var activity = new VectorBase<Rational>(NumRowsRational());
        _rationalLP!.ComputePrimalActivity(primal, activity);

        for (int i = NumRowsRational() - 1; i >= 0; i--)
        {
            Rational viol = LhsRational(i) - activity[i];

            if (viol > 0)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }

            viol = activity[i] - RhsRational(i);

            if (viol > 0)
            {
                sumviol += viol;

                if (viol > maxviol)
                    maxviol = viol;
            }
        }

        return true;
    }

    /// <summary>gets violation of reduced costs; returns true on success</summary>
    public bool GetRedCostViolationRational(out Rational maxviol, out Rational sumviol)
    {
        maxviol = Rational.Zero;
        sumviol = Rational.Zero;

        if (!IsPrimalFeasible() || !IsDualFeasible())
            return false;

        // if we have to synchronize, we do not measure time, because this would affect the solving statistics
        if (SyncOnlyReal)
            SyncLPRationalInternal(false);

        SyncRationalSolution();
        VectorBase<Rational> redcost = _solRational._redCost;
        Debug.Assert(redcost.Dim == NumColsRational());

        bool minimize = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize;

        for (int c = NumCols - 1; c >= 0; c--)
        {
            Debug.Assert(!_hasBasis || BasisColStatus(c) != VarStatus.Undefined);

            if (_colTypes[c] == RangeType.Fixed)
            {
                Debug.Assert(LowerRational(c) == UpperRational(c));
                continue;
            }

            // since the rational solution may be translated from a floating-point solve, feasibility and consistency
            // of the basis must not necessarily hold exactly, even within tolerances; the C++ assertions on that are
            // relaxed by a factor of two and omitted here
            Rational rc = redcost[c];
            Rational primalC = _solRational._primal[c];

            if (minimize)
            {
                if (primalC != UpperRational(c) && rc < 0)
                {
                    sumviol += -rc;

                    if (rc < -maxviol)
                        maxviol = -rc;
                }

                if (primalC != LowerRational(c) && rc > 0)
                {
                    sumviol += rc;

                    if (rc > maxviol)
                        maxviol = rc;
                }
            }
            else
            {
                if (primalC != UpperRational(c) && rc > 0)
                {
                    sumviol += rc;

                    if (rc > maxviol)
                        maxviol = rc;
                }

                if (primalC != LowerRational(c) && rc < 0)
                {
                    sumviol += -rc;

                    if (rc < -maxviol)
                        maxviol = -rc;
                }
            }
        }

        return true;
    }

    /// <summary>gets violation of dual multipliers; returns true on success</summary>
    public bool GetDualViolationRational(out Rational maxviol, out Rational sumviol)
    {
        maxviol = Rational.Zero;
        sumviol = Rational.Zero;

        if (!IsDualFeasible() || !IsPrimalFeasible())
            return false;

        // if we have to synchronize, we do not measure time, because this would affect the solving statistics
        if (SyncOnlyReal)
            SyncLPRationalInternal(false);

        SyncRationalSolution();
        VectorBase<Rational> dual = _solRational._dual;
        Debug.Assert(dual.Dim == NumRowsRational());

        bool minimize = GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize;

        for (int r = NumRows - 1; r >= 0; r--)
        {
            Debug.Assert(!_hasBasis || BasisRowStatus(r) != VarStatus.Undefined);

            if (_rowTypes[r] == RangeType.Fixed)
            {
                Debug.Assert(LhsRational(r) == RhsRational(r));
                continue;
            }

            Rational d = dual[r];
            Rational slack = _solRational._slacks[r];

            if (minimize)
            {
                if (slack < RhsRational(r) - _rationalFeastol && d < 0)
                {
                    sumviol += -d;

                    if (d < -maxviol)
                        maxviol = -d;
                }

                if (slack > LhsRational(r) + _rationalFeastol && d > 0)
                {
                    sumviol += d;

                    if (d > maxviol)
                        maxviol = d;
                }
            }
            else
            {
                if (slack < RhsRational(r) - _rationalFeastol && d > 0)
                {
                    sumviol += d;

                    if (d > maxviol)
                        maxviol = d;
                }

                if (slack > LhsRational(r) + _rationalFeastol && d < 0)
                {
                    sumviol += -d;

                    if (d < -maxviol)
                        maxviol = -d;
                }
            }
        }

        return true;
    }

    /// <summary>get size of primal solution</summary>
    public int TotalSizePrimalRational(int @base = 2)
    {
        if (HasSol() || HasPrimalRay())
        {
            SyncRationalSolution();
            return _solRational.TotalSizePrimal(@base);
        }

        return 0;
    }

    /// <summary>get size of dual solution</summary>
    public int TotalSizeDualRational(int @base = 2)
    {
        if (HasSol() || HasDualFarkas())
        {
            SyncRationalSolution();
            return _solRational.TotalSizeDual(@base);
        }

        return 0;
    }

    /// <summary>get size of least common multiple of denominators in primal solution</summary>
    public int DlcmSizePrimalRational(int @base = 2)
    {
        if (HasSol() || HasPrimalRay())
        {
            SyncRationalSolution();
            return _solRational.DlcmSizePrimal(@base);
        }

        return 0;
    }

    /// <summary>get size of least common multiple of denominators in dual solution</summary>
    public int DlcmSizeDualRational(int @base = 2)
    {
        if (HasSol() || HasDualFarkas())
        {
            SyncRationalSolution();
            return _solRational.DlcmSizeDual(@base);
        }

        return 0;
    }

    /// <summary>get size of largest denominator in primal solution</summary>
    public int DmaxSizePrimalRational(int @base = 2)
    {
        if (HasSol() || HasPrimalRay())
        {
            SyncRationalSolution();
            return _solRational.DmaxSizePrimal(@base);
        }

        return 0;
    }

    /// <summary>get size of largest denominator in dual solution</summary>
    public int DmaxSizeDualRational(int @base = 2)
    {
        if (HasSol() || HasDualFarkas())
        {
            SyncRationalSolution();
            return _solRational.DmaxSizeDual(@base);
        }

        return 0;
    }
}
