using System.Runtime.CompilerServices;
// Port of changesoplex.hpp (SoPlex 9.0.0): LP modification methods of the solver.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    protected override void AddedRows(int n)
    {
        if (n > 0)
        {
            base.AddedRows(n);

            UnInit();
            ReDim();

            if (_basis.Status > SPxBasisStatus.NoProblem)
                _basis.AddedRows(n);
        }

        /* we must not assert consistency here, since addedCols() might be still necessary to obtain a consistent
         * basis */
    }

    protected override void AddedCols(int n)
    {
        if (n > 0)
        {
            base.AddedCols(n);

            UnInit();
            ReDim();

            if (_basis.Status > SPxBasisStatus.NoProblem)
                _basis.AddedCols(n);
        }

        /* we must not assert consistency here, since addedRows() might be still necessary to obtain a consistent
         * basis */
    }

    protected override void DoRemoveRow(int i)
    {
        base.DoRemoveRow(i);

        UnInit();

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            _basis.RemovedRow(i);

            switch (_basis.Status)
            {
                case SPxBasisStatus.Dual:
                case SPxBasisStatus.Infeasible:
                    SetBasisStatus(SPxBasisStatus.Regular);
                    break;

                case SPxBasisStatus.Optimal:
                    SetBasisStatus(SPxBasisStatus.Primal);
                    break;

                default:
                    break;
            }
        }
    }

    protected override void DoRemoveRows(Span<int> perm)
    {
        base.DoRemoveRows(perm);

        UnInit();

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            _basis.RemovedRows(perm);

            switch (_basis.Status)
            {
                case SPxBasisStatus.Dual:
                case SPxBasisStatus.Infeasible:
                    SetBasisStatus(SPxBasisStatus.Regular);
                    break;

                case SPxBasisStatus.Optimal:
                    SetBasisStatus(SPxBasisStatus.Primal);
                    break;

                default:
                    break;
            }
        }
    }

    protected override void DoRemoveCol(int i)
    {
        ForceRecompNonbasicValue();

        base.DoRemoveCol(i);

        UnInit();

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            _basis.RemovedCol(i);

            switch (_basis.Status)
            {
                case SPxBasisStatus.Primal:
                case SPxBasisStatus.Unbounded:
                    SetBasisStatus(SPxBasisStatus.Regular);
                    break;

                case SPxBasisStatus.Optimal:
                    SetBasisStatus(SPxBasisStatus.Dual);
                    break;

                default:
                    break;
            }
        }
    }

    protected override void DoRemoveCols(Span<int> perm)
    {
        ForceRecompNonbasicValue();

        base.DoRemoveCols(perm);

        UnInit();

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            _basis.RemovedCols(perm);

            switch (_basis.Status)
            {
                case SPxBasisStatus.Primal:
                case SPxBasisStatus.Unbounded:
                    SetBasisStatus(SPxBasisStatus.Regular);
                    break;

                case SPxBasisStatus.Optimal:
                    SetBasisStatus(SPxBasisStatus.Dual);
                    break;

                default:
                    break;
            }
        }
    }

    public override void ChangeObj(VectorBase<R> newObj, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeObj(newObj, scale);

        // @todo Factorization remains valid, we do not need a reDim()
        // pricing vectors should be recomputed.
        UnInit();
    }

    public override void ChangeObj(int i, R newVal, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeObj(i, newVal, scale);

        UnInit();
    }

    public override void ChangeMaxObj(VectorBase<R> newObj, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeMaxObj(newObj, scale);

        UnInit();
    }

    public override void ChangeMaxObj(int i, R newVal, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeMaxObj(i, newVal, scale);

        UnInit();
    }

    /// <summary>clears the row objective function values</summary>
    public override void ClearRowObjs()
    {
        base.ClearRowObjs();
        UnInit();
    }

    public override void ChangeRowObj(VectorBase<R> newObj, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeRowObj(newObj, scale);

        UnInit();
    }

    public override void ChangeRowObj(int i, R newVal, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeRowObj(i, newVal, scale);

        UnInit();
    }

    /// <summary>update the basis status after a change of the lower bound of column <paramref name="i"/>.</summary>
    public void ChangeLowerStatus(int i, R newLower, R oldLower = default)
    {
        ref DescStatus stat = ref _basis.Desc.ColStatus(i);
        R currUpper = Upper(i);
        R objChange = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        switch (stat)
        {
            case DescStatus.POnLower:
                if (newLower <= Num<R>.MinusInfinity)
                {
                    if (currUpper >= Num<R>.Infinity)
                    {
                        stat = DescStatus.PFree;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = -_theLCbound[i] * oldLower;
                    }
                    else
                    {
                        stat = DescStatus.POnUpper;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = (_theUCbound[i] * currUpper) - (_theLCbound[i] * oldLower);
                    }
                }
                else if (Spx.EQ(newLower, currUpper, eps))
                {
                    stat = DescStatus.PFixed;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = MaxObj(i) * (newLower - oldLower);
                }
                else if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                    objChange = _theLCbound[i] * (newLower - oldLower);

                break;

            case DescStatus.POnUpper:
                if (Spx.EQ(newLower, currUpper, eps))
                    stat = DescStatus.PFixed;

                break;

            case DescStatus.PFree:
                if (newLower > Num<R>.MinusInfinity)
                {
                    stat = DescStatus.POnLower;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = _theLCbound[i] * newLower;
                }

                break;

            case DescStatus.PFixed:
                if (Spx.NE(newLower, currUpper, eps))
                {
                    stat = DescStatus.POnUpper;

                    if (IsInitialized)
                        _theUCbound[i] = MaxObj(i);
                }

                break;

            case DescStatus.DFree:
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DOnBoth:
            case DescStatus.DUndefined:
                if (Rep == Representation.Row && _theShift > R.Zero)
                    ForceRecompNonbasicValue();

                stat = _basis.DualColStatus(i);
                break;

            default:
                throw new SPxInternalCodeException("XCHANG01 This should never happen.");
        }

        // we only need to update the nonbasic value in column representation (see nonbasicValue() for
        // comparison/explanation)
        if (Rep == Representation.Column)
            UpdateNonbasicValue(objChange);
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void ChangeLower(VectorBase<R> newLower, bool scale = false)
    {
        // we better recompute the nonbasic value when changing all lower bounds
        ForceRecompNonbasicValue();

        base.ChangeLower(newLower, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            for (int i = 0; i < newLower.Dim; ++i)
                ChangeLowerStatus(i, Lower(i));

            UnInit();
        }
    }

    public override void ChangeLower(int i, R newLower, bool scale = false)
    {
        if (newLower != (scale ? LowerUnscaled(i) : Lower(i)))
        {
            ForceRecompNonbasicValue();

            R oldLower = Lower(i);
            // This has to be done before calling changeLowerStatus() because that is calling
            // basis.dualColStatus() which calls lower() and needs the changed value.
            base.ChangeLower(i, newLower, scale);

            if (_basis.Status > SPxBasisStatus.NoProblem)
            {
                ChangeLowerStatus(i, Lower(i), oldLower);
                UnInit();
            }
        }
    }

    /// <summary>update the basis status after a change of the upper bound of column <paramref name="i"/>.</summary>
    public void ChangeUpperStatus(int i, R newUpper, R oldUpper = default)
    {
        ref DescStatus stat = ref _basis.Desc.ColStatus(i);
        R currLower = Lower(i);
        R objChange = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        switch (stat)
        {
            case DescStatus.POnLower:
                if (newUpper == currLower)
                    stat = DescStatus.PFixed;

                break;

            case DescStatus.POnUpper:
                if (newUpper >= Num<R>.Infinity)
                {
                    if (currLower <= Num<R>.MinusInfinity)
                    {
                        stat = DescStatus.PFree;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = -_theUCbound[i] * oldUpper;
                    }
                    else
                    {
                        stat = DescStatus.POnLower;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = (_theLCbound[i] * currLower) - (_theUCbound[i] * oldUpper);
                    }
                }
                else if (Spx.EQ(newUpper, currLower, eps))
                {
                    stat = DescStatus.PFixed;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = MaxObj(i) * (newUpper - oldUpper);
                }
                else if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                    objChange = _theUCbound[i] * (newUpper - oldUpper);

                break;

            case DescStatus.PFree:
                if (newUpper < Num<R>.Infinity)
                {
                    stat = DescStatus.POnUpper;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = _theUCbound[i] * newUpper;
                }

                break;

            case DescStatus.PFixed:
                if (Spx.NE(newUpper, currLower, eps))
                {
                    stat = DescStatus.POnLower;

                    if (IsInitialized)
                        _theLCbound[i] = MaxObj(i);
                }

                break;

            case DescStatus.DFree:
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DOnBoth:
            case DescStatus.DUndefined:
                if (Rep == Representation.Row && _theShift > R.Zero)
                    ForceRecompNonbasicValue();

                stat = _basis.DualColStatus(i);
                break;

            default:
                throw new SPxInternalCodeException("XCHANG02 This should never happen.");
        }

        if (Rep == Representation.Column)
            UpdateNonbasicValue(objChange);
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void ChangeUpper(VectorBase<R> newUpper, bool scale = false)
    {
        // we better recompute the nonbasic value when changing all upper bounds
        ForceRecompNonbasicValue();

        base.ChangeUpper(newUpper, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            for (int i = 0; i < newUpper.Dim; ++i)
                ChangeUpperStatus(i, Upper(i));

            UnInit();
        }
    }

    public override void ChangeUpper(int i, R newUpper, bool scale = false)
    {
        if (newUpper != (scale ? UpperUnscaled(i) : Upper(i)))
        {
            ForceRecompNonbasicValue();

            R oldUpper = Upper(i);
            base.ChangeUpper(i, newUpper, scale);

            if (_basis.Status > SPxBasisStatus.NoProblem)
            {
                ChangeUpperStatus(i, Upper(i), oldUpper);
                UnInit();
            }
        }
    }

    public override void ChangeBounds(VectorBase<R> newLower, VectorBase<R> newUpper, bool scale = false)
    {
        ChangeLower(newLower, scale);
        ChangeUpper(newUpper, scale);
    }

    public override void ChangeBounds(int i, R newLower, R newUpper, bool scale = false)
    {
        ChangeLower(i, newLower, scale);
        ChangeUpper(i, newUpper, scale);
    }

    /// <summary>update the basis status after a change of the left hand side of row <paramref name="i"/>.</summary>
    public void ChangeLhsStatus(int i, R newLhs, R oldLhs = default)
    {
        ref DescStatus stat = ref _basis.Desc.RowStatus(i);
        R currRhs = Rhs(i);
        R objChange = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        switch (stat)
        {
            case DescStatus.POnLower:
                if (newLhs <= Num<R>.MinusInfinity)
                {
                    if (currRhs >= Num<R>.Infinity)
                    {
                        stat = DescStatus.PFree;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = -_theURbound[i] * oldLhs;
                    }
                    else
                    {
                        stat = DescStatus.POnUpper;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = (_theLRbound[i] * currRhs) - (_theURbound[i] * oldLhs);
                    }
                }
                else if (Spx.EQ(newLhs, currRhs, eps))
                {
                    stat = DescStatus.PFixed;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = MaxRowObj(i) * (newLhs - oldLhs);
                }
                else if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                    objChange = _theURbound[i] * (newLhs - oldLhs);

                break;

            case DescStatus.POnUpper:
                if (Spx.EQ(newLhs, currRhs, eps))
                    stat = DescStatus.PFixed;

                break;

            case DescStatus.PFree:
                if (newLhs > Num<R>.MinusInfinity)
                {
                    stat = DescStatus.POnLower;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = _theURbound[i] * newLhs;
                }

                break;

            case DescStatus.PFixed:
                if (Spx.NE(newLhs, currRhs, eps))
                {
                    stat = DescStatus.POnUpper;

                    if (IsInitialized)
                        _theLRbound[i] = MaxRowObj(i);
                }

                break;

            case DescStatus.DFree:
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DOnBoth:
            case DescStatus.DUndefined:
                if (Rep == Representation.Row && _theShift > R.Zero)
                    ForceRecompNonbasicValue();

                stat = _basis.DualRowStatus(i);
                break;

            default:
                throw new SPxInternalCodeException("XCHANG03 This should never happen.");
        }

        if (Rep == Representation.Column)
            UpdateNonbasicValue(objChange);
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void ChangeLhs(VectorBase<R> newLhs, bool scale = false)
    {
        // we better recompute the nonbasic value when changing all lhs
        ForceRecompNonbasicValue();

        base.ChangeLhs(newLhs, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            for (int i = 0; i < NRows; ++i)
                ChangeLhsStatus(i, Lhs(i));

            UnInit();
        }
    }

    public override void ChangeLhs(int i, R newLhs, bool scale = false)
    {
        if (newLhs != (scale ? LhsUnscaled(i) : Lhs(i)))
        {
            ForceRecompNonbasicValue();

            R oldLhs = Lhs(i);
            base.ChangeLhs(i, newLhs, scale);

            if (_basis.Status > SPxBasisStatus.NoProblem)
            {
                ChangeLhsStatus(i, Lhs(i), oldLhs);
                UnInit();
            }
        }
    }

    /// <summary>update the basis status after a change of the right hand side of row <paramref name="i"/>.</summary>
    public void ChangeRhsStatus(int i, R newRhs, R oldRhs = default)
    {
        ref DescStatus stat = ref _basis.Desc.RowStatus(i);
        R currLhs = Lhs(i);
        R objChange = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        switch (stat)
        {
            case DescStatus.POnUpper:
                if (newRhs >= Num<R>.Infinity)
                {
                    if (currLhs <= Num<R>.MinusInfinity)
                    {
                        stat = DescStatus.PFree;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = -_theLRbound[i] * oldRhs;
                    }
                    else
                    {
                        stat = DescStatus.POnLower;

                        if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                            objChange = (_theURbound[i] * currLhs) - (_theLRbound[i] * oldRhs);
                    }
                }
                else if (Spx.EQ(newRhs, currLhs, eps))
                {
                    stat = DescStatus.PFixed;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = MaxRowObj(i) * (newRhs - oldRhs);
                }
                else if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                    objChange = _theLRbound[i] * (newRhs - oldRhs);

                break;

            case DescStatus.POnLower:
                if (Spx.EQ(newRhs, currLhs, eps))
                    stat = DescStatus.PFixed;

                break;

            case DescStatus.PFree:
                if (newRhs < Num<R>.Infinity)
                {
                    stat = DescStatus.POnUpper;

                    if (_mNonbasicValueUpToDate && Rep == Representation.Column)
                        objChange = _theLRbound[i] * newRhs;
                }

                break;

            case DescStatus.PFixed:
                if (Spx.NE(newRhs, currLhs, eps))
                {
                    stat = DescStatus.POnLower;

                    if (IsInitialized)
                        _theURbound[i] = MaxRowObj(i);
                }

                break;

            case DescStatus.DFree:
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DOnBoth:
            case DescStatus.DUndefined:
                if (Rep == Representation.Row && _theShift > R.Zero)
                    ForceRecompNonbasicValue();

                stat = _basis.DualRowStatus(i);
                break;

            default:
                throw new SPxInternalCodeException("XCHANG04 This should never happen.");
        }

        if (Rep == Representation.Column)
            UpdateNonbasicValue(objChange);
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void ChangeRhs(VectorBase<R> newRhs, bool scale = false)
    {
        // we better recompute the nonbasic value when changing all rhs
        ForceRecompNonbasicValue();

        base.ChangeRhs(newRhs, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            for (int i = 0; i < NRows; ++i)
                ChangeRhsStatus(i, Rhs(i));

            UnInit();
        }
    }

    public override void ChangeRhs(int i, R newRhs, bool scale = false)
    {
        if (newRhs != (scale ? RhsUnscaled(i) : Rhs(i)))
        {
            ForceRecompNonbasicValue();

            R oldRhs = Rhs(i);
            base.ChangeRhs(i, newRhs, scale);

            if (_basis.Status > SPxBasisStatus.NoProblem)
            {
                ChangeRhsStatus(i, Rhs(i), oldRhs);
                UnInit();
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void ChangeRange(VectorBase<R> newLhs, VectorBase<R> newRhs, bool scale = false)
    {
        // we better recompute the nonbasic value when changing all ranges
        ForceRecompNonbasicValue();

        base.ChangeLhs(newLhs, scale);
        base.ChangeRhs(newRhs, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            for (int i = NRows - 1; i >= 0; --i)
            {
                ChangeLhsStatus(i, Lhs(i));
                ChangeRhsStatus(i, Rhs(i));
            }

            UnInit();
        }
    }

    public override void ChangeRange(int i, R newLhs, R newRhs, bool scale = false)
    {
        R oldLhs = Lhs(i);
        R oldRhs = Rhs(i);

        base.ChangeLhs(i, newLhs, scale);

        if (Spx.EQ(newLhs, newRhs, Num<R>.From(_tolerances!.Epsilon)))
            base.ChangeRhs(i, newLhs, scale);
        else
            base.ChangeRhs(i, newRhs, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
        {
            ChangeLhsStatus(i, Lhs(i), oldLhs);
            ChangeRhsStatus(i, Rhs(i), oldRhs);
            UnInit();
        }
    }

    public override void ChangeRow(int i, LPRowBase<R> newRow, bool scale = false)
    {
        ForceRecompNonbasicValue();

        base.ChangeRow(i, newRow, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
            _basis.ChangedRow(i);

        UnInit();
    }

    public override void ChangeCol(int i, LPColBase<R> newCol, bool scale = false)
    {
        if (i < 0)
            return;

        ForceRecompNonbasicValue();

        base.ChangeCol(i, newCol, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
            _basis.ChangedCol(i);

        UnInit();
    }

    public override void ChangeElement(int i, int j, R val, bool scale = false)
    {
        if (i < 0 || j < 0)
            return;

        ForceRecompNonbasicValue();

        base.ChangeElement(i, j, val, scale);

        if (_basis.Status > SPxBasisStatus.NoProblem)
            _basis.ChangedElement(i, j);

        UnInit();
    }

    public override void ChangeSense(SPxSense sns)
    {
        base.ChangeSense(sns);

        UnInit();
    }
}
