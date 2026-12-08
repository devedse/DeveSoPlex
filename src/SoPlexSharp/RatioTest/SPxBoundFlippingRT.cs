// Port of spxboundflippingrt.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Bound flipping ratio test ("long step" rule) for the dual simplex; based on the fast ratio test.</summary>
public sealed class SPxBoundFlippingRT<R> : SPxFastRT<R> where R : struct, INumber<R>
{
    private const int MaxRelaxCount = 2;   // SOPLEX_MAX_RELAX_COUNT
    private const int LongStepFreq = 100;  // SOPLEX_LONGSTEP_FREQ

    private enum BreakpointSource
    {
        FVec = -1,
        PVec = 0,
        CoPVec = 1,
    }

    private struct Breakpoint
    {
        public R Val;
        public int Idx;
        public BreakpointSource Src;
    }

    /// <summary>Compare class for breakpoints</summary>
    private readonly struct BreakpointCompare : ISpxComparator<Breakpoint>
    {
        public int Compare(Breakpoint i, Breakpoint j)
        {
            if (i.Val < j.Val)
                return -1;

            if (i.Val > j.Val)
                return 1;

            return 0;
        }
    }

    private bool _enableBoundFlips;
    private bool _enableRowBoundFlips;
    private R _flipPotential;
    private int _relaxCount;
    private Breakpoint[] _breakpoints;
    private readonly SSVectorBase<R> _updPrimRhs;
    private readonly SSVectorBase<R> _updPrimVec;

    public SPxBoundFlippingRT() : base("Bound Flipping")
    {
        _enableBoundFlips = true;
        _enableRowBoundFlips = false;
        _flipPotential = R.One;
        _relaxCount = 0;
        _breakpoints = new Breakpoint[10];
        _updPrimRhs = new SSVectorBase<R>(0);
        _updPrimVec = new SSVectorBase<R>(0);
    }

    public SPxBoundFlippingRT(SPxBoundFlippingRT<R> old) : base(old)
    {
        _enableBoundFlips = old._enableBoundFlips;
        _enableRowBoundFlips = old._enableRowBoundFlips;
        _flipPotential = R.One;
        _relaxCount = 0;
        _breakpoints = new Breakpoint[10];
        _updPrimRhs = new SSVectorBase<R>(0);
        _updPrimVec = new SSVectorBase<R>(0);
    }

    public override SPxRatioTester<R> Clone() => new SPxBoundFlippingRT<R>(this);

    public void UseBoundFlips(bool bf) => _enableBoundFlips = bf;

    public void UseBoundFlipsRow(bool bf) => _enableRowBoundFlips = bf;

    /// <summary>perform necessary bound flips to restore dual feasibility</summary>
    private void FlipAndUpdate(ref int nflips)
    {
        Debug.Assert(nflips > 0);
        SPxSolverBase<R> solver = _thesolver!;

        // number of bound flips that are not performed
        int skipped;

        _updPrimRhs.Setup();
        _updPrimRhs.ReDim(solver.Dim());
        _updPrimVec.ReDim(solver.Dim());
        _updPrimRhs.Clear();
        _updPrimVec.Clear();

        skipped = 0;

        for (int i = 0; i < nflips; ++i)
        {
            int idx;
            idx = _breakpoints[i].Idx;

            if (idx < 0)
            {
                ++skipped;
                continue;
            }

            R range;
            R upper;
            R lower;
            R objChange = R.Zero;
            DescStatus stat;
            BasisDesc ds = solver._basis.Desc;

            range = R.Zero;

            if (_breakpoints[i].Src == BreakpointSource.PVec)
            {
                Debug.Assert(solver.Rep == Representation.Column);
                stat = ds.Status(idx);
                upper = solver.Upper(idx);
                lower = solver.Lower(idx);

                switch (stat)
                {
                    case DescStatus.POnUpper:
                        ds.Status(idx) = DescStatus.POnLower;
                        range = lower - upper;
                        Debug.Assert(solver._theLbound[idx] == Num<R>.MinusInfinity);
                        solver._theLbound[idx] = solver._theUbound[idx];
                        solver._theUbound[idx] = Num<R>.Infinity;
                        objChange = range * solver._theLbound[idx];
                        break;

                    case DescStatus.POnLower:
                        ds.Status(idx) = DescStatus.POnUpper;
                        range = upper - lower;
                        Debug.Assert(solver._theUbound[idx] == Num<R>.Infinity);
                        solver._theUbound[idx] = solver._theLbound[idx];
                        solver._theLbound[idx] = Num<R>.MinusInfinity;
                        objChange = range * solver._theUbound[idx];
                        break;

                    default:
                        ++skipped;

                        if (solver.spxout != null && solver.spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                        {
                            solver.spxout.Out.Write("PVEC unexpected status: ").Write((int)stat)
                                .Write(" index: ").Write(idx)
                                .Write(" val: ").Write(solver.PVec()[idx])
                                .Write(" upd: ").Write(solver.PVec().Delta[idx])
                                .Write(" lower: ").Write(lower)
                                .Write(" upper: ").Write(upper)
                                .Write(" bp.val: ").Write(_breakpoints[i].Val).Endl();
                            solver.spxout.End(old);
                        }

                        break;
                }

                Debug.Assert(R.Abs(range) < Num<R>.From(1e20));
                _updPrimRhs.MultAddSV(range, solver.Vector(idx));

                if (objChange != R.Zero)
                    solver.UpdateNonbasicValue(objChange);
            }
            else if (_breakpoints[i].Src == BreakpointSource.CoPVec)
            {
                Debug.Assert(solver.Rep == Representation.Column);
                stat = ds.CoStatus(idx);
                upper = solver.Rhs(idx);
                lower = solver.Lhs(idx);

                switch (stat)
                {
                    case DescStatus.POnUpper:
                        ds.CoStatus(idx) = DescStatus.POnLower;
                        range = lower - upper;
                        Debug.Assert(solver._theCoUbound[idx] == Num<R>.Infinity);
                        solver._theCoUbound[idx] = -solver._theCoLbound[idx];
                        solver._theCoLbound[idx] = Num<R>.MinusInfinity;
                        objChange = range * solver._theCoUbound[idx];
                        break;

                    case DescStatus.POnLower:
                        ds.CoStatus(idx) = DescStatus.POnUpper;
                        range = upper - lower;
                        Debug.Assert(solver._theCoLbound[idx] == Num<R>.MinusInfinity);
                        solver._theCoLbound[idx] = -solver._theCoUbound[idx];
                        solver._theCoUbound[idx] = Num<R>.Infinity;
                        objChange = range * solver._theCoLbound[idx];
                        break;

                    default:
                        ++skipped;

                        if (solver.spxout != null && solver.spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                        {
                            solver.spxout.Out.Write("COPVEC unexpected status: ").Write((int)stat)
                                .Write(" index: ").Write(idx)
                                .Write(" val: ").Write(solver.CoPvec()[idx])
                                .Write(" upd: ").Write(solver.CoPvec().Delta[idx])
                                .Write(" lower: ").Write(lower)
                                .Write(" upper: ").Write(upper)
                                .Write(" bp.val: ").Write(_breakpoints[i].Val).Endl();
                            solver.spxout.End(old);
                        }

                        break;
                }

                Debug.Assert(R.Abs(range) < Num<R>.From(1e20));
                _updPrimRhs.SetValue(idx, _updPrimRhs[idx] - range);

                if (objChange != R.Zero)
                    solver.UpdateNonbasicValue(objChange);
            }
            else if (_breakpoints[i].Src == BreakpointSource.FVec)
            {
                Debug.Assert(solver.Rep == Representation.Row);
                SPxId baseId = solver._basis.BaseId(idx);
                int idNumber;

                if (baseId.IsSPxRowId)
                {
                    idNumber = solver.Number(new SPxRowId(baseId));
                    stat = ds.RowStatus(idNumber);
                    upper = solver.Rhs(idNumber);
                    lower = solver.Lhs(idNumber);

                    switch (stat)
                    {
                        case DescStatus.POnUpper:
                            ds.RowStatus(idNumber) = DescStatus.POnLower;
                            range = upper - lower;
                            Debug.Assert(solver._theUBbound[idx] == Num<R>.Infinity);
                            solver._theUBbound[idx] = -solver._theLBbound[idx];
                            solver._theLBbound[idx] = Num<R>.MinusInfinity;
                            break;

                        case DescStatus.POnLower:
                            ds.RowStatus(idNumber) = DescStatus.POnUpper;
                            range = lower - upper;
                            Debug.Assert(solver._theLBbound[idx] == Num<R>.MinusInfinity);
                            solver._theLBbound[idx] = -solver._theUBbound[idx];
                            solver._theUBbound[idx] = Num<R>.Infinity;
                            break;

                        default:
                            ++skipped;
                            WarnFVec("unexpected basis status: ", stat, idx, lower, upper, i);
                            break;
                    }
                }
                else
                {
                    Debug.Assert(baseId.IsSPxColId);
                    idNumber = solver.Number(new SPxColId(baseId));
                    stat = ds.ColStatus(idNumber);
                    upper = solver.Upper(idNumber);
                    lower = solver.Lower(idNumber);

                    switch (stat)
                    {
                        case DescStatus.POnUpper:
                            ds.ColStatus(idNumber) = DescStatus.POnLower;
                            range = upper - lower;
                            Debug.Assert(solver._theUBbound[idx] == Num<R>.Infinity);
                            solver._theUBbound[idx] = -solver._theLBbound[idx];
                            solver._theLBbound[idx] = Num<R>.MinusInfinity;
                            break;

                        case DescStatus.POnLower:
                            ds.ColStatus(idNumber) = DescStatus.POnUpper;
                            range = lower - upper;
                            Debug.Assert(solver._theLBbound[idx] == Num<R>.MinusInfinity);
                            solver._theLBbound[idx] = -solver._theUBbound[idx];
                            solver._theUBbound[idx] = Num<R>.Infinity;
                            break;

                        default:
                            ++skipped;
                            WarnFVec("FVEC unexpected status: ", stat, idx, lower, upper, i);
                            break;
                    }
                }

                Debug.Assert(R.Abs(range) < Num<R>.From(1e20));
                Debug.Assert(_updPrimRhs[idx] == R.Zero);
                _updPrimRhs.Add(idx, range);
            }
        }

        nflips -= skipped;

        if (nflips > 0)
        {
            if (solver.Rep == Representation.Row)
            {
                Debug.Assert(_type == SimplexType.Enter);
                solver._theCoPrhs.MinusAssign(_updPrimRhs);
                solver.Setup4coSolve2(_updPrimVec, _updPrimRhs);
            }
            else
            {
                Debug.Assert(solver.Rep == Representation.Column);
                Debug.Assert(_type == SimplexType.Leave);
                solver._theFrhs.MinusAssign(_updPrimRhs);
                solver.Setup4solve2(_updPrimVec, _updPrimRhs);
            }
        }
    }

    private void WarnFVec(string msg, DescStatus stat, int idx, R lower, R upper, int i)
    {
        SPxSolverBase<R> solver = _thesolver!;

        if (solver.spxout != null && solver.spxout.Begin(SPxOut.Verbosity.Warning, out var old))
        {
            solver.spxout.Out.Write(msg).Write((int)stat)
                .Write(" index: ").Write(idx)
                .Write(" val: ").Write(solver.FVec()[idx])
                .Write(" upd: ").Write(solver.FVec().Delta[idx])
                .Write(" lower: ").Write(lower)
                .Write(" upper: ").Write(upper)
                .Write(" bp.val: ").Write(_breakpoints[i].Val).Endl();
            solver.spxout.End(old);
        }
    }

    /// <summary>store all available pivots/breakpoints in an array (positive step direction)</summary>
    private void CollectBreakpointsMax(ref int nBp, ref int minIdx, int[] idx, int nnz, R[] upd, R[] vec, R[] upp,
        R[] low, BreakpointSource src)
    {
        R minVal;
        R curVal;
        R eps = EpsilonZero();

        minVal = (nBp == 0) ? Num<R>.Infinity : _breakpoints[minIdx].Val;

        for (int k = 0; k < nnz; ++k)
        {
            int i = idx[k];
            R x = upd[i];

            if (x > eps)
            {
                if (upp[i] < Num<R>.Infinity)
                {
                    R y = upp[i] - vec[i];
                    curVal = (y <= R.Zero) ? _fastDelta / x : (y + _fastDelta) / x;
                    Debug.Assert(curVal > R.Zero);

                    _breakpoints[nBp].Idx = i;
                    _breakpoints[nBp].Src = src;
                    _breakpoints[nBp].Val = curVal;

                    if (curVal < minVal)
                    {
                        minVal = curVal;
                        minIdx = nBp;
                    }

                    nBp++;
                }
            }
            else if (x < -eps)
            {
                if (low[i] > Num<R>.MinusInfinity)
                {
                    R y = low[i] - vec[i];
                    curVal = (y >= R.Zero) ? -_fastDelta / x : (y - _fastDelta) / x;
                    Debug.Assert(curVal > R.Zero);

                    _breakpoints[nBp].Idx = i;
                    _breakpoints[nBp].Src = src;
                    _breakpoints[nBp].Val = curVal;

                    if (curVal < minVal)
                    {
                        minVal = curVal;
                        minIdx = nBp;
                    }

                    nBp++;
                }
            }

            if (nBp >= _breakpoints.Length)
                Array.Resize(ref _breakpoints, nBp * 2);
        }
    }

    /// <summary>store all available pivots/breakpoints in an array (negative step direction)</summary>
    private void CollectBreakpointsMin(ref int nBp, ref int minIdx, int[] idx, int nnz, R[] upd, R[] vec, R[] upp,
        R[] low, BreakpointSource src)
    {
        R minVal;
        R curVal;
        R eps = EpsilonZero();

        minVal = (nBp == 0) ? Num<R>.Infinity : _breakpoints[minIdx].Val;

        for (int k = 0; k < nnz; ++k)
        {
            int i = idx[k];
            R x = upd[i];

            if (x > eps)
            {
                if (low[i] > Num<R>.MinusInfinity)
                {
                    R y = low[i] - vec[i];

                    curVal = (y >= R.Zero) ? _fastDelta / x : (_fastDelta - y) / x;
                    Debug.Assert(curVal > R.Zero);

                    _breakpoints[nBp].Idx = i;
                    _breakpoints[nBp].Src = src;
                    _breakpoints[nBp].Val = curVal;

                    if (curVal < minVal)
                    {
                        minVal = curVal;
                        minIdx = nBp;
                    }

                    nBp++;
                }
            }
            else if (x < -eps)
            {
                if (upp[i] < Num<R>.Infinity)
                {
                    R y = upp[i] - vec[i];
                    curVal = (y <= R.Zero) ? -_fastDelta / x : -(y + _fastDelta) / x;
                    Debug.Assert(curVal > R.Zero);

                    _breakpoints[nBp].Idx = i;
                    _breakpoints[nBp].Src = src;
                    _breakpoints[nBp].Val = curVal;

                    if (curVal < minVal)
                    {
                        minVal = curVal;
                        minIdx = nBp;
                    }

                    nBp++;
                }
            }

            if (nBp >= _breakpoints.Length)
                Array.Resize(ref _breakpoints, nBp * 2);
        }
    }

    /// <summary>get values for entering index and perform shifts if necessary</summary>
    private bool GetData(ref R val, ref SPxId enterId, int idx, R stab, R degeneps, R[] upd, R[] vec, R[] low,
        R[] upp, BreakpointSource src, R max)
    {
        SPxSolverBase<R> solver = _thesolver!;

        if (src == BreakpointSource.PVec)
        {
            solver.PVec()[idx] = solver.Vector(idx) * solver.CoPvec();
            R x = upd[idx];

            // skip breakpoint if it is too small
            if (R.Abs(x) < stab)
                return false;

            enterId = solver.Id(idx);
            val = (max * x > R.Zero) ? upp[idx] : low[idx];
            val = (val - vec[idx]) / x;

            if (upp[idx] == low[idx])
            {
                val = R.Zero;

                if (vec[idx] > upp[idx])
                    solver._theShift += vec[idx] - upp[idx];
                else
                    solver._theShift += low[idx] - vec[idx];

                solver.UpBound()[idx] = solver.LpBound()[idx] = vec[idx];
            }
            else if ((max > R.Zero && val < -degeneps) || (max < R.Zero && val > degeneps))
            {
                val = R.Zero;

                if (max * x > R.Zero)
                    solver.ShiftUPbound(idx, vec[idx]);
                else
                    solver.ShiftLPbound(idx, vec[idx]);
            }
        }
        else // src == COPVEC
        {
            R x = upd[idx];

            if (R.Abs(x) < stab)
                return false;

            enterId = solver.CoId(idx);
            val = (max * x > R.Zero) ? upp[idx] : low[idx];
            val = (val - vec[idx]) / x;

            if (upp[idx] == low[idx])
            {
                val = R.Zero;

                if (vec[idx] > upp[idx])
                    solver._theShift += vec[idx] - upp[idx];
                else
                    solver._theShift += low[idx] - vec[idx];

                solver.UcBound()[idx] = solver.LcBound()[idx] = vec[idx];
            }
            else if ((max > R.Zero && val < -degeneps) || (max < R.Zero && val > degeneps))
            {
                val = R.Zero;

                if (max * x > R.Zero)
                    solver.ShiftUCbound(idx, vec[idx]);
                else
                    solver.ShiftLCbound(idx, vec[idx]);
            }
        }

        return true;
    }

    /// <summary>get values for leaving index and perform shifts if necessary</summary>
    private bool GetData(ref R val, ref int leaveIdx, int idx, R stab, R degeneps, R[] upd, R[] vec, R[] low,
        R[] upp, BreakpointSource src, R max)
    {
        Debug.Assert(src == BreakpointSource.FVec);
        SPxSolverBase<R> solver = _thesolver!;

        R x = upd[idx];

        // skip breakpoint if it is too small
        if (R.Abs(x) < stab)
            return false;

        leaveIdx = idx;
        val = (max * x > R.Zero) ? upp[idx] : low[idx];
        val = (val - vec[idx]) / x;

        if (upp[idx] == low[idx])
        {
            val = R.Zero;
            solver.ShiftLBbound(idx, vec[idx]);
            solver.ShiftUBbound(idx, vec[idx]);
        }
        else if ((max > R.Zero && val < -degeneps) || (max < R.Zero && val > degeneps))
        {
            val = R.Zero;

            if (solver._basis.DualStatus(solver._basis.BaseId(idx)) != DescStatus.DOnBoth)
            {
                if (max * x > R.Zero)
                    solver.ShiftUBbound(idx, vec[idx]);
                else
                    solver.ShiftLBbound(idx, vec[idx]);
            }
        }

        return true;
    }

    public override SPxId SelectEnter(ref R val, int leaveIdx, bool polish = false)
    {
        SPxSolverBase<R> solver = _thesolver!;
        Debug.Assert(_type == SimplexType.Leave);
        Debug.Assert(solver._boundflips == 0);

        // reset the history and try again to do some long steps
        if (solver._leaveCount % LongStepFreq == 0)
            _flipPotential = R.One;

        if (!_enableBoundFlips || polish || solver.Rep == Representation.Row || _flipPotential <= R.Zero)
            return base.SelectEnter(ref val, leaveIdx, polish);

        R[] pvec = solver.PVec().Values;
        R[] pupd = solver.PVec().Delta.Values;
        int[] pidx = solver.PVec().Delta.IndexMem;
        int pupdnnz = solver.PVec().Delta.Size;
        R[] lpb = solver.LpBound().Values;
        R[] upb = solver.UpBound().Values;

        R[] cvec = solver.CoPvec().Values;
        R[] cupd = solver.CoPvec().Delta.Values;
        int[] cidx = solver.CoPvec().Delta.IndexMem;
        int cupdnnz = solver.CoPvec().Delta.Size;
        R[] lcb = solver.LcBound().Values;
        R[] ucb = solver.UcBound().Values;

        R max;

        // index in breakpoint array of minimal value (i.e. choice of normal RT)
        int minIdx;

        // temporary breakpoint data structure to make swaps possible
        Breakpoint tmp;

        // most stable pivot value in candidate set
        R moststable;

        // initialize invalid enterId
        SPxId enterId = new();

        // slope of objective function improvement
        R slope;

        // number of found breakpoints
        int nBp;

        // number of passed breakpoints
        int npassedBp;

        R degeneps;
        R stab;
        bool instable;

        max = val;
        val = R.Zero;
        moststable = R.Zero;
        nBp = 0;
        minIdx = -1;

        // get breakpoints and and determine the index of the minimal value
        if (max > R.Zero)
        {
            CollectBreakpointsMax(ref nBp, ref minIdx, pidx, pupdnnz, pupd, pvec, upb, lpb, BreakpointSource.PVec);
            CollectBreakpointsMax(ref nBp, ref minIdx, cidx, cupdnnz, cupd, cvec, ucb, lcb, BreakpointSource.CoPVec);
        }
        else
        {
            CollectBreakpointsMin(ref nBp, ref minIdx, pidx, pupdnnz, pupd, pvec, upb, lpb, BreakpointSource.PVec);
            CollectBreakpointsMin(ref nBp, ref minIdx, cidx, cupdnnz, cupd, cvec, ucb, lcb, BreakpointSource.CoPVec);
        }

        if (nBp == 0)
        {
            val = max;
            return enterId;
        }

        Debug.Assert(minIdx >= 0);

        // swap smallest breakpoint to the front to skip the sorting phase if no bound flip is possible
        tmp = _breakpoints[minIdx];
        _breakpoints[minIdx] = _breakpoints[0];
        _breakpoints[0] = tmp;

        // get initial slope
        slope = R.Abs(solver.FTest()[leaveIdx]);

        if (slope == R.Zero)
        {
            // this may only happen if SoPlex decides to make an instable pivot
            Debug.Assert(solver._instableLeaveNum >= 0);
            // restore original slope
            slope = R.Abs(solver._instableLeaveVal);
        }

        BreakpointCompare compare = default;

        // pointer to end of sorted part of breakpoints
        int sorted = 1;
        // minimum number of entries that are supposed to be sorted by partial sort
        int sortsize = 4;

        // get all skipable breakpoints
        for (npassedBp = 0; npassedBp < nBp && slope > R.Zero; ++npassedBp)
        {
            // sort breakpoints only partially to save time
            if (npassedBp >= sorted)
                sorted = Sorter.QuickSortPart(_breakpoints.AsSpan(), compare, sorted, nBp, sortsize);

            int i = _breakpoints[npassedBp].Idx;

            // compute new slope
            if (_breakpoints[npassedBp].Src == BreakpointSource.PVec)
            {
                if (solver.IsBasic(i))
                {
                    // mark basic indices
                    _breakpoints[npassedBp].Idx = -1;
                    solver.PVec().Delta.ClearIdx(i);
                }
                else
                {
                    R absupd = R.Abs(pupd[i]);
                    slope -= (solver.Upper(i) * absupd) - (solver.Lower(i) * absupd);

                    // get most stable pivot
                    if (absupd > moststable)
                        moststable = absupd;
                }
            }
            else
            {
                Debug.Assert(_breakpoints[npassedBp].Src == BreakpointSource.CoPVec);

                if (solver.IsCoBasic(i))
                {
                    // mark basic indices
                    _breakpoints[npassedBp].Idx = -1;
                    solver.CoPvec().Delta.ClearIdx(i);
                }
                else
                {
                    R absupd = R.Abs(cupd[i]);
                    slope -= (solver.Rhs(i) * absupd) - (solver.Lhs(i) * absupd);

                    if (absupd > moststable)
                        moststable = absupd;
                }
            }
        }

        --npassedBp;
        Debug.Assert(npassedBp >= 0);

        // check for unboundedness/infeasibility
        if (slope > _delta && npassedBp >= nBp - 1)
        {
            _flipPotential -= Num<R>.From(0.5);
            val = max;
            return base.SelectEnter(ref val, leaveIdx);
        }

        // try to get a more stable pivot by looking at those with similar step length
        int stableBp;              // index to walk over additional breakpoints (after slope change)
        int bestBp = -1;           // breakpoints index with best possible stability
        R bestDelta = _breakpoints[npassedBp].Val;  // best step length (after bound flips)

        for (stableBp = npassedBp + 1; stableBp < nBp; ++stableBp)
        {
            R stableDelta = R.Zero;

            // get next breakpoints in increasing order
            if (stableBp >= sorted)
                sorted = Sorter.QuickSortPart(_breakpoints.AsSpan(), compare, sorted, nBp, sortsize);

            int idx = _breakpoints[stableBp].Idx;

            if (_breakpoints[stableBp].Src == BreakpointSource.PVec)
            {
                if (solver.IsBasic(idx))
                {
                    // mark basic indices
                    _breakpoints[stableBp].Idx = -1;
                    solver.PVec().Delta.ClearIdx(idx);
                    continue;
                }

                R x = pupd[idx];

                if (R.Abs(x) > moststable)
                {
                    solver.PVec()[idx] = solver.Vector(idx) * solver.CoPvec();
                    stableDelta = (x > R.Zero) ? upb[idx] : lpb[idx];
                    stableDelta = (stableDelta - pvec[idx]) / x;

                    if (stableDelta <= bestDelta)
                    {
                        moststable = R.Abs(x);
                        bestBp = stableBp;
                    }
                }
            }
            else
            {
                if (solver.IsCoBasic(idx))
                {
                    // mark basic indices
                    _breakpoints[stableBp].Idx = -1;
                    solver.CoPvec().Delta.ClearIdx(idx);
                    continue;
                }

                R x = cupd[idx];

                if (R.Abs(x) > moststable)
                {
                    stableDelta = (x > R.Zero) ? ucb[idx] : lcb[idx];
                    stableDelta = (stableDelta - cvec[idx]) / x;

                    if (stableDelta <= bestDelta)
                    {
                        moststable = R.Abs(x);
                        bestBp = stableBp;
                    }
                }
            }

            // stop searching if the step length is too big
            if (stableDelta > _delta + bestDelta)
                break;
        }

        degeneps = _fastDelta / moststable;  /* as in SPxFastRT */
        // get stability requirements
        instable = solver._instableLeave;
        Debug.Assert(!instable || solver._instableLeaveNum >= 0);
        R lowstab = ScaleEps(LowStab);
        stab = instable ? lowstab : MinStability(moststable);

        bool foundStable = false;

        if (bestBp >= 0)
        {
            // found a more stable pivot
            if (moststable > stab)
            {
                // stability requirements are satisfied
                int idx = _breakpoints[bestBp].Idx;
                Debug.Assert(idx >= 0);

                if (_breakpoints[bestBp].Src == BreakpointSource.PVec)
                    foundStable = GetData(ref val, ref enterId, idx, stab, degeneps, pupd, pvec, lpb, upb, BreakpointSource.PVec, max);
                else
                    foundStable = GetData(ref val, ref enterId, idx, stab, degeneps, cupd, cvec, lcb, ucb, BreakpointSource.CoPVec, max);
            }
        }
        else
        {
            // scan passed breakpoints from back to front and stop as soon as a good one is found
            while (!foundStable && npassedBp >= 0)
            {
                int idx = _breakpoints[npassedBp].Idx;

                // only look for non-basic variables
                if (idx >= 0)
                {
                    if (_breakpoints[npassedBp].Src == BreakpointSource.PVec)
                        foundStable = GetData(ref val, ref enterId, idx, stab, degeneps, pupd, pvec, lpb, upb, BreakpointSource.PVec, max);
                    else
                        foundStable = GetData(ref val, ref enterId, idx, stab, degeneps, cupd, cvec, lcb, ucb, BreakpointSource.CoPVec, max);
                }

                --npassedBp;
            }

            ++npassedBp;
        }

        if (!foundStable)
        {
            Debug.Assert(!enterId.IsValid);

            if (_relaxCount < MaxRelaxCount)
            {
                Relax();
                ++_relaxCount;

                // restore original value
                val = max;
                // try again with relaxed delta
                return SelectEnter(ref val, leaveIdx);
            }
            else
            {
                return enterId;
            }
        }
        else
        {
            _relaxCount = 0;
            Tighten();
        }

        // flip bounds of skipped breakpoints only if a nondegenerate step is to be performed
        if (npassedBp > 0 && R.Abs(_breakpoints[npassedBp].Val) > _fastDelta)
        {
            FlipAndUpdate(ref npassedBp);
            solver._boundflips = npassedBp;

            if (npassedBp >= 10)
                _flipPotential = R.One;
            else
                _flipPotential -= Num<R>.From(0.05);
        }
        else
        {
            solver._boundflips = 0;
            _flipPotential -= Num<R>.From(0.1);
        }

        return enterId;
    }

    public override int SelectLeave(ref R val, R enterTest, bool polish = false)
    {
        SPxSolverBase<R> solver = _thesolver!;
        Debug.Assert(_type == SimplexType.Enter);
        Debug.Assert(solver._boundflips == 0);

        // reset the history and try again to do some long steps
        if (solver._enterCount % LongStepFreq == 0)
            _flipPotential = R.One;

        if (polish || !_enableBoundFlips || !_enableRowBoundFlips || solver.Rep == Representation.Column
            || _flipPotential <= R.Zero)
            return base.SelectLeave(ref val, enterTest, polish);

        R[] vec = solver.FVec().Values;
        R[] upd = solver.FVec().Delta.Values;
        int[] idx = solver.FVec().Delta.IndexMem;
        int updnnz = solver.FVec().Delta.Size;
        R[] lb = solver.LbBound().Values;
        R[] ub = solver.UbBound().Values;

        R max;

        // index in breakpoint array of minimal value (i.e. choice of normal RT)
        int minIdx;

        // temporary breakpoint data structure to make swaps possible
        Breakpoint tmp;

        // most stable pivot value in candidate set
        R moststable;

        // initialize invalid leaving index
        int leaveIdx = -1;

        // slope of objective function improvement
        R slope;

        // number of found breakpoints
        int nBp;

        // number of passed breakpoints
        int npassedBp;

        R degeneps;
        R stab;
        bool instable;

        max = val;
        val = R.Zero;
        moststable = R.Zero;
        nBp = 0;
        minIdx = -1;

        Debug.Assert(solver.FVec().Delta.IsSetup());

        // get breakpoints and and determine the index of the minimal value
        if (max > R.Zero)
            CollectBreakpointsMax(ref nBp, ref minIdx, idx, updnnz, upd, vec, ub, lb, BreakpointSource.FVec);
        else
            CollectBreakpointsMin(ref nBp, ref minIdx, idx, updnnz, upd, vec, ub, lb, BreakpointSource.FVec);

        // return -1 if no BP was found
        if (nBp == 0)
        {
            val = max;
            return leaveIdx;
        }

        Debug.Assert(minIdx >= 0);

        // swap smallest breakpoint to the front to skip the sorting phase if no bound flip is possible
        tmp = _breakpoints[minIdx];
        _breakpoints[minIdx] = _breakpoints[0];
        _breakpoints[0] = tmp;

        // get initial slope
        slope = R.Abs(enterTest);

        if (slope == R.Zero)
        {
            // this may only happen if SoPlex decides to make an instable pivot
            Debug.Assert(solver._instableEnterId.IsValid);
            // restore original slope
            slope = solver._instableEnterVal;
        }

        BreakpointCompare compare = default;

        // pointer to end of sorted part of breakpoints
        int sorted = 1;
        // minimum number of entries that are supposed to be sorted by partial sort
        int sortsize = 4;

        // get all skipable breakpoints
        for (npassedBp = 0; npassedBp < nBp && slope > R.Zero; ++npassedBp)
        {
            // sort breakpoints only partially to save time
            if (npassedBp >= sorted)
                sorted = Sorter.QuickSortPart(_breakpoints.AsSpan(), compare, sorted, nBp, sortsize);

            Debug.Assert(_breakpoints[npassedBp].Src == BreakpointSource.FVec);
            int breakpointidx = _breakpoints[npassedBp].Idx;
            // compute new slope
            R upper;
            R lower;
            R absupd = R.Abs(upd[breakpointidx]);
            SPxId baseId = solver._basis.BaseId(breakpointidx);
            int i = solver.Number(baseId);

            if (baseId.IsSPxColId)
            {
                upper = solver.Upper(i);
                lower = solver.Lower(i);
            }
            else
            {
                Debug.Assert(baseId.IsSPxRowId);
                upper = solver.Rhs(i);
                lower = solver.Lhs(i);
            }

            slope -= (upper * absupd) - (lower * absupd);

            // get most stable pivot
            if (absupd > moststable)
                moststable = absupd;
        }

        --npassedBp;
        Debug.Assert(npassedBp >= 0);

        // check for unboundedness/infeasibility
        if (slope > _delta && npassedBp >= nBp - 1)
        {
            _flipPotential -= Num<R>.From(0.5);
            val = max;
            return base.SelectLeave(ref val, enterTest);
        }

        // try to get a more stable pivot by looking at those with similar step length
        int stableBp;              // index to walk over additional breakpoints (after slope change)
        int bestBp = -1;           // breakpoints index with best possible stability
        R bestDelta = _breakpoints[npassedBp].Val;  // best step length (after bound flips)

        for (stableBp = npassedBp + 1; stableBp < nBp; ++stableBp)
        {
            R stableDelta = R.Zero;

            // get next breakpoints in increasing order
            if (stableBp >= sorted)
                sorted = Sorter.QuickSortPart(_breakpoints.AsSpan(), compare, sorted, nBp, sortsize);

            int breakpointidx = _breakpoints[stableBp].Idx;
            Debug.Assert(_breakpoints[stableBp].Src == BreakpointSource.FVec);
            R x = upd[breakpointidx];

            if (R.Abs(x) > moststable)
            {
                stableDelta = (x > R.Zero) ? ub[breakpointidx] : lb[breakpointidx];
                stableDelta = (stableDelta - vec[breakpointidx]) / x;

                if (stableDelta <= bestDelta)
                {
                    moststable = R.Abs(x);
                    bestBp = stableBp;
                }
            }
            // stop searching if the step length is too big
            else if (stableDelta > _delta + bestDelta)
                break;
        }

        degeneps = _fastDelta / moststable;  /* as in SPxFastRT */
        // get stability requirements
        instable = solver._instableEnter;
        Debug.Assert(!instable || solver._instableEnterId.IsValid);
        R lowstab = ScaleEps(LowStab);
        stab = instable ? lowstab : MinStability(moststable);

        bool foundStable = false;

        if (bestBp >= 0)
        {
            // found a more stable pivot
            if (moststable > stab)
            {
                // stability requirements are satisfied
                int breakpointidx = _breakpoints[bestBp].Idx;
                Debug.Assert(breakpointidx >= 0);
                foundStable = GetData(ref val, ref leaveIdx, breakpointidx, moststable, degeneps, upd, vec, lb, ub,
                    BreakpointSource.FVec, max);
            }
        }
        else
        {
            // scan passed breakpoints from back to front and stop as soon as a good one is found
            while (!foundStable && npassedBp >= 0)
            {
                int breakpointidx = _breakpoints[npassedBp].Idx;

                // only look for non-basic variables
                if (breakpointidx >= 0)
                {
                    foundStable = GetData(ref val, ref leaveIdx, breakpointidx, moststable, degeneps, upd, vec, lb, ub,
                        BreakpointSource.FVec, max);
                }

                --npassedBp;
            }

            ++npassedBp;
        }

        if (!foundStable)
        {
            Debug.Assert(leaveIdx < 0);

            if (_relaxCount < MaxRelaxCount)
            {
                Relax();
                ++_relaxCount;
                // restore original value
                val = max;
                // try again with relaxed delta
                return SelectLeave(ref val, enterTest);
            }
            else
            {
                return leaveIdx;
            }
        }
        else
        {
            _relaxCount = 0;
            Tighten();
        }

        // flip bounds of skipped breakpoints only if a nondegenerate step is to be performed
        if (npassedBp > 0 && R.Abs(_breakpoints[npassedBp].Val) > _fastDelta)
        {
            FlipAndUpdate(ref npassedBp);
            solver._boundflips = npassedBp;

            if (npassedBp >= 10)
                _flipPotential = R.One;
            else
                _flipPotential -= Num<R>.From(0.05);
        }
        else
        {
            solver._boundflips = 0;
            _flipPotential -= Num<R>.From(0.1);
        }

        return leaveIdx;
    }
}
