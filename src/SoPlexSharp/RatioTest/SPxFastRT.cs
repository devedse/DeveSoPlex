// Port of spxfastrt.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Fast shifting ratio test (two phase, Harris-like with stability tests).</summary>
public class SPxFastRT<R> : SPxRatioTester<R> where R : struct, INumber<R>
{
    protected const double MinStabConst = 1e-5;   // SOPLEX_MINSTAB
    protected const double LowStab = 1e-10;       // SOPLEX_LOWSTAB
    protected const int Tries = 2;                // SOPLEX_TRIES
    protected const double ShortVal = 1e-5;       // SOPLEX_SHORTVAL
    protected const double DeltaShift = 1e-5;     // SOPLEX_DELTA_SHIFT
    protected const double FastRtEpsilon = 1e-10; // SOPLEX_EPSILON

    /// <summary>parameter for computing minimum stability requirement</summary>
    protected R _minStab;
    /// <summary>zero tolerance used by the ratio tester</summary>
    protected R _epsilon;
    /// <summary>currently allowed infeasibility.</summary>
    protected R _fastDelta;
    /// <summary>flag used in methods minSelect/maxSelect to retrieve correct basis status</summary>
    protected bool _iscoid;

    public SPxFastRT() : this("Fast") { }

    /// <summary>bound flipping constructor</summary>
    public SPxFastRT(string name) : base(name)
    {
        _minStab = Num<R>.From(Spx.DefaultBndViol);
        _epsilon = Num<R>.From(Spx.DefaultEpsZero);
        _fastDelta = Num<R>.From(Spx.DefaultBndViol);
        _iscoid = false;
    }

    public SPxFastRT(SPxFastRT<R> old) : base(old)
    {
        _minStab = old._minStab;
        _epsilon = old._epsilon;
        _fastDelta = old._fastDelta;
        _iscoid = false;
    }

    public override SPxRatioTester<R> Clone() => new SPxFastRT<R>(this);

    protected R ScaleEps(double a) => Num<R>.From(_tolerances!.ScaleAccordingToEpsilon(a));

    /// <summary>resets tolerances (epsilon).</summary>
    protected void ResetTols() => _epsilon = ScaleEps(FastRtEpsilon);

    /// <summary>return epsilon</summary>
    protected R EpsilonZero() => _epsilon;

    /// <summary>tightens stability requirements.</summary>
    protected void Tighten()
    {
        R deltaShift = ScaleEps(DeltaShift);

        if (_fastDelta >= _delta + deltaShift)
        {
            _fastDelta -= deltaShift;

            if (_fastDelta > ScaleEps(1e-4))
                _fastDelta -= Num<R>.From(2.0) * deltaShift;
        }

        if (_minStab < ScaleEps(MinStabConst))
        {
            _minStab /= Num<R>.From(0.90);

            if (_minStab < Num<R>.From(_tolerances!.FloatingPointFeastol))
                _minStab /= Num<R>.From(0.90);
        }
    }

    /// <summary>relaxes stability requirements.</summary>
    protected void Relax()
    {
        R deltaShift = ScaleEps(DeltaShift);
        _minStab *= Num<R>.From(0.95);
        _fastDelta += Num<R>.From(3.0) * deltaShift;
    }

    /// <summary>Compute stability requirement</summary>
    protected R MinStability(R maxabs)
    {
        if (maxabs < Num<R>.From(1000.0))
            return _minStab;

        return maxabs * _minStab / Num<R>.From(1000.0);
    }

    /// <summary>Max phase 1 value.</summary>
    protected int MaxDelta(ref R val, ref R maxabs, UpdateVector<R> update, VectorBase<R> lowBound,
        VectorBase<R> upBound, int start, int incr)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int i, sel;
        R x, y, max;
        R u, l;
        bool leaving = _type == SimplexType.Leave;
        bool enterrowrep = !leaving && solver.Rep == Representation.Row;

        R mabs = maxabs;

        R[] up = upBound.Values;
        R[] low = lowBound.Values;
        R[] vec = update.Values;
        R[] upd = update.Delta.Values;
        SSVectorBase<R> delta = update.Delta;
        R eps = EpsilonZero();

        // hoisted from the loops: basis status array used by isBasic()/isCoBasic() and the infinity constants
        DescStatus[] basisStat = _iscoid ? solver._basis.Desc.CoStatuses : solver._basis.Desc.Statuses;
        int rep = (int)solver.Rep;
        R inf = Num<R>.Infinity;
        R minf = Num<R>.MinusInfinity;
        R fastDelta = _fastDelta;

        sel = -1;
        max = val;

        if (delta.IsSetup())
        {
            int[] idx = delta.IndexMem;
            int last = delta.Size;

            for (int k = start; k < last; k += incr)
            {
                i = Arr.At(idx, k);

                // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
                if (leaving && (int)Arr.At(basisStat, i) * rep > 0)
                    continue;

                if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                    && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                    continue;

                x = Arr.At(upd, i);

                if (x > eps)
                {
                    // @todo check wether mabs should be computed only over bounded vars, i.e., in the if block below
                    mabs = (x > mabs) ? x : mabs;
                    u = Arr.At(up, i);

                    if (u < inf)
                    {
                        y = u - Arr.At(vec, i);

                        if (y <= R.Zero)
                            x = fastDelta / x;
                        else
                            x = (y + fastDelta) / x;

                        if (x < max)
                        {
                            max = x;
                            sel = i;
                        }
                    }
                }
                else if (x < -eps)
                {
                    // @todo check wether mabs should be computed only over bounded vars, i.e., in the if block below
                    mabs = (-x > mabs) ? -x : mabs;
                    l = Arr.At(low, i);

                    if (l > minf)
                    {
                        y = l - Arr.At(vec, i);

                        if (y >= R.Zero)
                            x = -fastDelta / x;
                        else
                            x = (y - fastDelta) / x;

                        if (x < max)
                        {
                            max = x;
                            sel = i;
                        }
                    }
                }
            }
        }
        else
        {
            int[] lIdx = delta.AltIndexMem();
            int nidx = 0;
            R[] uval = delta.AltValues();
            int dim = update.Dim;
            Debug.Assert(ReferenceEquals(uval, upd));

            for (i = 0; i < dim; ++i)
            {
                x = Arr.At(uval, i);

                if (x != R.Zero)
                {
                    if (x >= -eps && x <= eps)
                    {
                        Arr.At(uval, i) = R.Zero;
                        continue;
                    }
                    else
                        Arr.At(lIdx, nidx++) = i;

                    // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
                    if (leaving && (int)Arr.At(basisStat, i) * rep > 0)
                        continue;

                    if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                        && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                        continue;

                    if (x > eps)
                    {
                        mabs = (x > mabs) ? x : mabs;
                        u = Arr.At(up, i);

                        if (u < inf)
                        {
                            y = u - Arr.At(vec, i);

                            if (y <= R.Zero)
                                x = fastDelta / x;
                            else
                                x = (y + fastDelta) / x;

                            if (x < max)
                            {
                                max = x;
                                sel = i;
                            }
                        }
                    }
                    else if (x < -eps)
                    {
                        mabs = (-x > mabs) ? -x : mabs;
                        l = Arr.At(low, i);

                        if (l > minf)
                        {
                            y = l - Arr.At(vec, i);

                            if (y >= R.Zero)
                                x = -fastDelta / x;
                            else
                                x = (y - fastDelta) / x;

                            if (x < max)
                            {
                                max = x;
                                sel = i;
                            }
                        }
                    }
                }
            }

            delta.SetSize(nidx);
            delta.ForceSetup();
        }

        val = max;
        maxabs = mabs;
        return sel;
    }

    /// <summary>Min phase 1 value.</summary>
    protected int MinDelta(ref R val, ref R maxabs, UpdateVector<R> update, VectorBase<R> lowBound,
        VectorBase<R> upBound, int start, int incr)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int i, sel;
        R x, y, max;
        R u, l;
        bool leaving = _type == SimplexType.Leave;
        bool enterrowrep = !leaving && solver.Rep == Representation.Row;

        R mabs = maxabs;

        R[] up = upBound.Values;
        R[] low = lowBound.Values;
        R[] vec = update.Values;
        R[] upd = update.Delta.Values;
        SSVectorBase<R> delta = update.Delta;
        R eps = EpsilonZero();

        // hoisted from the loops: basis status array used by isBasic()/isCoBasic() and the infinity constants
        DescStatus[] basisStat = _iscoid ? solver._basis.Desc.CoStatuses : solver._basis.Desc.Statuses;
        int rep = (int)solver.Rep;
        R inf = Num<R>.Infinity;
        R minf = Num<R>.MinusInfinity;
        R fastDelta = _fastDelta;

        sel = -1;
        max = val;

        if (delta.IsSetup())
        {
            int[] idx = delta.IndexMem;
            int last = delta.Size;

            for (int k = start; k < last; k += incr)
            {
                i = Arr.At(idx, k);
                x = Arr.At(upd, i);

                // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
                if (leaving && (int)Arr.At(basisStat, i) * rep > 0)
                    continue;

                if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                    && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                    continue;

                if (x > eps)
                {
                    // @todo check wether mabs should be computed only over bounded vars, i.e., in the if block below
                    mabs = (x > mabs) ? x : mabs;
                    l = Arr.At(low, i);

                    if (l > minf)
                    {
                        y = l - Arr.At(vec, i);

                        if (y >= R.Zero)
                            x = -fastDelta / x;
                        else
                            x = (y - fastDelta) / x;

                        if (x > max)
                        {
                            max = x;
                            sel = i;
                        }
                    }
                }
                else if (x < -eps)
                {
                    // @todo check wether mabs should be computed only over bounded vars, i.e., in the if block below
                    mabs = (-x > mabs) ? -x : mabs;
                    u = Arr.At(up, i);

                    if (u < inf)
                    {
                        y = u - Arr.At(vec, i);

                        if (y <= R.Zero)
                            x = fastDelta / x;
                        else
                            x = (y + fastDelta) / x;

                        if (x > max)
                        {
                            max = x;
                            sel = i;
                        }
                    }
                }
            }
        }
        else
        {
            int[] lIdx = delta.AltIndexMem();
            int nidx = 0;
            R[] uval = delta.AltValues();
            int dim = update.Dim;
            Debug.Assert(ReferenceEquals(uval, upd));

            for (i = 0; i < dim; ++i)
            {
                x = Arr.At(uval, i);

                if (x != R.Zero)
                {
                    if (x >= -eps && x <= eps)
                    {
                        Arr.At(uval, i) = R.Zero;
                        continue;
                    }
                    else
                        Arr.At(lIdx, nidx++) = i;

                    // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
                    if (leaving && (int)Arr.At(basisStat, i) * rep > 0)
                        continue;

                    if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                        && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                        continue;

                    if (x > eps)
                    {
                        mabs = (x > mabs) ? x : mabs;
                        l = Arr.At(low, i);

                        if (l > minf)
                        {
                            y = l - Arr.At(vec, i);

                            if (y >= R.Zero)
                                x = -fastDelta / x;
                            else
                                x = (y - fastDelta) / x;

                            if (x > max)
                            {
                                max = x;
                                sel = i;
                            }
                        }
                    }
                    else if (x < -eps)
                    {
                        mabs = (-x > mabs) ? -x : mabs;
                        u = Arr.At(up, i);

                        if (u < inf)
                        {
                            y = u - Arr.At(vec, i);

                            if (y <= R.Zero)
                                x = fastDelta / x;
                            else
                                x = (y + fastDelta) / x;

                            if (x > max)
                            {
                                max = x;
                                sel = i;
                            }
                        }
                    }
                }
            }

            delta.SetSize(nidx);
            delta.ForceSetup();
        }

        val = max;
        maxabs = mabs;
        return sel;
    }

    protected int MaxDelta(ref R val, ref R maxabs)
    {
        Debug.Assert(_type == SimplexType.Enter);
        SPxSolverBase<R> s = _thesolver!;
        return MaxDelta(ref val, ref maxabs, s.FVec(), s.LbBound(), s.UbBound(), 0, 1);
    }

    protected int MinDelta(ref R val, ref R maxabs)
    {
        Debug.Assert(_type == SimplexType.Enter);
        SPxSolverBase<R> s = _thesolver!;
        return MinDelta(ref val, ref maxabs, s.FVec(), s.LbBound(), s.UbBound(), 0, 1);
    }

    protected SPxId MaxDelta(out int nr, ref R max, ref R maxabs)
    {
        SPxSolverBase<R> s = _thesolver!;
        _iscoid = true;
        int indc = MaxDelta(ref max, ref maxabs, s.CoPvec(), s.LcBound(), s.UcBound(), 0, 1);
        _iscoid = false;
        int indp = MaxDelta(ref max, ref maxabs, s.PVec(), s.LpBound(), s.UpBound(), 0, 1);

        if (indp >= 0)
        {
            nr = indp;
            return s.Id(indp);
        }

        if (indc >= 0)
        {
            nr = indc;
            return s.CoId(indc);
        }

        nr = -1;
        return new SPxId();
    }

    protected SPxId MinDelta(out int nr, ref R max, ref R maxabs)
    {
        SPxSolverBase<R> s = _thesolver!;
        _iscoid = true;
        int indc = MinDelta(ref max, ref maxabs, s.CoPvec(), s.LcBound(), s.UcBound(), 0, 1);
        _iscoid = false;
        int indp = MinDelta(ref max, ref maxabs, s.PVec(), s.LpBound(), s.UpBound(), 0, 1);

        if (indp >= 0)
        {
            nr = indp;
            return s.Id(indp);
        }

        if (indc >= 0)
        {
            nr = indc;
            return s.CoId(indc);
        }

        nr = -1;
        return new SPxId();
    }

    /// <summary>selects stable index for minimizing ratio test.</summary>
    protected int MinSelect(ref R val, ref R stab, ref R best, ref R bestDelta, R max, UpdateVector<R> update,
        VectorBase<R> lowBound, VectorBase<R> upBound, int start = 0, int incr = 1)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int i;
        R x, y;
        bool leaving = _type == SimplexType.Leave;
        bool enterrowrep = !leaving && solver.Rep == Representation.Row;

        R[] up = upBound.Values;
        R[] low = lowBound.Values;
        R[] vec = update.Values;
        R[] upd = update.Delta.Values;
        int[] idx = update.Delta.IndexMem;
        int last = update.Delta.Size;

        int nr = -1;
        int bestNr = -1;

        for (int k = start; k < last; k += incr)
        {
            i = idx[k];
            x = upd[i];

            // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
            if (leaving && ((_iscoid && solver.IsCoBasic(i)) || (!_iscoid && solver.IsBasic(i))))
                continue;

            if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                continue;

            if (x > stab)
            {
                y = (low[i] - vec[i]) / x;

                if (y >= max)
                {
                    val = y;
                    nr = i;
                    stab = x;
                }
                else if (y < best)
                {
                    best = y;
                    bestNr = i;
                }
            }
            else if (x < -stab)
            {
                y = (up[i] - vec[i]) / x;

                if (y >= max)
                {
                    val = y;
                    nr = i;
                    stab = -x;
                }
                else if (y < best)
                {
                    best = y;
                    bestNr = i;
                }
            }
        }

        if (nr < 0 && bestNr > 0)
        {
            if (upd[bestNr] < R.Zero)
                bestDelta = up[bestNr] - vec[bestNr];
            else
                bestDelta = vec[bestNr] - low[bestNr];
        }

        return nr;
    }

    /// <summary>selects stable index for maximizing ratio test.</summary>
    protected int MaxSelect(ref R val, ref R stab, ref R best, ref R bestDelta, R max, UpdateVector<R> update,
        VectorBase<R> lowBound, VectorBase<R> upBound, int start = 0, int incr = 1)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int i;
        R x, y;
        bool leaving = _type == SimplexType.Leave;
        bool enterrowrep = !leaving && solver.Rep == Representation.Row;

        R[] up = upBound.Values;
        R[] low = lowBound.Values;
        R[] vec = update.Values;
        R[] upd = update.Delta.Values;
        int[] idx = update.Delta.IndexMem;
        int last = update.Delta.Size;

        int nr = -1;
        int bestNr = -1;

        for (int k = start; k < last; k += incr)
        {
            i = idx[k];
            x = upd[i];

            // in the dual algorithm, bound flips cannot happen, hence we only consider nonbasic variables
            if (leaving && ((_iscoid && solver.IsCoBasic(i)) || (!_iscoid && solver.IsBasic(i))))
                continue;

            if (enterrowrep && solver._basis.BaseId(i).IsSPxColId
                && solver._basis.Desc.ColStatus(solver.Number(new SPxColId(solver._basis.BaseId(i)))) == DescStatus.PFixed)
                continue;

            if (x > stab)
            {
                y = (up[i] - vec[i]) / x;

                if (y <= max)
                {
                    val = y;
                    nr = i;
                    stab = x;
                }
                else if (y > best)
                {
                    best = y;
                    bestNr = i;
                }
            }
            else if (x < -stab)
            {
                y = (low[i] - vec[i]) / x;

                if (y <= max)
                {
                    val = y;
                    nr = i;
                    stab = -x;
                }
                else if (y > best)
                {
                    best = y;
                    bestNr = i;
                }
            }
        }

        if (nr < 0 && bestNr > 0)
        {
            if (upd[bestNr] > R.Zero)
                bestDelta = up[bestNr] - vec[bestNr];
            else
                bestDelta = vec[bestNr] - low[bestNr];
        }

        return nr;
    }

    protected int MaxSelect(ref R val, ref R stab, out R bestDelta, R max)
    {
        R best = Num<R>.MinusInfinity;
        bestDelta = R.Zero;
        Debug.Assert(_type == SimplexType.Enter);
        SPxSolverBase<R> s = _thesolver!;
        return MaxSelect(ref val, ref stab, ref best, ref bestDelta, max, s.FVec(), s.LbBound(), s.UbBound(), 0, 1);
    }

    protected SPxId MaxSelect(out int nr, ref R val, ref R stab, out R bestDelta, R max)
    {
        int indp, indc;
        R best = Num<R>.MinusInfinity;
        bestDelta = R.Zero;
        SPxSolverBase<R> s = _thesolver!;
        _iscoid = true;
        indc = MaxSelect(ref val, ref stab, ref best, ref bestDelta, max, s.CoPvec(), s.LcBound(), s.UcBound(), 0, 1);
        _iscoid = false;
        indp = MaxSelect(ref val, ref stab, ref best, ref bestDelta, max, s.PVec(), s.LpBound(), s.UpBound(), 0, 1);

        if (indp >= 0)
        {
            nr = indp;
            return s.Id(indp);
        }

        if (indc >= 0)
        {
            nr = indc;
            return s.CoId(indc);
        }

        nr = -1;
        return new SPxId();
    }

    protected int MinSelect(ref R val, ref R stab, out R bestDelta, R max)
    {
        R best = Num<R>.Infinity;
        bestDelta = R.Zero;
        Debug.Assert(_type == SimplexType.Enter);
        SPxSolverBase<R> s = _thesolver!;
        return MinSelect(ref val, ref stab, ref best, ref bestDelta, max, s.FVec(), s.LbBound(), s.UbBound(), 0, 1);
    }

    protected SPxId MinSelect(out int nr, ref R val, ref R stab, out R bestDelta, R max)
    {
        R best = Num<R>.Infinity;
        bestDelta = R.Zero;
        SPxSolverBase<R> s = _thesolver!;
        _iscoid = true;
        int indc = MinSelect(ref val, ref stab, ref best, ref bestDelta, max, s.CoPvec(), s.LcBound(), s.UcBound(), 0, 1);
        _iscoid = false;
        int indp = MinSelect(ref val, ref stab, ref best, ref bestDelta, max, s.PVec(), s.LpBound(), s.UpBound(), 0, 1);

        if (indp >= 0)
        {
            nr = indp;
            return s.Id(indp);
        }

        if (indc >= 0)
        {
            nr = indc;
            return s.CoId(indc);
        }

        nr = -1;
        return new SPxId();
    }

    /// <summary>tests for stop after phase 1.</summary>
    protected bool MaxShortLeave(out R sel, int leave, R maxabs)
    {
        Debug.Assert(leave >= 0);
        Debug.Assert(maxabs >= R.Zero);

        SPxSolverBase<R> s = _thesolver!;
        R shortval = ScaleEps(ShortVal);

        sel = s.FVec().Delta[leave];

        if (sel > maxabs * shortval)
        {
            sel = (s.UbBound()[leave] - s.FVec()[leave]) / sel;
            return true;
        }

        if (sel < -maxabs * shortval)
        {
            sel = (s.LbBound()[leave] - s.FVec()[leave]) / sel;
            return true;
        }

        return false;
    }

    protected bool MinShortLeave(out R sel, int leave, R maxabs)
    {
        Debug.Assert(leave >= 0);
        Debug.Assert(maxabs >= R.Zero);

        SPxSolverBase<R> s = _thesolver!;
        R shortval = ScaleEps(ShortVal);

        sel = s.FVec().Delta[leave];

        if (sel > maxabs * shortval)
        {
            sel = (s.LbBound()[leave] - s.FVec()[leave]) / sel;
            return true;
        }

        if (sel < -maxabs * shortval)
        {
            sel = (s.UbBound()[leave] - s.FVec()[leave]) / sel;
            return true;
        }

        return false;
    }

    /// <summary>numerical stability tests.</summary>
    protected bool MaxReLeave(ref R sel, int leave, R maxabs, bool polish = false)
    {
        SPxSolverBase<R> s = _thesolver!;
        UpdateVector<R> vec = s.FVec();
        VectorBase<R> low = s.LbBound();
        VectorBase<R> up = s.UbBound();

        if (leave < 0)
            return true;

        if (up[leave] > low[leave])
        {
            R x = vec.Delta[leave];

            if (sel < -_fastDelta / maxabs)
            {
                sel = R.Zero;

                // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
                if (!polish && s._basis.DualStatus(s._basis.BaseId(leave)) != DescStatus.DOnBoth)
                {
                    if (x < R.Zero)
                        s.ShiftLBbound(leave, vec[leave]);
                    else
                        s.ShiftUBbound(leave, vec[leave]);
                }
            }
        }
        else
        {
            sel = R.Zero;

            // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
            if (!polish)
            {
                s.ShiftLBbound(leave, vec[leave]);
                s.ShiftUBbound(leave, vec[leave]);
            }
        }

        return false;
    }

    protected bool MinReLeave(ref R sel, int leave, R maxabs, bool polish = false)
    {
        SPxSolverBase<R> s = _thesolver!;
        UpdateVector<R> vec = s.FVec();
        VectorBase<R> low = s.LbBound();
        VectorBase<R> up = s.UbBound();

        if (leave < 0)
            return true;

        if (up[leave] > low[leave])
        {
            R x = vec.Delta[leave];

            if (sel > _fastDelta / maxabs)
            {
                sel = R.Zero;

                // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
                if (!polish && s._basis.DualStatus(s._basis.BaseId(leave)) != DescStatus.DOnBoth)
                {
                    if (x > R.Zero)
                        s.ShiftLBbound(leave, vec[leave]);
                    else
                        s.ShiftUBbound(leave, vec[leave]);
                }
            }
        }
        else
        {
            sel = R.Zero;

            // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
            if (!polish)
            {
                s.ShiftLBbound(leave, vec[leave]);
                s.ShiftUBbound(leave, vec[leave]);
            }
        }

        return false;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override int SelectLeave(ref R val, R enterTest, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        R maxabs, max, sel = R.Zero;
        R deltaShift = ScaleEps(DeltaShift);
        int leave = -1;
        int cnt = 0;

        Debug.Assert(_type == SimplexType.Enter);

        // force instable pivot iff true (see explanation in enter.cpp and spxsolve.hpp)
        bool instable = solver._instableEnter;
        R lowstab = ScaleEps(LowStab);
        Debug.Assert(!instable || solver._instableEnterId.IsValid);

        ResetTols();

        if (val > EpsilonZero())
        {
            do
            {
                // phase 1:
                max = val;
                maxabs = R.Zero;
                leave = MaxDelta(ref max, ref maxabs);

                if (max == val || leave == -1)
                {
                    Debug.Assert(max == val && leave == -1);
                    return -1;
                }

                if (!MaxShortLeave(out sel, leave, maxabs))
                {
                    // phase 2:
                    R stab, bestDelta;

                    stab = Num<R>.From(100.0) * MinStability(maxabs);

                    // force instable pivot iff instable is true (see explanation in enter.hpp and spxsolve.hpp)
                    if (instable)
                        leave = MaxSelect(ref sel, ref lowstab, out bestDelta, max);
                    else
                        leave = MaxSelect(ref sel, ref stab, out bestDelta, max);

                    if (bestDelta < deltaShift * Num<R>.From(Tries))
                        cnt++;
                    else
                        cnt += Tries;
                }

                if (!MaxReLeave(ref sel, leave, maxabs, polish))
                    break;

                Relax();
            }
            while (cnt < Tries);
        }
        else if (val < -EpsilonZero())
        {
            do
            {
                max = val;
                maxabs = R.Zero;
                leave = MinDelta(ref max, ref maxabs);

                if (max == val || leave == -1)
                {
                    Debug.Assert(max == val && leave == -1);
                    return -1;
                }

                if (!MinShortLeave(out sel, leave, maxabs))
                {
                    // phase 2:
                    R stab, bestDelta;

                    stab = Num<R>.From(100.0) * MinStability(maxabs);

                    // force instable pivot iff instable is true (see explanation in enter.hpp and spxsolve.hpp)
                    if (instable)
                        leave = MinSelect(ref sel, ref lowstab, out bestDelta, max);
                    else
                        leave = MinSelect(ref sel, ref stab, out bestDelta, max);

                    if (bestDelta < deltaShift * Num<R>.From(Tries))
                        cnt++;
                    else
                        cnt += Tries;
                }

                if (!MinReLeave(ref sel, leave, maxabs, polish))
                    break;

                Relax();
            }
            while (cnt < Tries);
        }
        else
            return -1;

        if (polish && leave >= 0)
        {
            Debug.Assert(solver.Rep == Representation.Column);
            SPxId leaveId = solver._basis.BaseId(leave);

            // decide whether the chosen leave index contributes to the polishing objective
            if (solver._polishObj == SolutionPolish.Integrality)
            {
                // only allow (integer) variables to leave the basis
                if (leaveId.IsSPxRowId)
                    return -1;
                else if (solver.IntegerVariables.Size == solver.NCols)
                {
                    if (leaveId.IsSPxColId && solver.IntegerVariables[solver.Number(leaveId)] == 0)
                        return -1;
                }
            }
            else if (solver._polishObj == SolutionPolish.Fractionality)
            {
                // only allow slacks and continuous variables to leave the basis
                if (solver.IntegerVariables.Size == solver.NCols)
                {
                    if (solver._basis.BaseId(leave).IsSPxColId && solver.IntegerVariables[solver.Number(leaveId)] == 1)
                        return -1;
                }
                else if (solver._basis.BaseId(leave).IsSPxColId)
                    return -1;
            }
        }

        if (leave >= 0 || _minStab > Num<R>.From(2.0 * solver.Epsilon()))
        {
            val = sel;

            if (leave >= 0)
                Tighten();
        }

        return leave;
    }

    /// <summary>numerical stability check.</summary>
    protected bool MaxReEnter(ref R sel, R maxabs, SPxId id, int nr, bool polish = false)
    {
        SPxSolverBase<R> s = _thesolver!;
        R x, d;
        VectorBase<R> up;
        VectorBase<R> low;

        UpdateVector<R> pvec = s.PVec();
        SSVectorBase<R> pupd = s.PVec().Delta;
        VectorBase<R> upb = s.UpBound();
        VectorBase<R> lpb = s.LpBound();
        UpdateVector<R> cvec = s.CoPvec();
        SSVectorBase<R> cupd = s.CoPvec().Delta;
        VectorBase<R> ucb = s.UcBound();
        VectorBase<R> lcb = s.LcBound();

        if (s.IsCoId(id))
        {
            if (s.IsCoBasic(nr))
            {
                cupd.ClearIdx(nr);
                return true;
            }

            x = cvec[nr];
            d = cupd[nr];
            up = ucb;
            low = lcb;

            if (d < R.Zero)
                sel = (lcb[nr] - cvec[nr]) / d;
            else
                sel = (ucb[nr] - cvec[nr]) / d;
        }
        else if (s.IsId(id))
        {
            pvec[nr] = s.Vector(nr) * cvec;

            if (s.IsBasic(nr))
            {
                pupd.ClearIdx(nr);
                return true;
            }

            x = pvec[nr];
            d = pupd[nr];
            up = upb;
            low = lpb;

            if (d < R.Zero)
                sel = (lpb[nr] - pvec[nr]) / d;
            else
                sel = (upb[nr] - pvec[nr]) / d;
        }
        else
            return true;

        if (up[nr] != low[nr])
        {
            if (sel < -_fastDelta / maxabs)
            {
                sel = R.Zero;

                // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
                if (!polish)
                {
                    if (d > R.Zero)
                    {
                        s._theShift -= up[nr];
                        up[nr] = x;
                        s._theShift += up[nr];
                    }
                    else
                    {
                        s._theShift += low[nr];
                        low[nr] = x;
                        s._theShift -= low[nr];
                    }
                }
            }
        }
        else
        {
            sel = R.Zero;

            // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
            if (!polish)
            {
                if (x > up[nr])
                    s._theShift += x - up[nr];
                else
                    s._theShift += low[nr] - x;

                up[nr] = low[nr] = x;
            }
        }

        return false;
    }

    protected bool MinReEnter(ref R sel, R maxabs, SPxId id, int nr, bool polish = false)
    {
        SPxSolverBase<R> s = _thesolver!;
        R x, d;
        VectorBase<R> up;
        VectorBase<R> low;

        UpdateVector<R> pvec = s.PVec();
        SSVectorBase<R> pupd = s.PVec().Delta;
        VectorBase<R> upb = s.UpBound();
        VectorBase<R> lpb = s.LpBound();
        UpdateVector<R> cvec = s.CoPvec();
        SSVectorBase<R> cupd = s.CoPvec().Delta;
        VectorBase<R> ucb = s.UcBound();
        VectorBase<R> lcb = s.LcBound();

        if (s.IsCoId(id))
        {
            if (s.IsCoBasic(nr))
            {
                cupd.ClearIdx(nr);
                return true;
            }

            x = cvec[nr];
            d = cupd[nr];
            up = ucb;
            low = lcb;

            if (d > R.Zero)
                sel = (s.LcBound()[nr] - cvec[nr]) / d;
            else
                sel = (s.UcBound()[nr] - cvec[nr]) / d;
        }
        else if (s.IsId(id))
        {
            pvec[nr] = s.Vector(nr) * cvec;

            if (s.IsBasic(nr))
            {
                pupd.ClearIdx(nr);
                return true;
            }

            x = pvec[nr];
            d = pupd[nr];
            up = upb;
            low = lpb;

            if (d > R.Zero)
                sel = (s.LpBound()[nr] - pvec[nr]) / d;
            else
                sel = (s.UpBound()[nr] - pvec[nr]) / d;
        }
        else
            return true;

        if (up[nr] != low[nr])
        {
            if (sel > _fastDelta / maxabs)
            {
                sel = R.Zero;

                // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
                if (!polish)
                {
                    if (d < R.Zero)
                    {
                        s._theShift -= up[nr];
                        up[nr] = x;
                        s._theShift += up[nr];
                    }
                    else
                    {
                        s._theShift += low[nr];
                        low[nr] = x;
                        s._theShift -= low[nr];
                    }
                }
            }
        }
        else
        {
            sel = R.Zero;

            // prevent shifts in polishing mode to avoid a final cleanup step (i.e. simplex type switch)
            if (!polish)
            {
                if (x > up[nr])
                    s._theShift += x - up[nr];
                else
                    s._theShift += low[nr] - x;

                up[nr] = low[nr] = x;
            }
        }

        return false;
    }

    /// <summary>Tests and returns whether a shortcut after phase 1 is feasible for the selected enter pivot.</summary>
    protected bool ShortEnter(SPxId enterId, int nr, R max, R maxabs)
    {
        SPxSolverBase<R> s = _thesolver!;
        R shortval = ScaleEps(ShortVal);

        if (s.IsCoId(enterId))
        {
            if (max != R.Zero)
            {
                R x = s.CoPvec().Delta[nr];

                if (x < maxabs * shortval && -x < maxabs * shortval)
                    return false;
            }

            return true;
        }
        else if (s.IsId(enterId))
        {
            if (max != R.Zero)
            {
                R x = s.PVec().Delta[nr];

                if (x < maxabs * shortval && -x < maxabs * shortval)
                    return false;
            }

            return true;
        }

        return false;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override SPxId SelectEnter(ref R val, int leaveIdx, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        SPxId enterId = new();
        R max, sel;
        R maxabs = R.Zero;
        R deltaShift = ScaleEps(DeltaShift);
        int nr;
        int cnt = 0;

        Debug.Assert(_type == SimplexType.Leave);

        ResetTols();

        // force instable pivot iff true (see explanation in leave.hpp and spxsolve.hpp)
        bool instable = solver._instableLeave;
        R lowstab = ScaleEps(LowStab);
        Debug.Assert(!instable || solver._instableLeaveNum >= 0);

        sel = R.Zero;

        if (val > EpsilonZero())
        {
            do
            {
                maxabs = R.Zero;
                max = val;

                enterId = MaxDelta(out nr, ref max, ref maxabs);

                if (!enterId.IsValid)
                    return enterId;

                Debug.Assert(max >= R.Zero);
                Debug.Assert(!enterId.IsValid || !solver.IsBasic(enterId));

                if (!ShortEnter(enterId, nr, max, maxabs))
                {
                    R bestDelta, stab;

                    stab = MinStability(maxabs);

                    // force instable pivot iff instable is true (see explanation in leave.hpp and spxsolve.hpp)
                    if (instable)
                        enterId = MaxSelect(out nr, ref sel, ref lowstab, out bestDelta, max);
                    else
                        enterId = MaxSelect(out nr, ref sel, ref stab, out bestDelta, max);

                    if (bestDelta < deltaShift * Num<R>.From(Tries))
                        cnt++;
                    else
                        cnt += Tries;
                }

                if (!MaxReEnter(ref sel, maxabs, enterId, nr, polish))
                    break;

                Relax();
            }
            while (cnt < Tries);
        }
        else if (val < -EpsilonZero())
        {
            do
            {
                maxabs = R.Zero;
                max = val;
                enterId = MinDelta(out nr, ref max, ref maxabs);

                if (!enterId.IsValid)
                    return enterId;

                Debug.Assert(max <= R.Zero);
                Debug.Assert(!enterId.IsValid || !solver.IsBasic(enterId));

                if (!ShortEnter(enterId, nr, max, maxabs))
                {
                    R bestDelta, stab;

                    stab = MinStability(maxabs);

                    // force instable pivot iff instable is true (see explanation in leave.hpp and spxsolve.hpp)
                    if (instable)
                        enterId = MinSelect(out nr, ref sel, ref lowstab, out bestDelta, max);
                    else
                        enterId = MinSelect(out nr, ref sel, ref stab, out bestDelta, max);

                    if (bestDelta < deltaShift * Num<R>.From(Tries))
                        cnt++;
                    else
                        cnt += Tries;
                }

                if (!MinReEnter(ref sel, maxabs, enterId, nr, polish))
                    break;

                Relax();
            }
            while (cnt < Tries);
        }

        if (polish && enterId.IsValid)
        {
            Debug.Assert(solver.Rep == Representation.Row);

            // decide whether the chosen entering index contributes to the polishing objective
            if (solver._polishObj == SolutionPolish.Integrality)
            {
                // only allow (integer) variables to enter the basis
                if (enterId.IsSPxRowId)
                    return new SPxId();
                else if (solver.IntegerVariables.Size == solver.NCols
                         && solver.IntegerVariables[solver.Number(enterId)] == 0)
                    return new SPxId();
            }
            else if (solver._polishObj == SolutionPolish.Fractionality)
            {
                // only allow slacks and continuous variables to enter the basis
                if (solver.IntegerVariables.Size == solver.NCols)
                {
                    if (enterId.IsSPxColId && solver.IntegerVariables[solver.Number(enterId)] == 1)
                        return new SPxId();
                }
                else if (enterId.IsSPxColId)
                    return new SPxId();
            }
        }

        if (enterId.IsValid || _minStab > Num<R>.From(2.0) * EpsilonZero())
        {
            val = sel;

            if (enterId.IsValid)
                Tighten();
        }

        Debug.Assert(!enterId.IsValid || !solver.IsBasic(enterId));

        return enterId;
    }

    public override void Load(SPxSolverBase<R> spx)
    {
        _thesolver = spx;
        SetType(spx.Type);
    }

    public override void SetType(SimplexType type)
    {
        _type = type;

        _minStab = ScaleEps(MinStabConst);
        _fastDelta = _delta;
    }

    public override void SetDelta(R newDelta)
    {
        R eps = Num<R>.From(_tolerances!.Epsilon);

        if (newDelta <= eps)
            newDelta = eps;

        _delta = newDelta;
        _fastDelta = newDelta;
    }

    public override R GetDelta() => _fastDelta;
}
