// Port of spxharrisrt.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Harris pricing with shifting.</summary>
public sealed class SPxHarrisRT<R> : SPxRatioTester<R> where R : struct, INumber<R>
{
    public SPxHarrisRT() : base("Harris") { }

    public SPxHarrisRT(SPxHarrisRT<R> old) : base(old) { }

    public override SPxRatioTester<R> Clone() => new SPxHarrisRT<R>(this);

    private R DegenerateEps()
    {
        SPxSolverBase<R> s = Solver()!;
        // C++: integer division numCycle()/maxCycle()
        return s.Delta() * (R.One - R.CreateTruncating(s.NumCycle() / s.MaxCycle()));
    }

    private int MaxDelta(ref R maxabs, ref R val, int num, int[] idx, R[] upd, R[] vec, R[] low, R[] up)
    {
        R x;
        R theval;
        R themax;
        int sel;
        int i;
        R epsilon = Num<R>.From(_tolerances!.Epsilon);

        Debug.Assert(val >= R.Zero);

        theval = val;
        themax = R.Zero;
        sel = -1;

        while (num-- > 0)
        {
            i = idx[num];
            x = upd[i];

            if (x > epsilon)
            {
                themax = (x > themax) ? x : themax;
                x = (up[i] - vec[i] + _delta) / x;

                if (x < theval && up[i] < Num<R>.Infinity)
                    theval = x;
            }
            else if (x < -epsilon)
            {
                themax = (-x > themax) ? -x : themax;
                x = (low[i] - vec[i] - _delta) / x;

                if (x < theval && low[i] > Num<R>.MinusInfinity)
                    theval = x;
            }
        }

        val = theval;
        return sel;
    }

    private int MinDelta(ref R maxabs, ref R val, int num, int[] idx, R[] upd, R[] vec, R[] low, R[] up)
    {
        R x;
        R theval;
        R themax;
        int sel;
        int i;
        R epsilon = Num<R>.From(_tolerances!.Epsilon);

        Debug.Assert(val < R.Zero);

        theval = val;
        themax = R.Zero;
        sel = -1;

        while (num-- > 0)
        {
            i = idx[num];
            x = upd[i];

            if (x > epsilon)
            {
                themax = (x > themax) ? x : themax;
                x = (low[i] - vec[i] - _delta) / x;

                if (x > theval && low[i] > Num<R>.MinusInfinity)
                    theval = x;
            }
            else if (x < -epsilon)
            {
                themax = (-x > themax) ? -x : themax;
                x = (up[i] - vec[i] + _delta) / x;

                if (x > theval && up[i] < Num<R>.Infinity)
                    theval = x;
            }
        }

        val = theval;
        return sel;
    }

    public override int SelectLeave(ref R val, R enterTest, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        int i, j;
        R stab, x, y;
        R max;
        R sel;
        R lastshift;
        R useeps;
        int leave = -1;
        R maxabs = R.One;

        R epsilon = Num<R>.From(solver.Epsilon());
        R degeneps = DegenerateEps();

        SSVectorBase<R> upd = solver.FVec().Delta;
        VectorBase<R> vec = solver.FVec();
        VectorBase<R> up = solver.UbBound();
        VectorBase<R> low = solver.LbBound();

        Debug.Assert(_delta > epsilon);
        Debug.Assert(epsilon > R.Zero);
        Debug.Assert(solver.MaxCycle() > 0);

        max = val;
        lastshift = solver.Shift();

        solver.FVec().Delta.Setup();

        if (max > epsilon)
        {
            // phase 1:
            MaxDelta(ref maxabs, ref max, upd.Size, upd.IndexMem, upd.Values, vec.Values, low.Values, up.Values);

            if (max == val)
                return -1;

            // phase 2:
            stab = R.Zero;
            sel = Num<R>.MinusInfinity;
            useeps = maxabs * epsilon * Num<R>.From(0.001);

            if (useeps < epsilon)
                useeps = epsilon;

            for (j = upd.Size - 1; j >= 0; --j)
            {
                i = upd.Index(j);
                x = upd[i];

                if (x > useeps)
                {
                    y = up[i] - vec[i];

                    if (y < -degeneps)
                        solver.ShiftUBbound(i, vec[i]); // ensure simplex improvement
                    else
                    {
                        y /= x;

                        if (y <= max && y > sel - epsilon && x > stab)
                        {
                            sel = y;
                            leave = i;
                            stab = x;
                        }
                    }
                }
                else if (x < -useeps)
                {
                    y = low[i] - vec[i];

                    if (y > degeneps)
                        solver.ShiftLBbound(i, vec[i]); // ensure simplex improvement
                    else
                    {
                        y /= x;

                        if (y <= max && y > sel - epsilon && -x > stab)
                        {
                            sel = y;
                            leave = i;
                            stab = -x;
                        }
                    }
                }
                else
                    upd.ClearNum(j);
            }
        }
        else if (max < -epsilon)
        {
            // phase 1:
            MinDelta(ref maxabs, ref max, upd.Size, upd.IndexMem, upd.Values, vec.Values, low.Values, up.Values);

            if (max == val)
                return -1;

            // phase 2:
            stab = R.Zero;
            sel = Num<R>.Infinity;
            useeps = maxabs * epsilon * Num<R>.From(0.001);

            if (useeps < epsilon)
                useeps = epsilon;

            for (j = upd.Size - 1; j >= 0; --j)
            {
                i = upd.Index(j);
                x = upd[i];

                if (x < -useeps)
                {
                    y = up[i] - vec[i];

                    if (y < -degeneps)
                        solver.ShiftUBbound(i, vec[i]); // ensure simplex improvement
                    else
                    {
                        y /= x;

                        if (y >= max && y < sel + epsilon && -x > stab)
                        {
                            sel = y;
                            leave = i;
                            stab = -x;
                        }
                    }
                }
                else if (x > useeps)
                {
                    y = low[i] - vec[i];

                    if (y > degeneps)
                        solver.ShiftLBbound(i, vec[i]); // ensure simplex improvement
                    else
                    {
                        y /= x;

                        if (y >= max && y < sel + epsilon && x > stab)
                        {
                            sel = y;
                            leave = i;
                            stab = x;
                        }
                    }
                }
                else
                    upd.ClearNum(j);
            }
        }
        else
            return -1;

        if (lastshift != solver.Shift())
            return SelectLeave(ref val, R.Zero, false);

        Debug.Assert(leave >= 0);

        val = sel;
        return leave;
    }

    public override SPxId SelectEnter(ref R val, int leaveIdx, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        int i, j;
        SPxId enterId = new();
        R stab, x, y;
        R max = R.Zero;
        R sel = R.Zero;
        R lastshift;
        R cuseeps;
        R ruseeps;
        R cmaxabs = R.One;
        R rmaxabs = R.One;
        int pnr, cnr;

        R minStability = Num<R>.From(_tolerances!.ScaleAccordingToEpsilon(1e-4));
        R epsilon = Num<R>.From(solver.Epsilon());
        R degeneps = DegenerateEps();

        VectorBase<R> pvec = solver.PVec();
        SSVectorBase<R> pupd = solver.PVec().Delta;
        VectorBase<R> cvec = solver.CoPvec();
        SSVectorBase<R> cupd = solver.CoPvec().Delta;
        VectorBase<R> upb = solver.UpBound();
        VectorBase<R> lpb = solver.LpBound();
        VectorBase<R> ucb = solver.UcBound();
        VectorBase<R> lcb = solver.LcBound();

        Debug.Assert(_delta > epsilon);
        Debug.Assert(epsilon > R.Zero);
        Debug.Assert(solver.MaxCycle() > 0);

        solver.CoPvec().Delta.Setup();
        solver.PVec().Delta.Setup();

        if (val > epsilon)
        {
            for (;;)
            {
                pnr = -1;
                cnr = -1;
                max = val;
                lastshift = solver.Shift();
                Debug.Assert(_delta > epsilon);

                // phase 1:
                MaxDelta(ref rmaxabs, ref max, pupd.Size, pupd.IndexMem, pupd.Values, pvec.Values, lpb.Values, upb.Values);
                MaxDelta(ref cmaxabs, ref max, cupd.Size, cupd.IndexMem, cupd.Values, cvec.Values, lcb.Values, ucb.Values);

                if (max == val)
                    return enterId;

                // phase 2:
                stab = R.Zero;
                sel = Num<R>.MinusInfinity;
                ruseeps = rmaxabs * Num<R>.From(0.001) * epsilon;

                if (ruseeps < epsilon)
                    ruseeps = epsilon;

                cuseeps = cmaxabs * Num<R>.From(0.001) * epsilon;

                if (cuseeps < epsilon)
                    cuseeps = epsilon;

                for (j = pupd.Size - 1; j >= 0; --j)
                {
                    i = pupd.Index(j);
                    x = pupd[i];

                    if (x > ruseeps)
                    {
                        y = upb[i] - pvec[i];

                        if (y < -degeneps)
                            solver.ShiftUPbound(i, pvec[i] - degeneps);
                        else
                        {
                            y /= x;

                            if (y <= max && x >= stab) // &&  y > sel-epsilon
                            {
                                enterId = solver.Id(i);
                                sel = y;
                                pnr = i;
                                stab = x;
                            }
                        }
                    }
                    else if (x < -ruseeps)
                    {
                        y = lpb[i] - pvec[i];

                        if (y > degeneps)
                            solver.ShiftLPbound(i, pvec[i] + degeneps);
                        else
                        {
                            y /= x;

                            if (y <= max && -x >= stab) // &&  y > sel-epsilon
                            {
                                enterId = solver.Id(i);
                                sel = y;
                                pnr = i;
                                stab = -x;
                            }
                        }
                    }
                    else
                    {
                        pupd.ClearNum(j);
                    }
                }

                for (j = cupd.Size - 1; j >= 0; --j)
                {
                    i = cupd.Index(j);
                    x = cupd[i];

                    if (x > cuseeps)
                    {
                        y = ucb[i] - cvec[i];

                        if (y < -degeneps)
                            solver.ShiftUCbound(i, cvec[i] - degeneps);
                        else
                        {
                            y /= x;

                            if (y <= max && x >= stab) // &&  y > sel-epsilon
                            {
                                enterId = solver.CoId(i);
                                sel = y;
                                cnr = j;
                                stab = x;
                            }
                        }
                    }
                    else if (x < -cuseeps)
                    {
                        y = lcb[i] - cvec[i];

                        if (y > degeneps)
                            solver.ShiftLCbound(i, cvec[i] + degeneps);
                        else
                        {
                            y /= x;

                            if (y <= max && -x >= stab) // &&  y > sel-epsilon
                            {
                                enterId = solver.CoId(i);
                                sel = y;
                                cnr = j;
                                stab = -x;
                            }
                        }
                    }
                    else
                    {
                        cupd.ClearNum(j);
                    }
                }

                if (lastshift == solver.Shift())
                {
                    if (cnr >= 0)
                    {
                        if (solver.IsBasic(enterId))
                        {
                            cupd.ClearNum(cnr);
                            continue;
                        }
                        else
                            break;
                    }
                    else if (pnr >= 0)
                    {
                        pvec[pnr] = solver.Vector(pnr) * cvec;

                        if (solver.IsBasic(enterId))
                        {
                            pupd.SetValue(pnr, R.Zero);
                            continue;
                        }
                        else
                        {
                            x = pupd[pnr];

                            if (x > R.Zero)
                            {
                                sel = upb[pnr] - pvec[pnr];

                                if (x < minStability && sel < _delta)
                                {
                                    minStability /= Num<R>.From(2.0);
                                    solver.ShiftUPbound(pnr, pvec[pnr]);
                                    continue;
                                }
                            }
                            else
                            {
                                sel = lpb[pnr] - pvec[pnr];

                                if (-x < minStability && -sel < _delta)
                                {
                                    minStability /= Num<R>.From(2.0);
                                    solver.ShiftLPbound(pnr, pvec[pnr]);
                                    continue;
                                }
                            }

                            sel /= x;
                        }
                    }
                    else
                    {
                        val = R.Zero;
                        enterId.Invalidate();
                        return enterId;
                    }

                    if (sel > max) // instability detected => recompute
                        continue;  // ratio test with corrected value

                    break;
                }
            }
        }
        else if (val < -epsilon)
        {
            for (;;)
            {
                pnr = -1;
                cnr = -1;
                max = val;
                lastshift = solver.Shift();
                Debug.Assert(_delta > epsilon);

                // phase 1:
                MinDelta(ref rmaxabs, ref max, pupd.Size, pupd.IndexMem, pupd.Values, pvec.Values, lpb.Values, upb.Values);
                MinDelta(ref cmaxabs, ref max, cupd.Size, cupd.IndexMem, cupd.Values, cvec.Values, lcb.Values, ucb.Values);

                if (max == val)
                    return enterId;

                // phase 2:
                stab = R.Zero;
                sel = Num<R>.Infinity;
                ruseeps = rmaxabs * epsilon * Num<R>.From(0.001);
                cuseeps = cmaxabs * epsilon * Num<R>.From(0.001);

                for (j = pupd.Size - 1; j >= 0; --j)
                {
                    i = pupd.Index(j);
                    x = pupd[i];

                    if (x > ruseeps)
                    {
                        y = lpb[i] - pvec[i];

                        if (y > degeneps)
                            solver.ShiftLPbound(i, pvec[i]); // ensure simplex improvement
                        else
                        {
                            y /= x;

                            if (y >= max && x > stab) // &&  y < sel+epsilon
                            {
                                enterId = solver.Id(i);
                                sel = y;
                                pnr = i;
                                stab = x;
                            }
                        }
                    }
                    else if (x < -ruseeps)
                    {
                        y = upb[i] - pvec[i];

                        if (y < -degeneps)
                            solver.ShiftUPbound(i, pvec[i]); // ensure simplex improvement
                        else
                        {
                            y /= x;

                            if (y >= max && -x > stab) // &&  y < sel+epsilon
                            {
                                enterId = solver.Id(i);
                                sel = y;
                                pnr = i;
                                stab = -x;
                            }
                        }
                    }
                    else
                    {
                        pupd.ClearNum(j);
                    }
                }

                for (j = cupd.Size - 1; j >= 0; --j)
                {
                    i = cupd.Index(j);
                    x = cupd[i];

                    if (x > cuseeps)
                    {
                        y = lcb[i] - cvec[i];

                        if (y > degeneps)
                            solver.ShiftLCbound(i, cvec[i]); // ensure simplex improvement
                        else
                        {
                            y /= x;

                            if (y >= max && x > stab) // &&  y < sel+epsilon
                            {
                                enterId = solver.CoId(i);
                                sel = y;
                                cnr = j;
                                stab = x;
                            }
                        }
                    }
                    else if (x < -cuseeps)
                    {
                        y = ucb[i] - cvec[i];

                        if (y < -degeneps)
                            solver.ShiftUCbound(i, cvec[i]); // ensure simplex improvement
                        else
                        {
                            y /= x;

                            if (y >= max && -x > stab) // &&  y < sel+epsilon
                            {
                                enterId = solver.CoId(i);
                                sel = y;
                                cnr = j;
                                stab = -x;
                            }
                        }
                    }
                    else
                    {
                        cupd.ClearNum(j);
                    }
                }

                if (lastshift == solver.Shift())
                {
                    if (cnr >= 0)
                    {
                        if (solver.IsBasic(enterId))
                        {
                            cupd.ClearNum(cnr);
                            continue;
                        }
                        else
                            break;
                    }
                    else if (pnr >= 0)
                    {
                        pvec[pnr] = solver.Vector(pnr) * cvec;

                        if (solver.IsBasic(enterId))
                        {
                            pupd.SetValue(pnr, R.Zero);
                            continue;
                        }
                        else
                        {
                            x = pupd[pnr];

                            if (x > R.Zero)
                            {
                                sel = lpb[pnr] - pvec[pnr];

                                if (x < minStability && -sel < _delta)
                                {
                                    minStability /= Num<R>.From(2.0);
                                    solver.ShiftLPbound(pnr, pvec[pnr]);
                                    continue;
                                }
                            }
                            else
                            {
                                sel = upb[pnr] - pvec[pnr];

                                if (-x < minStability && sel < _delta)
                                {
                                    minStability /= Num<R>.From(2.0);
                                    solver.ShiftUPbound(pnr, pvec[pnr]);
                                    continue;
                                }
                            }

                            sel /= x;
                        }
                    }
                    else
                    {
                        val = R.Zero;
                        enterId.Invalidate();
                        return enterId;
                    }

                    if (sel < max) // instability detected => recompute
                        continue;  // ratio test with corrected value

                    break;
                }
            }
        }

        Debug.Assert(max * val >= R.Zero);
        Debug.Assert(enterId.Type != SPxId.IdType.Invalid);

        val = sel;

        return enterId;
    }
}
