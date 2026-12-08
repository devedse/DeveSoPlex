// Port of spxdefaultrt.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Textbook ratio test for SoPlex.</summary>
public sealed class SPxDefaultRT<R> : SPxRatioTester<R> where R : struct, INumber<R>
{
    public SPxDefaultRT() : base("Default") { }

    public SPxDefaultRT(SPxDefaultRT<R> old) : base(old) { }

    public override SPxRatioTester<R> Clone() => new SPxDefaultRT<R>(this);

    /// <summary>Determines the leaving variable for the entering algorithm (textbook ratio test).</summary>
    public override int SelectLeave(ref R val, R enterTest, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        solver.FVec().Delta.Setup();

        R[] vec = solver.FVec().Values;
        R[] upd = solver.FVec().Delta.Values;
        IdxSet idx = solver.FVec().Idx;
        R[] ub = solver.UbBound().Values;
        R[] lb = solver.LbBound().Values;

        R epsilon = Num<R>.From(solver.Epsilon());
        int leave = -1;

        R x;
        int i;
        int j;

        if (val > R.Zero)
        {
            // Loop over NZEs of delta vector.
            for (j = 0; j < idx.Size; ++j)
            {
                i = idx.Index(j);
                x = upd[i];

                if (x > epsilon)
                {
                    if (ub[i] < Num<R>.Infinity)
                    {
                        R y = (ub[i] - vec[i] + _delta) / x;

                        if (y < val)
                        {
                            leave = i;
                            val = y;
                        }
                    }
                }
                else if (x < -epsilon)
                {
                    if (lb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lb[i] - vec[i] - _delta) / x;

                        if (y < val)
                        {
                            leave = i;
                            val = y;
                        }
                    }
                }
            }

            if (leave >= 0)
            {
                x = upd[leave];

                // BH 2005-11-30: It may well happen that the basis is degenerate and the selected leaving variable
                // is (at most this->delta) beyond its bound. In that case we do a pivot step with length zero.
                if ((x > epsilon && vec[leave] >= ub[leave]) || (x < -epsilon && vec[leave] <= lb[leave]))
                {
                    val = R.Zero;
                }
                else
                {
                    val = (x > epsilon) ? ub[leave] : lb[leave];
                    val = (val - vec[leave]) / x;
                }
            }
        }
        else
        {
            for (j = 0; j < idx.Size; ++j)
            {
                i = idx.Index(j);
                x = upd[i];

                if (x < -epsilon)
                {
                    if (ub[i] < Num<R>.Infinity)
                    {
                        R y = (ub[i] - vec[i] + _delta) / x;

                        if (y > val)
                        {
                            leave = i;
                            val = y;
                        }
                    }
                }
                else if (x > epsilon)
                {
                    if (lb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lb[i] - vec[i] - _delta) / x;

                        if (y > val)
                        {
                            leave = i;
                            val = y;
                        }
                    }
                }
            }

            if (leave >= 0)
            {
                x = upd[leave];

                // See comment above.
                if ((x < -epsilon && vec[leave] >= ub[leave]) || (x > epsilon && vec[leave] <= lb[leave]))
                {
                    val = R.Zero;
                }
                else
                {
                    val = (x < epsilon) ? ub[leave] : lb[leave];
                    val = (val - vec[leave]) / x;
                }
            }
        }

        return leave;
    }

    /// <summary>Determines the entering variable for the leaving algorithm (textbook ratio test).</summary>
    public override SPxId SelectEnter(ref R max, int leaveIdx, bool polish = false)
    {
        SPxSolverBase<R> solver = Solver()!;
        solver.CoPvec().Delta.Setup();
        solver.PVec().Delta.Setup();

        R[] pvec = solver.PVec().Values;
        R[] pupd = solver.PVec().Delta.Values;
        IdxSet pidx = solver.PVec().Idx;
        R[] lpb = solver.LpBound().Values;
        R[] upb = solver.UpBound().Values;

        R[] cvec = solver.CoPvec().Values;
        R[] cupd = solver.CoPvec().Delta.Values;
        IdxSet cidx = solver.CoPvec().Idx;
        R[] lcb = solver.LcBound().Values;
        R[] ucb = solver.UcBound().Values;

        R epsilon = Num<R>.From(solver.Epsilon());
        R val = max;
        int pnum = -1;
        int cnum = -1;

        SPxId enterId = new();
        int i;
        int j;
        R x;

        if (val > R.Zero)
        {
            for (j = 0; j < pidx.Size; ++j)
            {
                i = pidx.Index(j);
                x = pupd[i];

                if (x > epsilon)
                {
                    if (upb[i] < Num<R>.Infinity)
                    {
                        R y = (upb[i] - pvec[i] + _delta) / x;

                        if (y < val)
                        {
                            enterId = solver.Id(i);
                            val = y;
                            pnum = j;
                        }
                    }
                }
                else if (x < -epsilon)
                {
                    if (lpb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lpb[i] - pvec[i] - _delta) / x;

                        if (y < val)
                        {
                            enterId = solver.Id(i);
                            val = y;
                            pnum = j;
                        }
                    }
                }
            }

            for (j = 0; j < cidx.Size; ++j)
            {
                i = cidx.Index(j);
                x = cupd[i];

                if (x > epsilon)
                {
                    if (ucb[i] < Num<R>.Infinity)
                    {
                        R y = (ucb[i] - cvec[i] + _delta) / x;

                        if (y < val)
                        {
                            enterId = solver.CoId(i);
                            val = y;
                            cnum = j;
                        }
                    }
                }
                else if (x < -epsilon)
                {
                    if (lcb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lcb[i] - cvec[i] - _delta) / x;

                        if (y < val)
                        {
                            enterId = solver.CoId(i);
                            val = y;
                            cnum = j;
                        }
                    }
                }
            }

            if (cnum >= 0)
            {
                i = cidx.Index(cnum);
                x = cupd[i];
                val = (x > epsilon) ? ucb[i] : lcb[i];
                val = (val - cvec[i]) / x;
            }
            else if (pnum >= 0)
            {
                i = pidx.Index(pnum);
                x = pupd[i];
                val = (x > epsilon) ? upb[i] : lpb[i];
                val = (val - pvec[i]) / x;
            }
        }
        else
        {
            for (j = 0; j < pidx.Size; ++j)
            {
                i = pidx.Index(j);
                x = pupd[i];

                if (x > epsilon)
                {
                    if (lpb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lpb[i] - pvec[i] - _delta) / x;

                        if (y > val)
                        {
                            enterId = solver.Id(i);
                            val = y;
                            pnum = j;
                        }
                    }
                }
                else if (x < -epsilon)
                {
                    if (upb[i] < Num<R>.Infinity)
                    {
                        R y = (upb[i] - pvec[i] + _delta) / x;

                        if (y > val)
                        {
                            enterId = solver.Id(i);
                            val = y;
                            pnum = j;
                        }
                    }
                }
            }

            for (j = 0; j < cidx.Size; ++j)
            {
                i = cidx.Index(j);
                x = cupd[i];

                if (x > epsilon)
                {
                    if (lcb[i] > Num<R>.MinusInfinity)
                    {
                        R y = (lcb[i] - cvec[i] - _delta) / x;

                        if (y > val)
                        {
                            enterId = solver.CoId(i);
                            val = y;
                            cnum = j;
                        }
                    }
                }
                else if (x < -epsilon)
                {
                    if (ucb[i] < Num<R>.Infinity)
                    {
                        R y = (ucb[i] - cvec[i] + _delta) / x;

                        if (y > val)
                        {
                            enterId = solver.CoId(i);
                            val = y;
                            cnum = j;
                        }
                    }
                }
            }

            if (cnum >= 0)
            {
                i = cidx.Index(cnum);
                x = cupd[i];
                val = (x < epsilon) ? ucb[i] : lcb[i];
                val = (val - cvec[i]) / x;
            }
            else if (pnum >= 0)
            {
                i = pidx.Index(pnum);
                x = pupd[i];
                val = (x < epsilon) ? upb[i] : lpb[i];
                val = (val - pvec[i]) / x;
            }
        }

        if (enterId.IsValid && solver.IsBasic(enterId))
        {
            if (cnum >= 0)
                solver.CoPvec().Delta.ClearNum(cnum);
            else if (pnum >= 0)
                solver.PVec().Delta.ClearNum(pnum);

            return SelectEnter(ref max, 0, false);
        }

        max = val;

        return enterId;
    }
}
