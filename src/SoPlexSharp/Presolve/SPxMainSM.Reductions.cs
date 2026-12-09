// Port of spxmainsm.hpp (SoPlex 9.0.0): row/column/dual reductions, aggregation, duplicates, main loop.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public sealed partial class SPxMainSM<R>
{
    /// <summary>performs simplification steps on the rows of the LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult SimplifyRows(SPxLPBase<R> lp, ref bool again)
    {
        // This method simplifies the rows of the LP.
        //
        // The following operations are done:
        // 1. detect implied free variables
        // 2. detect implied free constraints
        // 3. detect infeasible constraints
        // 4. remove unconstrained constraints
        // 5. remove empty constraints
        // 6. remove row singletons and tighten the corresponding variable bounds if necessary
        // 7. remove doubleton equation, aka aggregation
        // 8. detect forcing rows and fix the corresponding variables

        int remRows = 0;
        int remNzos = 0;
        int chgLRhs = 0;
        int chgBnds = 0;
        int keptBnds = 0;
        int keptLRhs = 0;

        int oldRows = lp.NRows;

        bool redundantLower;
        bool redundantUpper;
        bool redundantLhs;
        bool redundantRhs;

        R feastol = Feastol();
        R epsZero = EpsZero();
        R eps = Num<R>.From(_tolerances!.Epsilon);

        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            SVectorBase<R> row = lp.RowVector(i);

            // compute bounds on constraint value
            R lhsBnd = R.Zero; // minimal activity (finite summands)
            R rhsBnd = R.Zero; // maximal activity (finite summands)
            int lhsCnt = 0; // number of R(-infinity) summands in minimal activity
            int rhsCnt = 0; // number of +R(infinity) summands in maximal activity

            for (int k = 0; k < row.Size; ++k)
            {
                R aij = row.Value(k);
                int j = row.Index(k);

                if (!Spx.IsNotZero(aij, TinyCoef))
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                    {
                        spxout.Out.Write("Warning: tiny nonzero coefficient ").Write(aij).Write(" in row ").Write(i).Write("\n");
                        spxout.End(old);
                    }
                }

                if (aij > R.Zero)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity)
                        ++lhsCnt;
                    else
                        lhsBnd += aij * lp.Lower(j);

                    if (lp.Upper(j) >= Num<R>.Infinity)
                        ++rhsCnt;
                    else
                        rhsBnd += aij * lp.Upper(j);
                }
                else if (aij < R.Zero)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity)
                        ++rhsCnt;
                    else
                        rhsBnd += aij * lp.Lower(j);

                    if (lp.Upper(j) >= Num<R>.Infinity)
                        ++lhsCnt;
                    else
                        lhsBnd += aij * lp.Upper(j);
                }
            }

            // 1. detect implied free variables
            if (rhsCnt <= 1 || lhsCnt <= 1)
            {
                for (int k = 0; k < row.Size; ++k)
                {
                    R aij = row.Value(k);
                    int j = row.Index(k);

                    redundantLower = false;
                    redundantUpper = false;

                    if (aij > R.Zero)
                    {
                        if (lp.Lhs(i) > Num<R>.MinusInfinity && lp.Lower(j) > Num<R>.MinusInfinity && rhsCnt <= 1
                            && Spx.NErel(lp.Lhs(i), rhsBnd, feastol)
                            // do not perform if strongly different orders of magnitude occur
                            && R.Abs(lp.Lhs(i) / Spx.MaxAbs(rhsBnd, R.One)) > eps)
                        {
                            R lo = Num<R>.MinusInfinity;
                            R scale = Spx.MaxAbs(lp.Lhs(i), rhsBnd);

                            if (scale < R.One)
                                scale = R.One;

                            R z = (lp.Lhs(i) / scale) - (rhsBnd / scale);

                            if (Spx.IsZero(z, epsZero))
                                z = R.Zero;

                            Debug.Assert(rhsCnt > 0 || lp.Upper(j) < Num<R>.Infinity);

                            if (rhsCnt == 0)
                                lo = lp.Upper(j) + z * scale / aij;
                            else if (lp.Upper(j) >= Num<R>.Infinity)
                                lo = z * scale / aij;

                            if (Spx.IsZero(lo, epsZero))
                                lo = R.Zero;

                            if (Spx.GErel(lo, lp.Lower(j), feastol))
                                redundantLower = true;
                        }

                        if (lp.Rhs(i) < Num<R>.Infinity && lp.Upper(j) < Num<R>.Infinity && lhsCnt <= 1
                            && Spx.NErel(lp.Rhs(i), lhsBnd, feastol)
                            // do not perform if strongly different orders of magnitude occur
                            && R.Abs(lp.Rhs(i) / Spx.MaxAbs(lhsBnd, R.One)) > eps)
                        {
                            R up = Num<R>.Infinity;
                            R scale = Spx.MaxAbs(lp.Rhs(i), lhsBnd);

                            if (scale < R.One)
                                scale = R.One;

                            R z = (lp.Rhs(i) / scale) - (lhsBnd / scale);

                            if (Spx.IsZero(z, epsZero))
                                z = R.Zero;

                            Debug.Assert(lhsCnt > 0 || lp.Lower(j) > Num<R>.MinusInfinity);

                            if (lhsCnt == 0)
                                up = lp.Lower(j) + z * scale / aij;
                            else if (lp.Lower(j) <= Num<R>.MinusInfinity)
                                up = z * scale / aij;

                            if (Spx.IsZero(up, epsZero))
                                up = R.Zero;

                            if (Spx.LErel(up, lp.Upper(j), feastol))
                                redundantUpper = true;
                        }

                        if (redundantLower)
                        {
                            // no upper bound on x_j OR redundant upper bound
                            if ((lp.Upper(j) >= Num<R>.Infinity) || redundantUpper || (!_keepbounds))
                            {
                                ++lhsCnt;
                                lhsBnd -= aij * lp.Lower(j);

                                lp.ChangeLower(j, Num<R>.MinusInfinity);
                                ++chgBnds;
                            }
                            else
                                ++keptBnds;
                        }

                        if (redundantUpper)
                        {
                            // no lower bound on x_j OR redundant lower bound
                            if ((lp.Lower(j) <= Num<R>.MinusInfinity) || redundantLower || (!_keepbounds))
                            {
                                ++rhsCnt;
                                rhsBnd -= aij * lp.Upper(j);

                                lp.ChangeUpper(j, Num<R>.Infinity);
                                ++chgBnds;
                            }
                            else
                                ++keptBnds;
                        }
                    }
                    else if (aij < R.Zero)
                    {
                        if (lp.Lhs(i) > Num<R>.MinusInfinity && lp.Upper(j) < Num<R>.Infinity && rhsCnt <= 1
                            && Spx.NErel(lp.Lhs(i), rhsBnd, feastol)
                            // do not perform if strongly different orders of magnitude occur
                            && R.Abs(lp.Lhs(i) / Spx.MaxAbs(rhsBnd, R.One)) > eps)
                        {
                            R up = Num<R>.Infinity;
                            R scale = Spx.MaxAbs(lp.Lhs(i), rhsBnd);

                            if (scale < R.One)
                                scale = R.One;

                            R z = (lp.Lhs(i) / scale) - (rhsBnd / scale);

                            if (Spx.IsZero(z, epsZero))
                                z = R.Zero;

                            Debug.Assert(rhsCnt > 0 || lp.Lower(j) > Num<R>.MinusInfinity);

                            if (rhsCnt == 0)
                                up = lp.Lower(j) + z * scale / aij;
                            else if (lp.Lower(j) <= Num<R>.MinusInfinity)
                                up = z * scale / aij;

                            if (Spx.IsZero(up, epsZero))
                                up = R.Zero;

                            if (Spx.LErel(up, lp.Upper(j), feastol))
                                redundantUpper = true;
                        }

                        if (lp.Rhs(i) < Num<R>.Infinity && lp.Lower(j) > Num<R>.MinusInfinity && lhsCnt <= 1
                            && Spx.NErel(lp.Rhs(i), lhsBnd, feastol)
                            // do not perform if strongly different orders of magnitude occur
                            && R.Abs(lp.Rhs(i) / Spx.MaxAbs(lhsBnd, R.One)) > eps)
                        {
                            R lo = Num<R>.MinusInfinity;
                            R scale = Spx.MaxAbs(lp.Rhs(i), lhsBnd);

                            if (scale < R.One)
                                scale = R.One;

                            R z = (lp.Rhs(i) / scale) - (lhsBnd / scale);

                            if (Spx.IsZero(z, epsZero))
                                z = R.Zero;

                            Debug.Assert(lhsCnt > 0 || lp.Upper(j) < Num<R>.Infinity);

                            if (lhsCnt == 0)
                                lo = lp.Upper(j) + z * scale / aij;
                            else if (lp.Upper(j) >= Num<R>.Infinity)
                                lo = z * scale / aij;

                            if (Spx.IsZero(lo, epsZero))
                                lo = R.Zero;

                            if (Spx.GErel(lo, lp.Lower(j), eps))
                                redundantLower = true;
                        }

                        if (redundantUpper)
                        {
                            // no lower bound on x_j OR redundant lower bound
                            if ((lp.Lower(j) <= Num<R>.MinusInfinity) || redundantLower || (!_keepbounds))
                            {
                                ++lhsCnt;
                                lhsBnd -= aij * lp.Upper(j);

                                lp.ChangeUpper(j, Num<R>.Infinity);
                                ++chgBnds;
                            }
                            else
                                ++keptBnds;
                        }

                        if (redundantLower)
                        {
                            // no upper bound on x_j OR redundant upper bound
                            if ((lp.Upper(j) >= Num<R>.Infinity) || redundantUpper || (!_keepbounds))
                            {
                                ++rhsCnt;
                                rhsBnd -= aij * lp.Lower(j);

                                lp.ChangeLower(j, Num<R>.MinusInfinity);
                                ++chgBnds;
                            }
                            else
                                ++keptBnds;
                        }
                    }
                }
            }

            redundantLhs = false;
            redundantRhs = false;

            // 2. detect implied free constraints
            if (lp.Lhs(i) > Num<R>.MinusInfinity && lhsCnt == 0 && Spx.GErel(lhsBnd, lp.Lhs(i), feastol))
                redundantLhs = true;

            if (lp.Rhs(i) < Num<R>.Infinity && rhsCnt == 0 && Spx.LErel(rhsBnd, lp.Rhs(i), feastol))
                redundantRhs = true;

            if (redundantLhs)
            {
                // no rhs for constraint i OR redundant rhs
                if ((lp.Rhs(i) >= Num<R>.Infinity) || redundantRhs || (!_keepbounds))
                {
                    lp.ChangeLhs(i, Num<R>.MinusInfinity);
                    ++chgLRhs;
                }
                else
                    ++keptLRhs;
            }

            if (redundantRhs)
            {
                // no lhs for constraint i OR redundant lhs
                if ((lp.Lhs(i) <= Num<R>.MinusInfinity) || redundantLhs || (!_keepbounds))
                {
                    lp.ChangeRhs(i, Num<R>.Infinity);
                    ++chgLRhs;
                }
                else
                    ++keptLRhs;
            }

            // 3. infeasible constraint
            if (Spx.LTrel(lp.Rhs(i), lp.Lhs(i), feastol) ||
                (Spx.LTrel(rhsBnd, lp.Lhs(i), feastol) && rhsCnt == 0) ||
                (Spx.GTrel(lhsBnd, lp.Rhs(i), feastol) && lhsCnt == 0))
            {
                return SimplifierResult.Infeasible;
            }

            // 4. unconstrained constraint
            if (lp.Lhs(i) <= Num<R>.MinusInfinity && lp.Rhs(i) >= Num<R>.Infinity)
            {
                _hist.Add(new FreeConstraintPS(lp, i, _tolerances));

                ++remRows;
                remNzos += row.Size;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.FreeRow];

                continue;
            }

            // 5. empty constraint
            if (row.Size == 0)
            {
                if (Spx.LT(lp.Rhs(i), R.Zero, feastol) || Spx.GT(lp.Lhs(i), R.Zero, feastol))
                    return SimplifierResult.Infeasible;

                _hist.Add(new EmptyConstraintPS(lp, i, _tolerances));

                ++remRows;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.EmptyRow];

                continue;
            }

            // 6. row singleton
            if (row.Size == 1)
            {
                // C++ ignores the result here
                RemoveRowSingleton(lp, row, ref i);
                continue;
            }

            // 7. row doubleton, aka. simple aggregation of two variables in an equation
            if (row.Size == 2 && Spx.EQrel(lp.Lhs(i), lp.Rhs(i), feastol))
            {
                AggregateVars(lp, row, ref i);
                continue;
            }

            // 8. forcing constraint (postsolving)
            // fix variables to obtain the upper bound on constraint value
            if (rhsCnt == 0 && Spx.EQrel(rhsBnd, lp.Lhs(i), feastol))
            {
                var fixedCol = new DataArray<bool>(row.Size);
                var lowers = new DataArray<R>(row.Size);
                var uppers = new DataArray<R>(row.Size);

                for (int k = 0; k < row.Size; ++k)
                {
                    R aij = row.Value(k);
                    int j = row.Index(k);

                    fixedCol[k] = !Spx.EQrel(lp.Upper(j), lp.Lower(j), epsZero);

                    lowers[k] = lp.Lower(j);
                    uppers[k] = lp.Upper(j);

                    if (aij > R.Zero)
                        lp.ChangeLower(j, lp.Upper(j));
                    else
                        lp.ChangeUpper(j, lp.Lower(j));
                }

                _hist.Add(new ForceConstraintPS(lp, i, true, fixedCol, lowers, uppers, _tolerances));

                ++remRows;
                remNzos += row.Size;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.ForceRow];

                continue;
            }

            // fix variables to obtain the lower bound on constraint value
            if (lhsCnt == 0 && Spx.EQrel(lhsBnd, lp.Rhs(i), feastol))
            {
                var fixedCol = new DataArray<bool>(row.Size);
                var lowers = new DataArray<R>(row.Size);
                var uppers = new DataArray<R>(row.Size);

                for (int k = 0; k < row.Size; ++k)
                {
                    R aij = row.Value(k);
                    int j = row.Index(k);

                    fixedCol[k] = !Spx.EQrel(lp.Upper(j), lp.Lower(j), epsZero);

                    lowers[k] = lp.Lower(j);
                    uppers[k] = lp.Upper(j);

                    if (aij > R.Zero)
                        lp.ChangeUpper(j, lp.Lower(j));
                    else
                        lp.ChangeLower(j, lp.Upper(j));
                }

                _hist.Add(new ForceConstraintPS(lp, i, false, fixedCol, lowers, uppers, _tolerances));

                ++remRows;
                remNzos += row.Size;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.ForceRow];

                continue;
            }
        }

        Debug.Assert(remRows > 0 || remNzos == 0);

        if (remRows + chgLRhs + chgBnds > 0)
        {
            _remRows += remRows;
            _remNzos += remNzos;
            _chgLRhs += chgLRhs;
            _chgBnds += chgBnds;
            _keptBnds += keptBnds;
            _keptLRhs += keptLRhs;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (rows) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remNzos).Write(" non-zeros, ")
                    .Write(chgBnds).Write(" col bounds, ")
                    .Write(chgLRhs).Write(" row bounds; kept ")
                    .Write(keptBnds).Write(" column bounds, ")
                    .Write(keptLRhs).Write(" row bounds").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remRows) > _minReduction * R.CreateTruncating(oldRows))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>performs simplification steps on the columns of the LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult SimplifyCols(SPxLPBase<R> lp, ref bool again)
    {
        // This method simplifies the columns of the LP.
        //
        // The following operations are done:
        // 1. detect empty columns and fix corresponding variables
        // 2. detect variables that are unconstrained from below or above
        //    and fix corresponding variables or remove involved constraints
        // 3. fix variables
        // 4. use column singleton variables with zero objective to adjust constraint bounds
        // 5. (not free) column singleton combined with doubleton equation are
        //    used to make the column singleton variable free
        // 6. substitute (implied) free column singletons

        int remRows = 0;
        int remCols = 0;
        int remNzos = 0;
        int chgBnds = 0;

        int oldCols = lp.NCols;
        int oldRows = lp.NRows;

        R feastol = Feastol();
        R epsZero = EpsZero();

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            SVectorBase<R> col = lp.ColVector(j);

            // infeasible bounds
            if (Spx.GTrel(lp.Lower(j), lp.Upper(j), feastol))
                return SimplifierResult.Infeasible;

            // 1. empty column
            if (col.Size == 0)
            {
                R val;

                if (lp.MaxObj(j) > R.Zero)
                {
                    if (lp.Upper(j) >= Num<R>.Infinity)
                        return SimplifierResult.Unbounded;

                    val = lp.Upper(j);
                }
                else if (lp.MaxObj(j) < R.Zero)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity)
                        return SimplifierResult.Unbounded;

                    val = lp.Lower(j);
                }
                else
                {
                    Debug.Assert(Spx.IsZero(lp.MaxObj(j), epsZero));

                    // any value within the bounds is ok
                    if (lp.Lower(j) > Num<R>.MinusInfinity)
                        val = lp.Lower(j);
                    else if (lp.Upper(j) < Num<R>.Infinity)
                        val = lp.Upper(j);
                    else
                        val = R.Zero;
                }

                var ptr1 = new FixBoundsPS(lp, j, val, _tolerances);
                var ptr2 = new FixVariablePS(lp, this, j, val, _tolerances);
                _hist.Add(ptr1);
                _hist.Add(ptr2);

                ++remCols;
                RemoveCol(lp, j);

                ++_stat[(int)SimpleStep.EmptyCol];

                continue;
            }

            if (Spx.NErel(lp.Lower(j), lp.Upper(j), feastol))
            {
                // will be set to false if any constraint implies a bound on the variable
                bool loFree = true;
                bool upFree = true;

                // 1. fix and remove variables
                for (int k = 0; k < col.Size; ++k)
                {
                    if (!loFree && !upFree)
                        break;

                    int i = col.Index(k);

                    if (col.Value(k) > R.Zero)
                    {
                        if (lp.Rhs(i) < Num<R>.Infinity)
                            upFree = false;

                        if (lp.Lhs(i) > Num<R>.MinusInfinity)
                            loFree = false;
                    }
                    else if (col.Value(k) < R.Zero)
                    {
                        if (lp.Rhs(i) < Num<R>.Infinity)
                            loFree = false;

                        if (lp.Lhs(i) > Num<R>.MinusInfinity)
                            upFree = false;
                    }
                }

                // 2. detect variables that are unconstrained from below or above
                // max  3 x
                // s.t. 5 x >= 8
                if (Spx.GT(lp.MaxObj(j), R.Zero, epsZero) && upFree)
                {
                    if (lp.Upper(j) >= Num<R>.Infinity)
                        return SimplifierResult.Unbounded;

                    _hist.Add(new FixBoundsPS(lp, j, lp.Upper(j), _tolerances));
                    lp.ChangeLower(j, lp.Upper(j));
                }
                // max -3 x
                // s.t. 5 x <= 8
                else if (Spx.LT(lp.MaxObj(j), R.Zero, epsZero) && loFree)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity)
                        return SimplifierResult.Unbounded;

                    _hist.Add(new FixBoundsPS(lp, j, lp.Lower(j), _tolerances));
                    lp.ChangeUpper(j, lp.Lower(j));
                }
                else if (Spx.IsZero(lp.MaxObj(j), epsZero))
                {
                    bool unconstrainedBelow = loFree && lp.Lower(j) <= Num<R>.MinusInfinity;
                    bool unconstrainedAbove = upFree && lp.Upper(j) >= Num<R>.Infinity;

                    if (unconstrainedBelow || unconstrainedAbove)
                    {
                        var colIdxSorted = new DSVectorBase<R>(col);
                        IdxCompare compare = default;

                        // sort col elements by increasing idx; nonzeros should not contain nan or inf values
                        Sorter.QuickSort(colIdxSorted.Elements, colIdxSorted.Size, compare);

                        _hist.Add(new FreeZeroObjVariablePS(lp, j, unconstrainedBelow, colIdxSorted, _tolerances));

                        // we have to remove the rows with larger idx first, because otherwise the rows are reorder and
                        // indices are out-of-date
                        remRows += col.Size;

                        for (int k = colIdxSorted.Size - 1; k >= 0; --k)
                            RemoveRow(lp, colIdxSorted.Index(k));

                        // remove column
                        RemoveCol(lp, j);

                        // statistics (col still refers to the removed column object, as in C++)
                        for (int k = 0; k < col.Size; ++k)
                        {
                            int l = col.Index(k);
                            remNzos += lp.RowVector(l).Size;
                        }

                        ++_stat[(int)SimpleStep.FreeZobjCol];
                        ++remCols;

                        continue;
                    }
                }
            }

            // 3. fix variable
            if (Spx.EQrel(lp.Lower(j), lp.Upper(j), feastol))
            {
                FixColumn(lp, j);

                ++remCols;
                remNzos += col.Size;
                RemoveCol(lp, j);

                ++_stat[(int)SimpleStep.FixCol];

                continue;
            }

            // handle column singletons
            if (col.Size == 1)
            {
                R aij = col.Value(0);
                int i = col.Index(0);

                // 4. column singleton with zero objective
                if (Spx.IsZero(lp.MaxObj(j), epsZero))
                {
                    R lhs = Num<R>.MinusInfinity;
                    R rhs = Num<R>.Infinity;

                    if (Spx.GT(aij, R.Zero, epsZero))
                    {
                        if (lp.Lhs(i) > Num<R>.MinusInfinity && lp.Upper(j) < Num<R>.Infinity)
                            lhs = lp.Lhs(i) - aij * lp.Upper(j);

                        if (lp.Rhs(i) < Num<R>.Infinity && lp.Lower(j) > Num<R>.MinusInfinity)
                            rhs = lp.Rhs(i) - aij * lp.Lower(j);
                    }
                    else if (Spx.LT(aij, R.Zero, epsZero))
                    {
                        if (lp.Lhs(i) > Num<R>.MinusInfinity && lp.Lower(j) > Num<R>.MinusInfinity)
                            lhs = lp.Lhs(i) - aij * lp.Lower(j);

                        if (lp.Rhs(i) < Num<R>.Infinity && lp.Upper(j) < Num<R>.Infinity)
                            rhs = lp.Rhs(i) - aij * lp.Upper(j);
                    }
                    else
                    {
                        lhs = lp.Lhs(i);
                        rhs = lp.Rhs(i);
                    }

                    if (Spx.IsZero(lhs, epsZero))
                        lhs = R.Zero;

                    if (Spx.IsZero(rhs, epsZero))
                        rhs = R.Zero;

                    _hist.Add(new ZeroObjColSingletonPS(lp, j, i, _tolerances));

                    lp.ChangeRange(i, lhs, rhs);

                    ++remCols;
                    ++remNzos;
                    RemoveCol(lp, j);

                    ++_stat[(int)SimpleStep.ZobjSingletonCol];

                    if (lp.Lhs(i) <= Num<R>.MinusInfinity && lp.Rhs(i) >= Num<R>.Infinity)
                    {
                        _hist.Add(new FreeConstraintPS(lp, i, _tolerances));

                        ++remRows;
                        RemoveRow(lp, i);

                        ++_stat[(int)SimpleStep.FreeRow];
                    }

                    continue;
                }
                // 5. not free column singleton combined with doubleton equation
                else if (Spx.EQrel(lp.Lhs(i), lp.Rhs(i), feastol) &&
                         lp.RowVector(i).Size == 2 &&
                         (lp.Lower(j) > Num<R>.MinusInfinity || lp.Upper(j) < Num<R>.Infinity))
                {
                    R lhs = lp.Lhs(i);
                    SVectorBase<R> row = lp.RowVector(i);

                    R aik;
                    int k;

                    if (row.Index(0) == j)
                    {
                        aik = row.Value(1);
                        k = row.Index(1);
                    }
                    else if (row.Index(1) == j)
                    {
                        aik = row.Value(0);
                        k = row.Index(0);
                    }
                    else
                        throw new SPxInternalCodeException("XMAISM11 This should never happen.");

                    R lo, up;

                    R oldLower = lp.Lower(k);
                    R oldUpper = lp.Upper(k);

                    R scale1 = Spx.MaxAbs(lhs, aij * lp.Upper(j));
                    R scale2 = Spx.MaxAbs(lhs, aij * lp.Lower(j));

                    if (scale1 < R.One)
                        scale1 = R.One;

                    if (scale2 < R.One)
                        scale2 = R.One;

                    R z1 = (lhs / scale1) - (aij * lp.Upper(j) / scale1);
                    R z2 = (lhs / scale2) - (aij * lp.Lower(j) / scale2);

                    if (Spx.IsZero(z1, epsZero))
                        z1 = R.Zero;

                    if (Spx.IsZero(z2, epsZero))
                        z2 = R.Zero;

                    if (aij * aik > R.Zero)
                    {
                        lo = (lp.Upper(j) >= Num<R>.Infinity) ? Num<R>.MinusInfinity : z1 * scale1 / aik;
                        up = (lp.Lower(j) <= Num<R>.MinusInfinity) ? Num<R>.Infinity : z2 * scale2 / aik;
                    }
                    else if (aij * aik < R.Zero)
                    {
                        lo = (lp.Lower(j) <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : z2 * scale2 / aik;
                        up = (lp.Upper(j) >= Num<R>.Infinity) ? Num<R>.Infinity : z1 * scale1 / aik;
                    }
                    else
                        throw new SPxInternalCodeException("XMAISM12 This should never happen.");

                    if (Spx.GTrel(lo, lp.Lower(k), epsZero))
                        lp.ChangeLower(k, lo);

                    if (Spx.LTrel(up, lp.Upper(k), epsZero))
                        lp.ChangeUpper(k, up);

                    // infeasible bounds
                    if (Spx.GTrel(lp.Lower(k), lp.Upper(k), feastol))
                        return SimplifierResult.Infeasible;

                    _hist.Add(new DoubletonEquationPS(lp, j, k, i, oldLower, oldUpper, _tolerances));

                    if (lp.Lower(j) > Num<R>.MinusInfinity && lp.Upper(j) < Num<R>.Infinity)
                        chgBnds += 2;
                    else
                        ++chgBnds;

                    lp.ChangeBounds(j, Num<R>.MinusInfinity, Num<R>.Infinity);

                    ++_stat[(int)SimpleStep.DoubletonRow];
                }

                // 6. (implied) free column singleton
                if (lp.Lower(j) <= Num<R>.MinusInfinity && lp.Upper(j) >= Num<R>.Infinity)
                {
                    R slackVal = lp.Lhs(i);

                    // constraint i is an inequality constraint -> transform into equation type
                    if (Spx.NErel(lp.Lhs(i), lp.Rhs(i), feastol))
                    {
                        // do nothing if constraint i is unconstrained
                        if (lp.Lhs(i) <= Num<R>.MinusInfinity && lp.Rhs(i) >= Num<R>.Infinity)
                            continue;

                        // introduce slack variable to obtain equality constraint
                        R sMaxObj = lp.MaxObj(j) / aij; // after substituting variable j in objective
                        R sLo = lp.Lhs(i);
                        R sUp = lp.Rhs(i);

                        if (Spx.GT(sMaxObj, R.Zero, epsZero))
                        {
                            if (sUp >= Num<R>.Infinity)
                                return SimplifierResult.Unbounded;

                            slackVal = sUp;
                        }
                        else if (Spx.LT(sMaxObj, R.Zero, epsZero))
                        {
                            if (sLo <= Num<R>.MinusInfinity)
                                return SimplifierResult.Unbounded;

                            slackVal = sLo;
                        }
                        else
                        {
                            Debug.Assert(Spx.IsZero(sMaxObj, epsZero));

                            // any value within the bounds is ok
                            if (sLo > Num<R>.MinusInfinity)
                                slackVal = sLo;
                            else if (sUp < Num<R>.Infinity)
                                slackVal = sUp;
                            else
                                throw new SPxInternalCodeException("XMAISM13 This should never happen.");
                        }
                    }

                    _hist.Add(new FreeColSingletonPS(lp, this, j, i, slackVal, _tolerances));

                    SVectorBase<R> row = lp.RowVector(i);

                    for (int h = 0; h < row.Size; ++h)
                    {
                        int k = row.Index(h);

                        if (k != j)
                        {
                            R newObj = lp.Obj(k) - (lp.Obj(j) * row.Value(h) / aij);
                            lp.ChangeObj(k, newObj);
                        }
                    }

                    ++remRows;
                    ++remCols;
                    remNzos += row.Size;
                    RemoveRow(lp, i);
                    RemoveCol(lp, j);

                    ++_stat[(int)SimpleStep.FreeSingletonCol];

                    continue;
                }
            }
        }

        if (remCols + remRows > 0)
        {
            _remRows += remRows;
            _remCols += remCols;
            _remNzos += remNzos;
            _chgBnds += chgBnds;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (columns) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remCols).Write(" cols, ")
                    .Write(remNzos).Write(" non-zeros, ")
                    .Write(chgBnds).Write(" col bounds").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remCols + remRows) > _minReduction * R.CreateTruncating(oldCols + oldRows))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>performs simplification steps on the LP based on dual concepts.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult SimplifyDual(SPxLPBase<R> lp, ref bool again)
    {
        // This method simplifies LP using the following dual structures:
        //
        // 1. dominated columns
        // 2. weakly dominated columns
        //
        // For constructing the dual variables, it is assumed that the objective sense is max

        int remRows = 0;
        int remCols = 0;
        int remNzos = 0;

        int oldRows = lp.NRows;
        int oldCols = lp.NCols;

        var dualVarLo = new VectorBase<R>(lp.NRows);
        var dualVarUp = new VectorBase<R>(lp.NRows);
        var dualConsLo = new VectorBase<R>(lp.NCols);
        var dualConsUp = new VectorBase<R>(lp.NCols);

        R opttol = Opttol();
        R feastol = Feastol();

        // init
        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            // check for unconstrained constraints
            if (lp.Lhs(i) <= Num<R>.MinusInfinity && lp.Rhs(i) >= Num<R>.Infinity)
            {
                _hist.Add(new FreeConstraintPS(lp, i, _tolerances));

                ++remRows;
                remNzos += lp.RowVector(i).Size;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.FreeRow];

                continue;
            }

            // corresponds to maximization sense
            dualVarLo[i] = (lp.Lhs(i) <= Num<R>.MinusInfinity) ? R.Zero : Num<R>.MinusInfinity;
            dualVarUp[i] = (lp.Rhs(i) >= Num<R>.Infinity) ? R.Zero : Num<R>.Infinity;
        }

        // compute bounds on the dual variables using column singletons
        for (int j = 0; j < lp.NCols; ++j)
        {
            if (lp.ColVector(j).Size == 1)
            {
                int i = lp.ColVector(j).Index(0);
                R aij = lp.ColVector(j).Value(0);

                R bound = lp.MaxObj(j) / aij;

                if (aij > R.Zero)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity && bound < dualVarUp[i])
                        dualVarUp[i] = bound;

                    if (lp.Upper(j) >= Num<R>.Infinity && bound > dualVarLo[i])
                        dualVarLo[i] = bound;
                }
                else if (aij < R.Zero)
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity && bound > dualVarLo[i])
                        dualVarLo[i] = bound;

                    if (lp.Upper(j) >= Num<R>.Infinity && bound < dualVarUp[i])
                        dualVarUp[i] = bound;
                }
            }
        }

        // compute bounds on the dual constraints
        for (int j = 0; j < lp.NCols; ++j)
        {
            dualConsLo[j] = dualConsUp[j] = R.Zero;

            SVectorBase<R> col = lp.ColVector(j);

            for (int k = 0; k < col.Size; ++k)
            {
                if (dualConsLo[j] <= Num<R>.MinusInfinity && dualConsUp[j] >= Num<R>.Infinity)
                    break;

                R aij = col.Value(k);
                int i = col.Index(k);

                if (aij > R.Zero)
                {
                    if (dualVarLo[i] <= Num<R>.MinusInfinity)
                        dualConsLo[j] = Num<R>.MinusInfinity;
                    else
                        dualConsLo[j] += aij * dualVarLo[i];

                    if (dualVarUp[i] >= Num<R>.Infinity)
                        dualConsUp[j] = Num<R>.Infinity;
                    else
                        dualConsUp[j] += aij * dualVarUp[i];
                }
                else if (aij < R.Zero)
                {
                    if (dualVarLo[i] <= Num<R>.MinusInfinity)
                        dualConsUp[j] = Num<R>.Infinity;
                    else
                        dualConsUp[j] += aij * dualVarLo[i];

                    if (dualVarUp[i] >= Num<R>.Infinity)
                        dualConsLo[j] = Num<R>.MinusInfinity;
                    else
                        dualConsLo[j] += aij * dualVarUp[i];
                }
            }
        }

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            if (lp.ColVector(j).Size <= 1)
                continue;

            // dual infeasibility checks
            if (Spx.LTrel(dualConsUp[j], dualConsLo[j], opttol))
                return SimplifierResult.DualInfeasible;

            R obj = lp.MaxObj(j);

            // 1. dominated column
            // Is the problem really unbounded in the cases below ??? Or is only dual infeasibility be shown
            if (Spx.GTrel(obj, dualConsUp[j], opttol))
            {
                if (lp.Upper(j) >= Num<R>.Infinity)
                {
                    spxout?.Msg(SPxOut.Verbosity.Info2, " unbounded\n");
                    return SimplifierResult.Unbounded;
                }

                _hist.Add(new FixBoundsPS(lp, j, lp.Upper(j), _tolerances));
                lp.ChangeLower(j, lp.Upper(j));

                ++_stat[(int)SimpleStep.DominatedCol];
            }
            else if (Spx.LTrel(obj, dualConsLo[j], opttol))
            {
                if (lp.Lower(j) <= Num<R>.MinusInfinity)
                {
                    spxout?.Msg(SPxOut.Verbosity.Info2, " unbounded\n");
                    return SimplifierResult.Unbounded;
                }

                _hist.Add(new FixBoundsPS(lp, j, lp.Lower(j), _tolerances));
                lp.ChangeUpper(j, lp.Lower(j));

                ++_stat[(int)SimpleStep.DominatedCol];
            }
            // 2. weakly dominated column (no postsolving)
            else if (lp.Upper(j) < Num<R>.Infinity && Spx.EQrel(obj, dualConsUp[j], opttol))
            {
                _hist.Add(new FixBoundsPS(lp, j, lp.Upper(j), _tolerances));
                lp.ChangeLower(j, lp.Upper(j));

                ++_stat[(int)SimpleStep.WeaklyDominatedCol];
            }
            else if (lp.Lower(j) > Num<R>.MinusInfinity && Spx.EQrel(obj, dualConsLo[j], opttol))
            {
                _hist.Add(new FixBoundsPS(lp, j, lp.Lower(j), _tolerances));
                lp.ChangeUpper(j, lp.Lower(j));

                ++_stat[(int)SimpleStep.WeaklyDominatedCol];
            }

            // fix column
            if (Spx.EQrel(lp.Lower(j), lp.Upper(j), feastol))
            {
                FixColumn(lp, j);

                ++remCols;
                remNzos += lp.ColVector(j).Size;
                RemoveCol(lp, j);

                ++_stat[(int)SimpleStep.FixCol];
            }
        }

        Debug.Assert(remRows > 0 || remCols > 0 || remNzos == 0);

        if (remCols + remRows > 0)
        {
            _remRows += remRows;
            _remCols += remCols;
            _remNzos += remNzos;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (dual) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remCols).Write(" cols, ")
                    .Write(remNzos).Write(" non-zeros").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remCols + remRows) > _minReduction * R.CreateTruncating(oldCols + oldRows))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>performs multi-aggregations of variables based upon constraint activitu.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult Multiaggregation(SPxLPBase<R> lp, ref bool again)
    {
        // this simplifier eliminates rows and columns by performing multi aggregations as identified by the
        // constraint activities.
        int remRows = 0;
        int remCols = 0;
        int remNzos = 0;

        int oldRows = lp.NRows;
        int oldCols = lp.NCols;

        var upLocks = new VectorBase<R>(lp.NCols);
        var downLocks = new VectorBase<R>(lp.NCols);

        R feastol = Feastol();
        R eps = Num<R>.From(_tolerances!.Epsilon);
        R one = R.One;

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            // setting the locks on the variables
            upLocks[j] = R.Zero;
            downLocks[j] = R.Zero;

            if (lp.ColVector(j).Size <= 1)
                continue;

            SVectorBase<R> col = lp.ColVector(j);

            for (int k = 0; k < col.Size; ++k)
            {
                R aij = col.Value(k);

                if (lp.Lhs(col.Index(k)) > Num<R>.MinusInfinity && lp.Rhs(col.Index(k)) < Num<R>.Infinity)
                {
                    upLocks[j] += one;
                    downLocks[j] += one;
                }
                else if (lp.Lhs(col.Index(k)) > Num<R>.MinusInfinity)
                {
                    if (aij > R.Zero)
                        downLocks[j] += one;
                    else if (aij < R.Zero)
                        upLocks[j] += one;
                }
                else if (lp.Rhs(col.Index(k)) < Num<R>.Infinity)
                {
                    if (aij > R.Zero)
                        upLocks[j] += one;
                    else if (aij < R.Zero)
                        downLocks[j] += one;
                }
            }

            // multi-aggregate column
            if (upLocks[j] == one || downLocks[j] == one)
            {
                R lower = lp.Lower(j);
                R upper = lp.Upper(j);
                int maxOtherLocks;
                int bestpos = -1;
                bool bestislhs = true;

                for (int k = 0; k < col.Size; ++k)
                {
                    int rowNumber;
                    R lhs;
                    R rhs;
                    bool lhsExists;
                    bool rhsExists;
                    bool aggLhs;
                    bool aggRhs;

                    R val = col.Value(k);

                    rowNumber = col.Index(k);
                    lhs = lp.Lhs(rowNumber);
                    rhs = lp.Rhs(rowNumber);

                    if (Spx.EQ(lhs, rhs, feastol))
                        continue;

                    lhsExists = lhs > Num<R>.MinusInfinity;
                    rhsExists = rhs < Num<R>.Infinity;

                    if (lp.RowVector(rowNumber).Size <= 2)
                        maxOtherLocks = int.MaxValue;
                    else if (lp.RowVector(rowNumber).Size == 3)
                        maxOtherLocks = 3;
                    else if (lp.RowVector(rowNumber).Size == 4)
                        maxOtherLocks = 2;
                    else
                        maxOtherLocks = 1;

                    R maxOther = R.CreateTruncating(maxOtherLocks);

                    aggLhs = lhsExists
                             && ((col.Value(k) > R.Zero && lp.MaxObj(j) <= R.Zero && downLocks[j] == one && upLocks[j] <= maxOther)
                                 || (col.Value(k) < R.Zero && lp.MaxObj(j) >= R.Zero && upLocks[j] == one && downLocks[j] <= maxOther));
                    aggRhs = rhsExists
                             && ((col.Value(k) > R.Zero && lp.MaxObj(j) >= R.Zero && upLocks[j] == one && downLocks[j] <= maxOther)
                                 || (col.Value(k) < R.Zero && lp.MaxObj(j) <= R.Zero && downLocks[j] == one && upLocks[j] <= maxOther));

                    if (aggLhs || aggRhs)
                    {
                        // computing the minimum and maximum residuals if variable j is set to zero.
                        ComputeMinMaxResidualActivity(lp, rowNumber, j, out R minRes, out R maxRes);

                        // we will try to aggregate to the lhs
                        if (aggLhs)
                        {
                            // computing the values of the upper and lower bounds for the aggregated variables
                            ComputeMinMaxValues(lp, lhs, val, minRes, maxRes, out R minVal, out R maxVal);

                            Debug.Assert(Spx.LE(minVal, maxVal, eps));

                            // if the bounds of the aggregation and the original variable are equivalent, then we can reduce
                            if ((minVal > Num<R>.MinusInfinity && Spx.GT(minVal, lower, feastol))
                                && (maxVal < Num<R>.Infinity && Spx.LT(maxVal, upper, feastol)))
                            {
                                bestpos = col.Index(k);
                                bestislhs = true;
                                break;
                            }
                        }

                        // we will try to aggregate to the rhs
                        if (aggRhs)
                        {
                            // computing the values of the upper and lower bounds for the aggregated variables
                            ComputeMinMaxValues(lp, rhs, val, minRes, maxRes, out R minVal, out R maxVal);

                            Debug.Assert(Spx.LE(minVal, maxVal, eps));

                            if ((minVal > Num<R>.MinusInfinity && Spx.GT(minVal, lower, feastol))
                                && (maxVal < Num<R>.Infinity && Spx.LT(maxVal, upper, feastol)))
                            {
                                bestpos = col.Index(k);
                                bestislhs = false;
                                break;
                            }
                        }
                    }
                }

                // it is only possible to aggregate if a best position has been found
                if (bestpos >= 0)
                {
                    SVectorBase<R> bestRow = lp.RowVector(bestpos);
                    // aggregating the variable and applying the fixings to the all other constraints
                    R aggConstant = bestislhs ? lp.Lhs(bestpos) : lp.Rhs(bestpos); // this is the lhs or rhs of the aggregated row
                    R aggAij = bestRow[j]; // this is the coefficient of the deleted col

                    _hist.Add(new MultiAggregationPS(lp, this, bestpos, j, aggConstant, _tolerances));

                    for (int k = 0; k < col.Size; ++k)
                    {
                        if (col.Index(k) != bestpos)
                        {
                            int rowNumber = col.Index(k);
                            var updateRow = new VectorBase<R>(lp.NCols);
                            R updateRhs = lp.Rhs(col.Index(k));
                            R updateLhs = lp.Lhs(col.Index(k));

                            updateRow.Assign(lp.RowVector(col.Index(k)));

                            // updating the row with the best row
                            for (int l = 0; l < bestRow.Size; l++)
                            {
                                if (bestRow.Index(l) != j)
                                {
                                    if (lp.RowVector(rowNumber).Pos(bestRow.Index(l)) >= 0)
                                        lp.ChangeElement(rowNumber, bestRow.Index(l), updateRow[bestRow.Index(l)]
                                                                                      - updateRow[j] * bestRow.Value(l) / aggAij);
                                    else
                                        lp.ChangeElement(rowNumber, bestRow.Index(l), Num<R>.MinusOne * updateRow[j] * bestRow.Value(l) / aggAij);
                                }
                            }

                            // NOTE: I don't know whether we should change the LHS and RHS if they are currently at R(infinity)
                            if (lp.Rhs(rowNumber) < Num<R>.Infinity)
                                lp.ChangeRhs(rowNumber, updateRhs - updateRow[j] * aggConstant / aggAij);

                            if (lp.Lhs(rowNumber) > Num<R>.MinusInfinity)
                                lp.ChangeLhs(rowNumber, updateLhs - updateRow[j] * aggConstant / aggAij);

                            Debug.Assert(Spx.LE(lp.Lhs(rowNumber), lp.Rhs(rowNumber), eps));
                        }
                    }

                    for (int l = 0; l < bestRow.Size; l++)
                    {
                        if (bestRow.Index(l) != j)
                            lp.ChangeMaxObj(bestRow.Index(l), lp.MaxObj(bestRow.Index(l)) - lp.MaxObj(j) * bestRow.Value(l) / aggAij);
                    }

                    ++remCols;
                    remNzos += lp.ColVector(j).Size;
                    RemoveCol(lp, j);
                    ++remRows;
                    remNzos += lp.RowVector(bestpos).Size;
                    RemoveRow(lp, bestpos);

                    ++_stat[(int)SimpleStep.MultiAgg];
                }
            }
        }

        Debug.Assert(remRows > 0 || remCols > 0 || remNzos == 0);

        if (remCols + remRows > 0)
        {
            _remRows += remRows;
            _remCols += remCols;
            _remNzos += remNzos;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (multi-aggregation) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remCols).Write(" cols, ")
                    .Write(remNzos).Write(" non-zeros").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remCols + remRows) > _minReduction * R.CreateTruncating(oldCols + oldRows))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>removes duplicate rows.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult DuplicateRows(SPxLPBase<R> lp, ref bool again)
    {
        // This method simplifies the LP by removing duplicate rows
        // Duplicates are detected using the algorithm of Bixby and Wagner [1987]

        // Possible extension: use generalized definition of duplicate rows according to Andersen and Andersen
        // However: the resulting sparsification is often very small since the involved rows are usually very sparse

        int remRows = 0;
        int remNzos = 0;

        int oldRows = lp.NRows;

        // remove empty rows and columns
        SimplifierResult ret = RemoveEmpty(lp);

        if (ret != SimplifierResult.Okay)
            return ret;

        int rsRemRows = 0;

        for (int i = 0; i < lp.NRows; ++i)
        {
            SVectorBase<R> row = lp.RowVector(i);

            if (row.Size == 1)
            {
                RemoveRowSingleton(lp, row, ref i);
                rsRemRows++;
            }
        }

        if (rsRemRows > 0)
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier duplicate rows (row singleton stage) removed ")
                    .Write(rsRemRows).Write(" rows, ")
                    .Write(rsRemRows).Write(" non-zeros").Endl();
                spxout.End(old);
            }
        }

        if (lp.NRows < 2)
            return SimplifierResult.Okay;

        var pClass = new DataArray<int>(lp.NRows);    // class of parallel rows
        var classSize = new DataArray<int>(lp.NRows); // size of each class
        var scale = new DataArray<R>(lp.NRows);       // scaling factor for each row
        var idxSet = new IdxSet(lp.NRows, new int[lp.NRows]); // set of feasible indices for new pClass

        // init
        pClass[0] = 0;
        scale[0] = R.Zero;
        classSize[0] = lp.NRows;

        for (int i = 1; i < lp.NRows; ++i)
        {
            pClass[i] = 0;
            scale[i] = R.Zero;
            classSize[i] = 0;
            idxSet.AddIdx(i);
        }

        R oldVal = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);
        R epsZero = EpsZero();
        R feastol = Feastol();

        // main loop
        for (int j = 0; j < lp.NCols; ++j)
        {
            SVectorBase<R> col = lp.ColVector(j);

            for (int k = 0; k < col.Size; ++k)
            {
                R aij = col.Value(k);
                int i = col.Index(k);

                if (scale[i] == R.Zero)
                    scale[i] = aij;

                _classSetRows[pClass[i]].Add(i, aij / scale[i]);

                if (--classSize[pClass[i]] == 0)
                    idxSet.AddIdx(pClass[i]);
            }

            // update each parallel class with non-zero column entry
            for (int m = 0; m < col.Size; ++m)
            {
                int k = pClass[col.Index(m)];

                if (_classSetRows[k].Size > 0)
                {
                    // sort classSet[k] w.r.t. scaled column values
                    var compare = new ElementCompare(eps);

                    if (_classSetRows[k].Size > 1)
                        Sorter.QuickSort(_classSetRows[k].Elements, _classSetRows[k].Size, compare);

                    // use new index first
                    int classIdx = idxSet.Index(0);
                    idxSet.Remove(0);

                    for (int l = 0; l < _classSetRows[k].Size; ++l)
                    {
                        if (l != 0 && Spx.NErel(_classSetRows[k].Value(l), oldVal, epsZero))
                        {
                            classIdx = idxSet.Index(0);
                            idxSet.Remove(0);
                        }

                        pClass[_classSetRows[k].Index(l)] = classIdx;
                        ++classSize[classIdx];

                        oldVal = _classSetRows[k].Value(l);
                    }

                    _classSetRows[k].Clear();
                }
            }
        }

        var remRow = new DataArray<bool>(lp.NRows);

        for (int k = 0; k < lp.NRows; ++k)
            _dupRows[k].Clear();

        for (int k = 0; k < lp.NRows; ++k)
        {
            remRow[k] = false;
            // note: SVectorBase::add() skips zero values, so this adds nothing (as in C++)
            _dupRows[pClass[k]].Add(k, R.Zero);
        }

        int nRowsOldTmp = lp.NRows;
        var permTmp = new int[nRowsOldTmp];

        int idxFirstDupRows = -1;
        int idxLastDupRows = -1;

        for (int k = 0; k < lp.NRows; ++k)
        {
            if (_dupRows[k].Size > 1 && !(lp.RowVector(_dupRows[k].Index(0)).Size == 1))
            {
                idxLastDupRows = k;

                if (idxFirstDupRows < 0)
                    idxFirstDupRows = k;

                for (int l = 1; l < _dupRows[k].Size; ++l)
                {
                    int i = _dupRows[k].Index(l);
                    permTmp[i] = -1;
                }
            }
        }

        {
            int kTmp, jTmp;

            for (kTmp = jTmp = 0; kTmp < nRowsOldTmp; ++kTmp)
            {
                if (permTmp[kTmp] >= 0)
                    permTmp[kTmp] = jTmp++;
            }
        }

        // store rhs and lhs changes for combined update
        bool doChangeRanges = false;
        var newLhsVec = new VectorBase<R>(lp.Lhs());
        var newRhsVec = new VectorBase<R>(lp.Rhs());

        for (int k = 0; k < lp.NRows; ++k)
        {
            if (_dupRows[k].Size > 1 && !(lp.RowVector(_dupRows[k].Index(0)).Size == 1))
            {
                _stat[(int)SimpleStep.DuplicateRow] += _dupRows[k].Size - 1;

                // index of one non-column singleton row in dupRows[k]
                int rowIdx = -1;
                int maxLhsIdx = -1;
                int minRhsIdx = -1;
                R maxLhs = Num<R>.MinusInfinity;
                R minRhs = Num<R>.Infinity;

                var isLhsEqualRhs = new DataArray<bool>(_dupRows[k].Size);

                // determine strictest bounds on constraint
                for (int l = 0; l < _dupRows[k].Size; ++l)
                {
                    int i = _dupRows[k].Index(l);
                    isLhsEqualRhs[l] = (lp.Lhs(i) == lp.Rhs(i));

                    if (rowIdx == -1)
                    {
                        rowIdx = i;
                        maxLhs = lp.Lhs(rowIdx);
                        minRhs = lp.Rhs(rowIdx);
                    }
                    else
                    {
                        R scaledLhs, scaledRhs;
                        R factor = scale[rowIdx] / scale[i];

                        if (factor > R.Zero)
                        {
                            scaledLhs = (lp.Lhs(i) <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : lp.Lhs(i) * factor;
                            scaledRhs = (lp.Rhs(i) >= Num<R>.Infinity) ? Num<R>.Infinity : lp.Rhs(i) * factor;
                        }
                        else
                        {
                            scaledLhs = (lp.Rhs(i) >= Num<R>.Infinity) ? Num<R>.MinusInfinity : lp.Rhs(i) * factor;
                            scaledRhs = (lp.Lhs(i) <= Num<R>.MinusInfinity) ? Num<R>.Infinity : lp.Lhs(i) * factor;
                        }

                        if (scaledLhs > maxLhs)
                        {
                            maxLhs = scaledLhs;
                            maxLhsIdx = i;
                        }

                        if (scaledRhs < minRhs)
                        {
                            minRhs = scaledRhs;
                            minRhsIdx = i;
                        }

                        remRow[i] = true;
                    }
                }

                if (rowIdx != -1)
                {
                    R newLhs = (maxLhs > lp.Lhs(rowIdx)) ? maxLhs : lp.Lhs(rowIdx);
                    R newRhs = (minRhs < lp.Rhs(rowIdx)) ? minRhs : lp.Rhs(rowIdx);

                    if (k == idxLastDupRows)
                    {
                        var daPerm = new DataArray<int>(nRowsOldTmp);

                        for (int j = 0; j < nRowsOldTmp; ++j)
                            daPerm[j] = permTmp[j];

                        _hist.Add(new DuplicateRowsPS(lp, rowIdx, maxLhsIdx, minRhsIdx, _dupRows[k], scale, daPerm,
                            isLhsEqualRhs, true, Spx.EQrel(newLhs, newRhs, eps), _tolerances, k == idxFirstDupRows));
                    }
                    else
                    {
                        var daPermEmpty = new DataArray<int>(0);
                        _hist.Add(new DuplicateRowsPS(lp, rowIdx, maxLhsIdx, minRhsIdx, _dupRows[k], scale, daPermEmpty,
                            isLhsEqualRhs, false, Spx.EQrel(newLhs, newRhs, eps), _tolerances, k == idxFirstDupRows));
                    }

                    if (maxLhs > lp.Lhs(rowIdx) || minRhs < lp.Rhs(rowIdx))
                    {
                        // modify lhs and rhs of constraint rowIdx
                        doChangeRanges = true;

                        if (Spx.LTrel(newRhs, newLhs, feastol))
                            return SimplifierResult.Infeasible;

                        // if we accept the infeasibility we should clean up the values to avoid problems later
                        if (newRhs < newLhs)
                            newRhs = newLhs;

                        newLhsVec[rowIdx] = newLhs;
                        newRhsVec[rowIdx] = newRhs;
                    }
                }
            }
        }

        // change ranges for all modified constraints by one single call (more efficient)
        if (doChangeRanges)
            lp.ChangeRange(newLhsVec, newRhsVec);

        // remove all rows by one single method call (more efficient)
        int nRowsOld = lp.NRows;
        var perm = new int[nRowsOld];

        for (int i = 0; i < nRowsOld; ++i)
        {
            if (remRow[i])
            {
                perm[i] = -1;
                ++remRows;
                remNzos += lp.RowVector(i).Size;
            }
            else
                perm[i] = 0;
        }

        lp.RemoveRows(perm);

        for (int i = 0; i < nRowsOld; ++i)
        {
            // assert that the pre-computed permutation was correct
            Debug.Assert(perm[i] == permTmp[i]);

            // update the global index mapping
            if (perm[i] >= 0)
                _rIdx[perm[i]] = _rIdx[i];
        }

        if (remRows + remNzos > 0)
        {
            _remRows += remRows;
            _remNzos += remNzos;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (duplicate rows) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remNzos).Write(" non-zeros").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remRows) > _minReduction * R.CreateTruncating(oldRows))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>removes duplicate columns</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult DuplicateCols(SPxLPBase<R> lp, ref bool again)
    {
        // This method simplifies the LP by removing duplicate columns
        // Duplicates are detected using the algorithm of Bixby and Wagner [1987]

        int remCols = 0;
        int remNzos = 0;

        // remove empty rows and columns
        SimplifierResult ret = RemoveEmpty(lp);

        if (ret != SimplifierResult.Okay)
            return ret;

        if (lp.NCols < 2)
            return SimplifierResult.Okay;

        var pClass = new DataArray<int>(lp.NCols);    // class of parallel columns
        var classSize = new DataArray<int>(lp.NCols); // size of each class
        var scale = new DataArray<R>(lp.NCols);       // scaling factor for each column
        var idxSet = new IdxSet(lp.NCols, new int[lp.NCols]); // set of feasible indices for new pClass

        // init
        pClass[0] = 0;
        scale[0] = R.Zero;
        classSize[0] = lp.NCols;

        for (int j = 1; j < lp.NCols; ++j)
        {
            pClass[j] = 0;
            scale[j] = R.Zero;
            classSize[j] = 0;
            idxSet.AddIdx(j);
        }

        R oldVal = R.Zero;
        R eps = Num<R>.From(_tolerances!.Epsilon);
        R epsZero = EpsZero();
        R feastol = Feastol();

        // main loop
        for (int i = 0; i < lp.NRows; ++i)
        {
            SVectorBase<R> row = lp.RowVector(i);

            for (int k = 0; k < row.Size; ++k)
            {
                R aij = row.Value(k);
                int j = row.Index(k);

                if (scale[j] == R.Zero)
                    scale[j] = aij;

                _classSetCols[pClass[j]].Add(j, aij / scale[j]);

                if (--classSize[pClass[j]] == 0)
                    idxSet.AddIdx(pClass[j]);
            }

            // update each parallel class with non-zero row entry
            for (int m = 0; m < row.Size; ++m)
            {
                int k = pClass[row.Index(m)];

                if (_classSetCols[k].Size > 0)
                {
                    // sort classSet[k] w.r.t. scaled row values
                    var compare = new ElementCompare(eps);

                    if (_classSetCols[k].Size > 1)
                        Sorter.QuickSort(_classSetCols[k].Elements, _classSetCols[k].Size, compare);

                    // use new index first
                    int classIdx = idxSet.Index(0);
                    idxSet.Remove(0);

                    for (int l = 0; l < _classSetCols[k].Size; ++l)
                    {
                        if (l != 0 && Spx.NErel(_classSetCols[k].Value(l), oldVal, epsZero))
                        {
                            // start new parallel class
                            classIdx = idxSet.Index(0);
                            idxSet.Remove(0);
                        }

                        pClass[_classSetCols[k].Index(l)] = classIdx;
                        ++classSize[classIdx];

                        oldVal = _classSetCols[k].Value(l);
                    }

                    _classSetCols[k].Clear();
                }
            }
        }

        var remCol = new DataArray<bool>(lp.NCols);
        var fixAndRemCol = new DataArray<bool>(lp.NCols);

        for (int k = 0; k < lp.NCols; ++k)
            _dupCols[k].Clear();

        for (int k = 0; k < lp.NCols; ++k)
        {
            remCol[k] = false;
            fixAndRemCol[k] = false;
            // note: SVectorBase::add() skips zero values, so this adds nothing (as in C++)
            _dupCols[pClass[k]].Add(k, R.Zero);
        }

        bool hasDuplicateCol = false;
        var permEmpty = new DataArray<int>(0);

        for (int k = 0; k < lp.NCols; ++k)
        {
            if (_dupCols[k].Size > 1 && !(lp.ColVector(_dupCols[k].Index(0)).Size == 1))
            {
                if (!hasDuplicateCol)
                {
                    _hist.Add(new DuplicateColsPS(lp, 0, 0, R.One, permEmpty, _tolerances, true));
                    hasDuplicateCol = true;
                }

                for (int l = 0; l < _dupCols[k].Size; ++l)
                {
                    for (int m = 0; m < _dupCols[k].Size; ++m)
                    {
                        int j1 = _dupCols[k].Index(l);
                        int j2 = _dupCols[k].Index(m);

                        if (l != m && !remCol[j1] && !remCol[j2])
                        {
                            R cj1 = lp.MaxObj(j1);
                            R cj2 = lp.MaxObj(j2);

                            // A.j1 = factor * A.j2
                            R factor = scale[j1] / scale[j2];
                            R objDif = cj1 - cj2 * scale[j1] / scale[j2];

                            if (Spx.IsZero(objDif, epsZero))
                            {
                                // case 1: objectives also duplicate

                                // if 0 is not within the column bounds, we are not able to postsolve if the
                                // aggregated column has status ZERO, hence we skip this case
                                if (Spx.LErel(lp.Lower(j1), R.Zero, eps)
                                    && Spx.GErel(lp.Upper(j1), R.Zero, eps)
                                    && Spx.LErel(lp.Lower(j2), R.Zero, eps)
                                    && Spx.GErel(lp.Upper(j2), R.Zero, eps))
                                {
                                    // variable substitution xj2' := xj2 + factor * xj1 <=> xj2 = -factor * xj1 + xj2'
                                    _hist.Add(new DuplicateColsPS(lp, j1, j2, factor, permEmpty, _tolerances));

                                    // update bounds of remaining column j2 (new column j2')
                                    if (factor > R.Zero)
                                    {
                                        if (lp.Lower(j2) <= Num<R>.MinusInfinity || lp.Lower(j1) <= Num<R>.MinusInfinity)
                                            lp.ChangeLower(j2, Num<R>.MinusInfinity);
                                        else
                                            lp.ChangeLower(j2, lp.Lower(j2) + factor * lp.Lower(j1));

                                        if (lp.Upper(j2) >= Num<R>.Infinity || lp.Upper(j1) >= Num<R>.Infinity)
                                            lp.ChangeUpper(j2, Num<R>.Infinity);
                                        else
                                            lp.ChangeUpper(j2, lp.Upper(j2) + factor * lp.Upper(j1));
                                    }
                                    else if (factor < R.Zero)
                                    {
                                        if (lp.Lower(j2) <= Num<R>.MinusInfinity || lp.Upper(j1) >= Num<R>.Infinity)
                                            lp.ChangeLower(j2, Num<R>.MinusInfinity);
                                        else
                                            lp.ChangeLower(j2, lp.Lower(j2) + factor * lp.Upper(j1));

                                        if (lp.Upper(j2) >= Num<R>.Infinity || lp.Lower(j1) <= Num<R>.MinusInfinity)
                                            lp.ChangeUpper(j2, Num<R>.Infinity);
                                        else
                                            lp.ChangeUpper(j2, lp.Upper(j2) + factor * lp.Lower(j1));
                                    }

                                    remCol[j1] = true;

                                    ++_stat[(int)SimpleStep.SubDuplicateCol];
                                }
                            }
                            else
                            {
                                // case 2: objectives not duplicate
                                // considered for maximization sense
                                if (lp.Lower(j2) <= Num<R>.MinusInfinity)
                                {
                                    if (factor > R.Zero && objDif > R.Zero)
                                    {
                                        if (lp.Upper(j1) >= Num<R>.Infinity)
                                            return SimplifierResult.Unbounded;

                                        // fix j1 at upper bound
                                        _hist.Add(new FixBoundsPS(lp, j1, lp.Upper(j1), _tolerances));
                                        lp.ChangeLower(j1, lp.Upper(j1));
                                    }
                                    else if (factor < R.Zero && objDif < R.Zero)
                                    {
                                        if (lp.Lower(j1) <= Num<R>.MinusInfinity)
                                            return SimplifierResult.Unbounded;

                                        // fix j1 at lower bound
                                        _hist.Add(new FixBoundsPS(lp, j1, lp.Lower(j1), _tolerances));
                                        lp.ChangeUpper(j1, lp.Lower(j1));
                                    }
                                }
                                else if (lp.Upper(j2) >= Num<R>.Infinity)
                                {
                                    // fix j1 at upper bound
                                    if (factor < R.Zero && objDif > R.Zero)
                                    {
                                        if (lp.Upper(j1) >= Num<R>.Infinity)
                                            return SimplifierResult.Unbounded;

                                        _hist.Add(new FixBoundsPS(lp, j1, lp.Upper(j1), _tolerances));
                                        lp.ChangeLower(j1, lp.Upper(j1));
                                    }
                                    // fix j1 at lower bound
                                    else if (factor > R.Zero && objDif < R.Zero)
                                    {
                                        if (lp.Lower(j1) <= Num<R>.MinusInfinity)
                                            return SimplifierResult.Unbounded;

                                        _hist.Add(new FixBoundsPS(lp, j1, lp.Lower(j1), _tolerances));
                                        lp.ChangeUpper(j1, lp.Lower(j1));
                                    }
                                }

                                if (Spx.EQrel(lp.Lower(j1), lp.Upper(j1), feastol))
                                {
                                    remCol[j1] = true;
                                    fixAndRemCol[j1] = true;

                                    ++_stat[(int)SimpleStep.FixDuplicateCol];
                                }
                            }
                        }
                    }
                }
            }
        }

        for (int j = 0; j < lp.NCols; ++j)
        {
            if (fixAndRemCol[j])
            {
                Debug.Assert(remCol[j]);

                // correctIdx == false, because the index mapping will be handled by the postsolving in DuplicateColsPS
                FixColumn(lp, j, false);
            }
        }

        // remove all columns by one single method call (more efficient)
        int nColsOld = lp.NCols;
        var perm = new int[nColsOld];

        for (int j = 0; j < nColsOld; ++j)
        {
            if (remCol[j])
            {
                perm[j] = -1;
                ++remCols;
                remNzos += lp.ColVector(j).Size;
            }
            else
                perm[j] = 0;
        }

        lp.RemoveCols(perm);

        for (int j = 0; j < nColsOld; ++j)
        {
            if (perm[j] >= 0)
                _cIdx[perm[j]] = _cIdx[j];
        }

        var daPerm = new DataArray<int>(nColsOld);

        for (int j = 0; j < nColsOld; ++j)
            daPerm[j] = perm[j];

        if (hasDuplicateCol)
            _hist.Add(new DuplicateColsPS(lp, 0, 0, R.One, daPerm, _tolerances, false, true));

        Debug.Assert(remCols > 0 || remNzos == 0);

        if (remCols > 0)
        {
            _remCols += remCols;
            _remNzos += remNzos;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (duplicate columns) removed ")
                    .Write(remCols).Write(" cols, ")
                    .Write(remNzos).Write(" non-zeros").Endl();
                spxout.End(old);
            }

            if (R.CreateTruncating(remCols) > _minReduction * R.CreateTruncating(nColsOld))
                again = true;
        }

        return SimplifierResult.Okay;
    }

    /// <summary>handles the fixing of a variable. correctIdx is true iff the index mapping has to be updated.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void FixColumn(SPxLPBase<R> lp, int j, bool correctIdx = true)
    {
        Debug.Assert(Spx.EQrel(lp.Lower(j), lp.Upper(j), Feastol()));

        R lo = lp.Lower(j);
        R up = lp.Upper(j);
        SVectorBase<R> col = lp.ColVector(j);
        R mid = lo;
        R eps = Num<R>.From(_tolerances!.Epsilon);
        R epsZero = EpsZero();

        // use the center value between slightly different bounds to improve numerics
        if (Spx.NE(lo, up, eps))
            mid = (up + lo) / Num<R>.From(2.0);

        Debug.Assert(lo < Num<R>.Infinity && lo > Num<R>.MinusInfinity);
        Debug.Assert(up < Num<R>.Infinity && up > Num<R>.MinusInfinity);

        if (Spx.IsNotZero(lo, epsZero))
        {
            for (int k = 0; k < col.Size; ++k)
            {
                int i = col.Index(k);

                if (lp.Rhs(i) < Num<R>.Infinity)
                {
                    R y = mid * col.Value(k);
                    R scale = Spx.MaxAbs(lp.Rhs(i), y);

                    if (scale < R.One)
                        scale = R.One;

                    R rhs = (lp.Rhs(i) / scale) - (y / scale);

                    if (Spx.IsZero(rhs, epsZero))
                        rhs = R.Zero;
                    else
                        rhs *= scale;

                    lp.ChangeRhs(i, rhs);
                }

                if (lp.Lhs(i) > Num<R>.MinusInfinity)
                {
                    R y = mid * col.Value(k);
                    R scale = Spx.MaxAbs(lp.Lhs(i), y);

                    if (scale < R.One)
                        scale = R.One;

                    R lhs = (lp.Lhs(i) / scale) - (y / scale);

                    if (Spx.IsZero(lhs, epsZero))
                        lhs = R.Zero;
                    else
                        lhs *= scale;

                    lp.ChangeLhs(i, lhs);
                }

                Debug.Assert(lp.Lhs(i) <= lp.Rhs(i) + Feastol());
            }
        }

        _hist.Add(new FixVariablePS(lp, this, j, lp.Lower(j), _tolerances, correctIdx));
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PrintLpStatistics(SPxLPBase<R> lp, string prefix)
    {
        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
        {
            int numRangedRows = 0;
            int numBoxedCols = 0;
            int numEqualities = 0;
            R eps = Num<R>.From(_tolerances!.Epsilon);

            for (int i = 0; i < lp.NRows; ++i)
            {
                if (lp.Lhs(i) > Num<R>.MinusInfinity && lp.Rhs(i) < Num<R>.Infinity)
                {
                    if (Spx.EQ(lp.Lhs(i), lp.Rhs(i), eps))
                        ++numEqualities;
                    else
                        ++numRangedRows;
                }
            }

            for (int j = 0; j < lp.NCols; ++j)
            {
                if (lp.Lower(j) > Num<R>.MinusInfinity && lp.Upper(j) < Num<R>.Infinity)
                    ++numBoxedCols;
            }

            spxout.Out.Write(prefix)
                .Write(numEqualities).Write(" equations, ")
                .Write(numRangedRows).Write(" ranged rows, ")
                .Write(numBoxedCols).Write(" boxed columns").Endl();
            spxout.End(old);
        }
    }

    /// <summary>simplify SPxLP lp</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override SimplifierResult Simplify(SPxLPBase<R> lp, double remainingTime, bool keepbounds = false,
        uint seed = 0)
    {
        // transfer message handler
        spxout = lp.spxout;
        Debug.Assert(spxout != null);

        _thesense = lp.SpxSense();
        _timeUsed.Reset();
        _timeUsed.Start();

        _objoffset = R.Zero;
        _cutoffbound = Num<R>.MinusInfinity;
        _pseudoobj = Num<R>.MinusInfinity;

        _remRows = 0;
        _remCols = 0;
        _remNzos = 0;
        _chgBnds = 0;
        _chgLRhs = 0;
        _keptBnds = 0;
        _keptLRhs = 0;

        _result = SimplifierResult.Okay;
        bool again = true;
        int nrounds = 0;

        _hist.Clear();
        _postsolved = false;

        PrintLpStatistics(lp, "LP has ");

        _stat.ReSize(17);

        for (int k = 0; k < _stat.Size; ++k)
            _stat[k] = 0;

        _addedcols = 0;
        HandleRowObjectives(lp);

        _prim.ReDim(lp.NCols);
        _slack.ReDim(lp.NRows);
        _dual.ReDim(lp.NRows);
        _redCost.ReDim(lp.NCols);
        _cBasisStat.ReSize(lp.NCols);
        _rBasisStat.ReSize(lp.NRows);
        _cIdx.ReSize(lp.NCols);
        _rIdx.ReSize(lp.NRows);

        ReSizeList(_classSetRows, lp.NRows);
        ReSizeList(_classSetCols, lp.NCols);
        ReSizeList(_dupRows, lp.NRows);
        ReSizeList(_dupCols, lp.NCols);

        _keepbounds = keepbounds;

        for (int i = 0; i < lp.NRows; ++i)
            _rIdx[i] = i;

        for (int j = 0; j < lp.NCols; ++j)
            _cIdx[j] = j;

        // round extreme values (set all values smaller than this->eps to zero and all values bigger than
        // R(infinity)/5 to R(infinity))
        HandleExtremes(lp);

        // main presolving loop
        while (again && _result == SimplifierResult.Okay)
        {
            nrounds++;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var oldr))
            {
                spxout.Out.Write("Round ").Write(nrounds).Write(":").Endl();
                spxout.End(oldr);
            }

            again = false;

            if (_result == SimplifierResult.Okay)
                _result = SimplifyRows(lp, ref again);

            if (_result == SimplifierResult.Okay)
                _result = SimplifyCols(lp, ref again);

            if (again)
                continue;

            if (_result == SimplifierResult.Okay)
                _result = SimplifyDual(lp, ref again);

            if (again)
                continue;

            if (_result == SimplifierResult.Okay)
                _result = DuplicateRows(lp, ref again);

            if (_result == SimplifierResult.Okay)
                _result = DuplicateCols(lp, ref again);

            if (!again)
            {
                TrivialHeuristic(lp);

                PropagatePseudoobj(lp);

                if (_result == SimplifierResult.Okay)
                    _result = Multiaggregation(lp, ref again);
            }
        }

        // preprocessing detected infeasibility or unboundedness
        if (_result != SimplifierResult.Okay)
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old))
            {
                spxout.Out.Write("Simplifier result: ").Write((int)_result).Endl();
                spxout.End(old);
            }

            return _result;
        }

        _remCols -= _addedcols;
        _remNzos -= _addedcols;

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old1))
        {
            spxout.Out.Write("Simplifier removed ")
                .Write(_remRows).Write(" rows, ")
                .Write(_remCols).Write(" columns, ")
                .Write(_remNzos).Write(" nonzeros, ")
                .Write(_chgBnds).Write(" col bounds, ")
                .Write(_chgLRhs).Write(" row bounds").Endl();
            spxout.End(old1);
        }

        if (keepbounds)
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old2))
            {
                spxout.Out.Write("Simplifier kept ")
                    .Write(_keptBnds).Write(" column bounds, ")
                    .Write(_keptLRhs).Write(" row bounds").Endl();
                spxout.End(old2);
            }
        }

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old3))
        {
            spxout.Out.Write("Reduced LP has ")
                .Write(lp.NRows).Write(" rows ")
                .Write(lp.NCols).Write(" columns ")
                .Write(lp.NNzos()).Write(" nonzeros").Endl();
            spxout.End(old3);
        }

        PrintLpStatistics(lp, "Reduced LP has ");

        if (lp.NCols == 0 && lp.NRows == 0)
        {
            spxout?.Msg(SPxOut.Verbosity.Info1, "Simplifier removed all rows and columns\n");
            _result = SimplifierResult.Vanished;
        }

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old4))
        {
            spxout.Out.Write("\nSimplifier performed:\n")
                .Write(_stat[(int)SimpleStep.EmptyRow]).Write(" empty rows\n")
                .Write(_stat[(int)SimpleStep.FreeRow]).Write(" free rows\n")
                .Write(_stat[(int)SimpleStep.SingletonRow]).Write(" singleton rows\n")
                .Write(_stat[(int)SimpleStep.ForceRow]).Write(" forcing rows\n")
                .Write(_stat[(int)SimpleStep.EmptyCol]).Write(" empty columns\n")
                .Write(_stat[(int)SimpleStep.FixCol]).Write(" fixed columns\n")
                .Write(_stat[(int)SimpleStep.FreeZobjCol]).Write(" free columns with zero objective\n")
                .Write(_stat[(int)SimpleStep.ZobjSingletonCol]).Write(" singleton columns with zero objective\n")
                .Write(_stat[(int)SimpleStep.DoubletonRow]).Write(" singleton columns combined with a doubleton equation\n")
                .Write(_stat[(int)SimpleStep.FreeSingletonCol]).Write(" free singleton columns\n")
                .Write(_stat[(int)SimpleStep.DominatedCol]).Write(" dominated columns\n")
                .Write(_stat[(int)SimpleStep.WeaklyDominatedCol]).Write(" weakly dominated columns\n")
                .Write(_stat[(int)SimpleStep.DuplicateRow]).Write(" duplicate rows\n")
                .Write(_stat[(int)SimpleStep.FixDuplicateCol]).Write(" duplicate columns (fixed)\n")
                .Write(_stat[(int)SimpleStep.SubDuplicateCol]).Write(" duplicate columns (substituted)\n")
                .Write(_stat[(int)SimpleStep.Aggregation]).Write(" variable aggregations\n")
                .Write(_stat[(int)SimpleStep.MultiAgg]).Write(" multi aggregations\n")
                .Endl();
            spxout.End(old4);
        }

        _timeUsed.Stop();

        return _result;
    }

    /// <summary>reconstructs an optimal solution for the unsimplified LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void Unsimplify(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
        ReadOnlySpan<VarStatus> rows, ReadOnlySpan<VarStatus> cols, bool isOptimal = true)
    {
        spxout?.Msg(SPxOut.Verbosity.Info1, " --- unsimplifying solution and basis\n");

        Debug.Assert(x.Dim <= _prim.Dim);
        Debug.Assert(y.Dim <= _dual.Dim);
        Debug.Assert(x.Dim == r.Dim);
        Debug.Assert(y.Dim == s.Dim);

        R epsZero = EpsZero();

        // assign values of variables in reduced LP
        // NOTE: for maximization problems, we have to switch signs of dual and reduced cost values,
        // since simplifier assumes minimization problem
        for (int j = 0; j < x.Dim; ++j)
        {
            _prim[j] = Spx.IsZero(x[j], epsZero) ? R.Zero : x[j];
            _redCost[j] = Spx.IsZero(r[j], epsZero) ? R.Zero : (_thesense == SPxSense.Maximize ? -r[j] : r[j]);
            _cBasisStat[j] = cols[j];
        }

        for (int i = 0; i < y.Dim; ++i)
        {
            _dual[i] = Spx.IsZero(y[i], epsZero) ? R.Zero : (_thesense == SPxSense.Maximize ? -y[i] : y[i]);
            _slack[i] = Spx.IsZero(s[i], epsZero) ? R.Zero : s[i];
            _rBasisStat[i] = rows[i];
        }

        // undo preprocessing
        for (int k = _hist.Count - 1; k >= 0; --k)
        {
            try
            {
                _hist[k].Execute(_prim, _dual, _slack, _redCost, _cBasisStat, _rBasisStat, isOptimal);
            }
            catch (SPxException ex)
            {
                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                {
                    spxout.Out.Write("Exception thrown while unsimplifying ").Write(_hist[k].GetName())
                        .Write(":\n").Write(ex.What()).Write("\n");
                    spxout.End(old);
                }

                throw new SPxInternalCodeException("XMAISM00 Exception thrown during unsimply().");
            }

            _hist.RemoveRange(k, _hist.Count - k);
        }

        // for maximization problems, we have to switch signs of nonbasic dual and reduced cost values back
        if (_thesense == SPxSense.Maximize)
        {
            for (int j = 0; j < _redCost.Dim; ++j)
            {
                if (_cBasisStat[j] != VarStatus.Basic)
                    _redCost[j] = -_redCost[j];
            }

            for (int i = 0; i < _dual.Dim; ++i)
            {
                if (_rBasisStat[i] != VarStatus.Basic)
                    _dual[i] = -_dual[i];
            }
        }

        if (_addedcols > 0)
        {
            Debug.Assert(_prim.Dim >= _addedcols);
            _prim.ReDim(_prim.Dim - _addedcols);
            _redCost.ReDim(_redCost.Dim - _addedcols);
            _cBasisStat.ReSize(_cBasisStat.Size - _addedcols);
            _cIdx.ReSize(_cIdx.Size - _addedcols);
        }

#if DEBUG
        int numBasis = 0;

        for (int rs = 0; rs < _rBasisStat.Size; ++rs)
        {
            if (_rBasisStat[rs] == VarStatus.Basic)
                numBasis++;
        }

        for (int cs = 0; cs < _cBasisStat.Size; ++cs)
        {
            if (_cBasisStat[cs] == VarStatus.Basic)
                numBasis++;
        }

        if (numBasis != _rBasisStat.Size)
            throw new SPxInternalCodeException("XMAISM26 Dimension doesn't match after this step.");
#endif

        _hist.Clear();
        _postsolved = true;
    }
}
