// Port of spxmainsm.h/.hpp (SoPlex 9.0.0): the main LP presolver/simplifier.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// LP simplifier for removing uneccessary row/columns. This presolver applies a number of reductions
/// (row/column singletons, forcing rows, dominated columns, aggregations, ...) and records post-solve steps to
/// reconstruct an optimal primal/dual solution and basis of the original LP.
/// </summary>
public sealed partial class SPxMainSM<R> : SPxSimplifier<R> where R : struct, INumber<R>
{
    private enum SimpleStep
    {
        EmptyRow = 0,
        FreeRow = 1,
        SingletonRow = 2,
        ForceRow = 3,
        EmptyCol = 4,
        FixCol = 5,
        FreeZobjCol = 6,
        ZobjSingletonCol = 7,
        DoubletonRow = 8,
        FreeSingletonCol = 9,
        DominatedCol = 10,
        WeaklyDominatedCol = 11,
        DuplicateRow = 12,
        FixDuplicateCol = 13,
        SubDuplicateCol = 14,
        Aggregation = 15,
        MultiAgg = 16,
    }

    /// <summary>unsimplified primal solution VectorBase&lt;R&gt;.</summary>
    private readonly VectorBase<R> _prim;
    /// <summary>unsimplified slack VectorBase&lt;R&gt;.</summary>
    private readonly VectorBase<R> _slack;
    /// <summary>unsimplified dual solution VectorBase&lt;R&gt;.</summary>
    private readonly VectorBase<R> _dual;
    /// <summary>unsimplified reduced cost VectorBase&lt;R&gt;.</summary>
    private readonly VectorBase<R> _redCost;
    /// <summary>basis status of columns.</summary>
    private readonly DataArray<VarStatus> _cBasisStat;
    /// <summary>basis status of rows.</summary>
    private readonly DataArray<VarStatus> _rBasisStat;
    /// <summary>column index VectorBase&lt;R&gt; in original LP.</summary>
    private readonly DataArray<int> _cIdx;
    /// <summary>row index VectorBase&lt;R&gt; in original LP.</summary>
    private readonly DataArray<int> _rIdx;
    /// <summary>VectorBase&lt;R&gt; of presolve history.</summary>
    private readonly List<PostStep> _hist;
    /// <summary>stores parallel classes with non-zero colum entry</summary>
    private readonly List<DSVectorBase<R>> _classSetRows;
    /// <summary>stores parallel classes with non-zero row entry</summary>
    private readonly List<DSVectorBase<R>> _classSetCols;
    /// <summary>arrange duplicate rows using bucket sort w.r.t. their pClass values</summary>
    private readonly List<DSVectorBase<R>> _dupRows;
    /// <summary>arrange duplicate columns w.r.t. their pClass values</summary>
    private readonly List<DSVectorBase<R>> _dupCols;
    /// <summary>status of postsolving.</summary>
    private bool _postsolved;
    /// <summary>preprocessing history.</summary>
    private readonly DataArray<int> _stat;
    /// <summary>optimization sense.</summary>
    private SPxSense _thesense;
    /// <summary>keep some bounds (for boundflipping)</summary>
    private bool _keepbounds;
    /// <summary>columns added by handleRowObjectives()</summary>
    private int _addedcols;
    /// <summary>result of the simplification.</summary>
    private SimplifierResult _result;
    /// <summary>the cutoff bound that is found by heuristics</summary>
    private R _cutoffbound;
    /// <summary>the pseudo objective function value</summary>
    private R _pseudoobj;

    public SPxMainSM(Timer.TimerType ttype = Timer.TimerType.UserTime) : base("MainSM", ttype)
    {
        _prim = new VectorBase<R>();
        _slack = new VectorBase<R>();
        _dual = new VectorBase<R>();
        _redCost = new VectorBase<R>();
        _cBasisStat = new DataArray<VarStatus>();
        _rBasisStat = new DataArray<VarStatus>();
        _cIdx = new DataArray<int>();
        _rIdx = new DataArray<int>();
        _hist = [];
        _classSetRows = [];
        _classSetCols = [];
        _dupRows = [];
        _dupCols = [];
        _postsolved = false;
        _stat = new DataArray<int>(16);
        _thesense = SPxSense.Maximize;
        _keepbounds = false;
        _addedcols = 0;
        _result = SimplifierResult.Okay;
        _cutoffbound = Num<R>.MinusInfinity;
        _pseudoobj = Num<R>.MinusInfinity;
    }

    public SPxMainSM(SPxMainSM<R> old) : base(old)
    {
        _prim = new VectorBase<R>(old._prim);
        _slack = new VectorBase<R>(old._slack);
        _dual = new VectorBase<R>(old._dual);
        _redCost = new VectorBase<R>(old._redCost);
        _cBasisStat = new DataArray<VarStatus>(old._cBasisStat);
        _rBasisStat = new DataArray<VarStatus>(old._rBasisStat);
        _cIdx = new DataArray<int>(old._cIdx);
        _rIdx = new DataArray<int>(old._rIdx);
        // post steps are immutable, so they can be shared
        _hist = new List<PostStep>(old._hist);
        _classSetRows = [];
        _classSetCols = [];
        _dupRows = [];
        _dupCols = [];
        _postsolved = old._postsolved;
        _stat = new DataArray<int>(old._stat);
        _thesense = old._thesense;
        _keepbounds = old._keepbounds;
        _addedcols = old._addedcols;
        _result = old._result;
        _cutoffbound = old._cutoffbound;
        _pseudoobj = old._pseudoobj;
    }

    public override SPxSimplifier<R> Clone() => new SPxMainSM<R>(this);

    private R EpsZero() => Num<R>.From(_tolerances!.Epsilon);

    private R Feastol() => Num<R>.From(_tolerances!.FloatingPointFeastol);

    private R Opttol() => Num<R>.From(_tolerances!.FloatingPointOpttol);

    private static readonly R TinyCoef = R.One / Num<R>.Infinity;

    /// <summary>C++ Array&lt;DSVectorBase&gt;::reSize (std::vector resize semantics).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void ReSizeList(List<DSVectorBase<R>> list, int n)
    {
        if (n < list.Count)
            list.RemoveRange(n, list.Count - n);
        else
        {
            while (list.Count < n)
                list.Add(new DSVectorBase<R>());
        }
    }

    /// <summary>removes a row in the LP.</summary>
    private void RemoveRow(SPxLPBase<R> lp, int i)
    {
        _rIdx[i] = _rIdx[lp.NRows - 1];
        lp.RemoveRow(i);
    }

    /// <summary>removes a column in the LP.</summary>
    private void RemoveCol(SPxLPBase<R> lp, int j)
    {
        _cIdx[j] = _cIdx[lp.NCols - 1];
        lp.RemoveCol(j);
    }

    /// <summary>returns for a given row index of the (reduced) LP the corresponding row index in the unsimplified LP.</summary>
    private int RIdx(int i) => _rIdx[i];

    /// <summary>returns for a given column index of the (reduced) LP the corresponding column index in the unsimplified LP.</summary>
    private int CIdx(int j) => _cIdx[j];

    public override SimplifierResult Result() => _result;

    public override bool IsUnsimplified() => _postsolved;

    public override VectorBase<R> UnsimplifiedPrimal()
    {
        Debug.Assert(_postsolved);
        return _prim;
    }

    public override VectorBase<R> UnsimplifiedDual()
    {
        Debug.Assert(_postsolved);
        return _dual;
    }

    public override VectorBase<R> UnsimplifiedSlacks()
    {
        Debug.Assert(_postsolved);
        return _slack;
    }

    public override VectorBase<R> UnsimplifiedRedCost()
    {
        Debug.Assert(_postsolved);
        return _redCost;
    }

    public override VarStatus GetBasisRowStatus(int i)
    {
        Debug.Assert(_postsolved);
        return _rBasisStat[i];
    }

    public override VarStatus GetBasisColStatus(int j)
    {
        Debug.Assert(_postsolved);
        return _cBasisStat[j];
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void GetBasis(Span<VarStatus> rows, Span<VarStatus> cols, int rowsSize = -1, int colsSize = -1)
    {
        Debug.Assert(_postsolved);
        Debug.Assert(rowsSize < 0 || rowsSize >= _rBasisStat.Size);
        Debug.Assert(colsSize < 0 || colsSize >= _cBasisStat.Size);

        for (int i = 0; i < _rBasisStat.Size; ++i)
            rows[i] = _rBasisStat[i];

        for (int j = 0; j < _cBasisStat.Size; ++j)
            cols[j] = _cBasisStat[j];
    }

    /// <summary>comparator for class SVectorBase&lt;R&gt;::Element: compare nonzeros according to value</summary>
    private readonly struct ElementCompare(R epsiloncompare) : ISpxComparator<Nonzero<R>>
    {
        public int Compare(Nonzero<R> e1, Nonzero<R> e2)
        {
            if (Spx.LT(e1.Val, e2.Val, epsiloncompare))
                return -1;

            if (Spx.GT(e1.Val, e2.Val, epsiloncompare))
                return 1;

            return 0;
        }
    }

    /// <summary>comparator for class SVectorBase&lt;R&gt;::Element: compare nonzeros according to index</summary>
    private readonly struct IdxCompare : ISpxComparator<Nonzero<R>>
    {
        public int Compare(Nonzero<R> e1, Nonzero<R> e2)
        {
            if (e1.Idx < e2.Idx)
                return -1;

            if (e1.Idx > e2.Idx)
                return 1;

            return 0;
        }
    }

    /// <summary>handles extreme values by setting them to zero or R(infinity).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void HandleRowObjectives(SPxLPBase<R> lp)
    {
        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            if (lp.MaxRowObj(i) != R.Zero)
            {
                _hist.Add(new RowObjPS(lp, i, lp.NCols, _tolerances));
                lp.AddCol(lp.RowObj(i), -lp.Rhs(i), new UnitVectorBase<R>(i), -lp.Lhs(i));
                lp.ChangeRange(i, R.Zero, R.Zero);
                lp.ChangeRowObj(i, R.Zero);
                _addedcols++;
            }
        }
    }

    /// <summary>handles extreme values by setting them to zero or R(infinity).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void HandleExtremes(SPxLPBase<R> lp)
    {
        // This method handles extreme value of the given LP by
        //
        // 1. setting numbers of very small absolute values to zero and
        // 2. setting numbers of very large absolute values to R(-infinity) or +R(infinity), respectively.

        R maxVal = Num<R>.Infinity / Num<R>.From(5.0);
        R tol = Feastol() * Num<R>.From(1e-2);
        R epsZero = EpsZero();
        tol = (tol < epsZero) ? epsZero : tol;
        int remRows = 0;
        int remNzos = 0;
        int chgBnds = 0;
        int chgLRhs = 0;
        int objCnt = 0;

        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            // lhs
            R lhs = lp.Lhs(i);

            if (lhs != R.Zero && Spx.IsZero(lhs, epsZero))
            {
                lp.ChangeLhs(i, R.Zero);
                ++chgLRhs;
            }
            else if (lhs > Num<R>.MinusInfinity && lhs < -maxVal)
            {
                lp.ChangeLhs(i, Num<R>.MinusInfinity);
                ++chgLRhs;
            }
            else if (lhs < Num<R>.Infinity && lhs > maxVal)
            {
                lp.ChangeLhs(i, Num<R>.Infinity);
                ++chgLRhs;
            }

            // rhs
            R rhs = lp.Rhs(i);

            if (rhs != R.Zero && Spx.IsZero(rhs, epsZero))
            {
                lp.ChangeRhs(i, R.Zero);
                ++chgLRhs;
            }
            else if (rhs > Num<R>.MinusInfinity && rhs < -maxVal)
            {
                lp.ChangeRhs(i, Num<R>.MinusInfinity);
                ++chgLRhs;
            }
            else if (rhs < Num<R>.Infinity && rhs > maxVal)
            {
                lp.ChangeRhs(i, Num<R>.Infinity);
                ++chgLRhs;
            }

            if (lp.Lhs(i) <= Num<R>.MinusInfinity && lp.Rhs(i) >= Num<R>.Infinity)
            {
                _hist.Add(new FreeConstraintPS(lp, i, _tolerances));

                RemoveRow(lp, i);
                ++remRows;

                ++_stat[(int)SimpleStep.FreeRow];
            }
        }

        for (int j = 0; j < lp.NCols; ++j)
        {
            // lower bound
            R lo = lp.Lower(j);

            if (lo != R.Zero && Spx.IsZero(lo, epsZero))
            {
                lp.ChangeLower(j, R.Zero);
                ++chgBnds;
            }
            else if (lo > Num<R>.MinusInfinity && lo < -maxVal)
            {
                lp.ChangeLower(j, Num<R>.MinusInfinity);
                ++chgBnds;
            }
            else if (lo < Num<R>.Infinity && lo > maxVal)
            {
                lp.ChangeLower(j, Num<R>.Infinity);
                ++chgBnds;
            }

            // upper bound
            R up = lp.Upper(j);

            if (up != R.Zero && Spx.IsZero(up, epsZero))
            {
                lp.ChangeUpper(j, R.Zero);
                ++chgBnds;
            }
            else if (up > Num<R>.MinusInfinity && up < -maxVal)
            {
                lp.ChangeUpper(j, Num<R>.MinusInfinity);
                ++chgBnds;
            }
            else if (up < Num<R>.Infinity && up > maxVal)
            {
                lp.ChangeUpper(j, Num<R>.Infinity);
                ++chgBnds;
            }

            lo = R.Abs(lo);
            up = R.Abs(up);

            R absBnd = (lo > up) ? lo : up;

            if (absBnd < R.One)
                absBnd = R.One;

            // non-zeros
            SVectorBase<R> col = lp.ColVector(j);
            int i = 0;

            while (i < col.Size)
            {
                R aij = R.Abs(col.Value(i));

                if (Spx.IsZero(aij * absBnd, tol))
                {
                    SVectorBase<R> row = lp.RowVector(col.Index(i));
                    int rowJ = row.Pos(j);

                    // this changes col.size()
                    if (rowJ >= 0)
                        row.Remove(rowJ);

                    col.Remove(i);

                    ++remNzos;
                }
                else
                {
                    if (aij > maxVal)
                    {
                        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                        {
                            spxout.Out.Write("WMAISM05 Warning! Big matrix coefficient ").Write(aij).Endl();
                            spxout.End(old);
                        }
                    }
                    else if (Spx.IsZero(aij, tol))
                    {
                        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                        {
                            spxout.Out.Write("WMAISM06 Warning! Tiny matrix coefficient ").Write(aij).Endl();
                            spxout.End(old);
                        }
                    }

                    ++i;
                }
            }

            // objective
            R obj = lp.Obj(j);

            if (obj != R.Zero && Spx.IsZero(obj, epsZero))
            {
                lp.ChangeObj(j, R.Zero);
                ++objCnt;
            }
            else if (obj > Num<R>.MinusInfinity && obj < -maxVal)
            {
                lp.ChangeObj(j, Num<R>.MinusInfinity);
                ++objCnt;
            }
            else if (obj < Num<R>.Infinity && obj > maxVal)
            {
                lp.ChangeObj(j, Num<R>.Infinity);
                ++objCnt;
            }
        }

        if (remRows + remNzos + chgLRhs + chgBnds + objCnt > 0)
        {
            _remRows += remRows;
            _remNzos += remNzos;
            _chgLRhs += chgLRhs;
            _chgBnds += chgBnds;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (extremes) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remNzos).Write(" non-zeros, ")
                    .Write(chgBnds).Write(" col bounds, ")
                    .Write(chgLRhs).Write(" row bounds, ")
                    .Write(objCnt).Write(" objective coefficients").Endl();
                spxout.End(old);
            }
        }

        Debug.Assert(lp.IsConsistent());
    }

    /// <summary>computes the minimum and maximum residual activity for a given row and column.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeMinMaxResidualActivity(SPxLPBase<R> lp, int rowNumber, int colNumber, out R minAct, out R maxAct)
    {
        SVectorBase<R> row = lp.RowVector(rowNumber);
        bool minNegInfinite = false;
        bool maxInfinite = false;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        minAct = R.Zero; // this is the minimum value that the aggregation can attain
        maxAct = R.Zero; // this is the maximum value that the aggregation can attain

        for (int l = 0; l < row.Size; ++l)
        {
            if (colNumber < 0 || row.Index(l) != colNumber)
            {
                // computing the minimum activity of the aggregated variables
                if (Spx.GT(row.Value(l), R.Zero, eps))
                {
                    if (lp.Lower(row.Index(l)) <= Num<R>.MinusInfinity)
                        minNegInfinite = true;
                    else
                        minAct += row.Value(l) * lp.Lower(row.Index(l));
                }
                else if (Spx.LT(row.Value(l), R.Zero, eps))
                {
                    if (lp.Upper(row.Index(l)) >= Num<R>.Infinity)
                        minNegInfinite = true;
                    else
                        minAct += row.Value(l) * lp.Upper(row.Index(l));
                }

                // computing the maximum activity of the aggregated variables
                if (Spx.GT(row.Value(l), R.Zero, eps))
                {
                    if (lp.Upper(row.Index(l)) >= Num<R>.Infinity)
                        maxInfinite = true;
                    else
                        maxAct += row.Value(l) * lp.Upper(row.Index(l));
                }
                else if (Spx.LT(row.Value(l), R.Zero, eps))
                {
                    if (lp.Lower(row.Index(l)) <= Num<R>.MinusInfinity)
                        maxInfinite = true;
                    else
                        maxAct += row.Value(l) * lp.Lower(row.Index(l));
                }
            }
        }

        // if an infinite value exists for the minimum activity, then that it taken
        if (minNegInfinite)
            minAct = Num<R>.MinusInfinity;

        // if an -infinite value exists for the maximum activity, then that value is taken
        if (maxInfinite)
            maxAct = Num<R>.Infinity;
    }

    /// <summary>calculate min/max value for the multi aggregated variables</summary>
    private void ComputeMinMaxValues(SPxLPBase<R> lp, R side, R val, R minRes, R maxRes, out R minVal, out R maxVal)
    {
        R eps = Num<R>.From(_tolerances!.Epsilon);
        minVal = R.Zero;
        maxVal = R.Zero;

        if (Spx.LT(val, R.Zero, eps))
        {
            if (minRes <= Num<R>.MinusInfinity)
                minVal = Num<R>.MinusInfinity;
            else
                minVal = (side - minRes) / val;

            if (maxRes >= Num<R>.Infinity)
                maxVal = Num<R>.Infinity;
            else
                maxVal = (side - maxRes) / val;
        }
        else if (Spx.GT(val, R.Zero, eps))
        {
            if (maxRes >= Num<R>.Infinity)
                minVal = Num<R>.MinusInfinity;
            else
                minVal = (side - maxRes) / val;

            if (minRes <= Num<R>.MinusInfinity)
                maxVal = Num<R>.Infinity;
            else
                maxVal = (side - minRes) / val;
        }
    }

    /// <summary>tries to find good lower bound solutions by applying some trivial heuristics</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void TrivialHeuristic(SPxLPBase<R> lp)
    {
        var zerosol = new VectorBase<R>(lp.NCols);  // the zero solution VectorBase<R>
        var lowersol = new VectorBase<R>(lp.NCols); // the lower bound solution VectorBase<R>
        var uppersol = new VectorBase<R>(lp.NCols); // the upper bound solution VectorBase<R>
        var locksol = new VectorBase<R>(lp.NCols);  // the locks solution VectorBase<R>

        var upLocks = new VectorBase<R>(lp.NCols);
        var downLocks = new VectorBase<R>(lp.NCols);

        R zeroObj = _objoffset;
        R lowerObj = _objoffset;
        R upperObj = _objoffset;
        R lockObj = _objoffset;

        bool zerovalid = true;

        R eps = Num<R>.From(_tolerances!.Epsilon);
        R feastol = Feastol();
        R largeValue = Num<R>.Infinity;

        if (Spx.LT(R.One / feastol, Num<R>.Infinity, eps))
            largeValue = R.One / feastol;

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            upLocks[j] = R.Zero;
            downLocks[j] = R.Zero;

            // computing the locks on the variables
            SVectorBase<R> col = lp.ColVector(j);

            for (int k = 0; k < col.Size; ++k)
            {
                R aij = col.Value(k);

                if (Spx.GT(lp.Lhs(col.Index(k)), Num<R>.MinusInfinity, eps)
                    && Spx.LT(lp.Rhs(col.Index(k)), Num<R>.Infinity, eps))
                {
                    upLocks[j] += R.One;
                    downLocks[j] += R.One;
                }
                else if (Spx.GT(lp.Lhs(col.Index(k)), Num<R>.MinusInfinity, eps))
                {
                    if (aij > R.Zero)
                        downLocks[j] += R.One;
                    else if (aij < R.Zero)
                        upLocks[j] += R.One;
                }
                else if (Spx.LT(lp.Rhs(col.Index(k)), Num<R>.Infinity, eps))
                {
                    if (aij > R.Zero)
                        upLocks[j] += R.One;
                    else if (aij < R.Zero)
                        downLocks[j] += R.One;
                }
            }

            R lower = lp.Lower(j);
            R upper = lp.Upper(j);

            if (Spx.LE(lower, Num<R>.MinusInfinity, eps))
                lower = Spx.Min(-largeValue, upper);

            if (Spx.GE(upper, Num<R>.Infinity, eps))
                upper = Spx.Max(lp.Lower(j), largeValue);

            if (zerovalid)
            {
                if (Spx.LE(lower, R.Zero, feastol) && Spx.GE(upper, R.Zero, feastol))
                    zerosol[j] = R.Zero;
                else
                    zerovalid = false;
            }

            lowersol[j] = lower;
            uppersol[j] = upper;

            if (downLocks[j] > upLocks[j])
                locksol[j] = upper;
            else if (downLocks[j] < upLocks[j])
                locksol[j] = lower;
            else
                locksol[j] = (lower + upper) / Num<R>.From(2.0);

            lowerObj += lp.MaxObj(j) * lowersol[j];
            upperObj += lp.MaxObj(j) * uppersol[j];
            lockObj += lp.MaxObj(j) * locksol[j];
        }

        // trying the lower bound solution
        if (CheckSolution(lp, lowersol))
        {
            if (lowerObj > _cutoffbound)
                _cutoffbound = lowerObj;
        }

        // trying the upper bound solution
        if (CheckSolution(lp, uppersol))
        {
            if (upperObj > _cutoffbound)
                _cutoffbound = upperObj;
        }

        // trying the zero solution
        if (zerovalid && CheckSolution(lp, zerosol))
        {
            if (zeroObj > _cutoffbound)
                _cutoffbound = zeroObj;
        }

        // trying the lock solution
        if (CheckSolution(lp, locksol))
        {
            if (lockObj > _cutoffbound)
                _cutoffbound = lockObj;
        }
    }

    /// <summary>checks a solution for feasibility</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private bool CheckSolution(SPxLPBase<R> lp, VectorBase<R> sol)
    {
        R feastol = Feastol();

        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            SVectorBase<R> row = lp.RowVector(i);
            R activity = R.Zero;

            for (int k = 0; k < row.Size; k++)
                activity += row.Value(k) * sol[row.Index(k)];

            if (!Spx.GE(activity, lp.Lhs(i), feastol) || !Spx.LE(activity, lp.Rhs(i), feastol))
                return false;
        }

        return true;
    }

    /// <summary>tightens variable bounds by propagating the pseudo objective function value.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PropagatePseudoobj(SPxLPBase<R> lp)
    {
        R pseudoObj = _objoffset;
        R eps = Num<R>.From(_tolerances!.Epsilon);

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            R val = lp.MaxObj(j);

            if (val < R.Zero)
            {
                if (lp.Lower(j) <= Num<R>.MinusInfinity)
                    return;

                pseudoObj += val * lp.Lower(j);
            }
            else if (val > R.Zero)
            {
                if (lp.Upper(j) >= Num<R>.Infinity)
                    return;

                pseudoObj += val * lp.Upper(j);
            }
        }

        if (Spx.GT(_cutoffbound, Num<R>.MinusInfinity, eps) && Spx.LT(_cutoffbound, Num<R>.Infinity, eps))
        {
            if (pseudoObj > _pseudoobj)
                _pseudoobj = pseudoObj;

            for (int j = lp.NCols - 1; j >= 0; --j)
            {
                R objval = lp.MaxObj(j);

                if (Spx.EQ(objval, R.Zero, eps))
                    continue;

                if (objval < R.Zero)
                {
                    R newbound = lp.Lower(j) + (_cutoffbound - _pseudoobj) / objval;

                    if (Spx.LT(newbound, lp.Upper(j), eps))
                    {
                        _hist.Add(new TightenBoundsPS(lp, j, lp.Upper(j), lp.Lower(j), _tolerances));
                        lp.ChangeUpper(j, newbound);
                    }
                }
                else if (objval > R.Zero)
                {
                    R newbound = lp.Upper(j) + (_cutoffbound - _pseudoobj) / objval;

                    if (Spx.GT(newbound, lp.Lower(j), eps))
                    {
                        _hist.Add(new TightenBoundsPS(lp, j, lp.Upper(j), lp.Lower(j), _tolerances));
                        lp.ChangeLower(j, newbound);
                    }
                }
            }
        }
    }

    /// <summary>removed empty rows and empty columns.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult RemoveEmpty(SPxLPBase<R> lp)
    {
        // This method removes empty rows and columns from the LP.
        int remRows = 0;
        int remCols = 0;
        R feastol = Feastol();
        R epsZero = EpsZero();

        for (int i = lp.NRows - 1; i >= 0; --i)
        {
            SVectorBase<R> row = lp.RowVector(i);

            if (row.Size == 0)
            {
                if (Spx.LT(lp.Rhs(i), R.Zero, feastol) || Spx.GT(lp.Lhs(i), R.Zero, feastol))
                    return SimplifierResult.Infeasible;

                _hist.Add(new EmptyConstraintPS(lp, i, _tolerances));

                ++remRows;
                RemoveRow(lp, i);

                ++_stat[(int)SimpleStep.EmptyRow];
            }
        }

        for (int j = lp.NCols - 1; j >= 0; --j)
        {
            SVectorBase<R> col = lp.ColVector(j);

            if (col.Size == 0)
            {
                R val;

                if (Spx.GT(lp.MaxObj(j), R.Zero, epsZero))
                {
                    if (lp.Upper(j) >= Num<R>.Infinity)
                        return SimplifierResult.Unbounded;

                    val = lp.Upper(j);
                }
                else if (Spx.LT(lp.MaxObj(j), R.Zero, epsZero))
                {
                    if (lp.Lower(j) <= Num<R>.MinusInfinity)
                        return SimplifierResult.Unbounded;

                    val = lp.Lower(j);
                }
                else
                {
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
            }
        }

        if (remRows + remCols > 0)
        {
            _remRows += remRows;
            _remCols += remCols;

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Simplifier (empty rows/colums) removed ")
                    .Write(remRows).Write(" rows, ")
                    .Write(remCols).Write(" cols").Endl();
                spxout.End(old);
            }
        }

        return SimplifierResult.Okay;
    }

    /// <summary>remove row singletons.</summary>
    private SimplifierResult RemoveRowSingleton(SPxLPBase<R> lp, SVectorBase<R> row, ref int i)
    {
        Debug.Assert(row.Size == 1);

        R aij = row.Value(0);
        int j = row.Index(0);
        R lo = Num<R>.MinusInfinity;
        R up = Num<R>.Infinity;
        R epsZero = EpsZero();
        R feastol = Feastol();

        if (Spx.GT(aij, R.Zero, epsZero)) // aij > 0
        {
            lo = (lp.Lhs(i) <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : lp.Lhs(i) / aij;
            up = (lp.Rhs(i) >= Num<R>.Infinity) ? Num<R>.Infinity : lp.Rhs(i) / aij;
        }
        else if (Spx.LT(aij, R.Zero, epsZero)) // aij < 0
        {
            lo = (lp.Rhs(i) >= Num<R>.Infinity) ? Num<R>.MinusInfinity : lp.Rhs(i) / aij;
            up = (lp.Lhs(i) <= Num<R>.MinusInfinity) ? Num<R>.Infinity : lp.Lhs(i) / aij;
        }
        else if (Spx.LT(lp.Rhs(i), R.Zero, feastol) || Spx.GT(lp.Lhs(i), R.Zero, feastol))
        {
            // aij == 0, rhs < 0 or lhs > 0
            return SimplifierResult.Infeasible;
        }

        if (Spx.IsZero(lo, epsZero))
            lo = R.Zero;

        if (Spx.IsZero(up, epsZero))
            up = R.Zero;

        bool stricterUp = false;
        bool stricterLo = false;

        R oldLo = lp.Lower(j);
        R oldUp = lp.Upper(j);

        if (Spx.LTrel(up, lp.Upper(j), feastol))
        {
            lp.ChangeUpper(j, up);
            stricterUp = true;
        }

        if (Spx.GTrel(lo, lp.Lower(j), feastol))
        {
            lp.ChangeLower(j, lo);
            stricterLo = true;
        }

        _hist.Add(new RowSingletonPS(lp, i, j, stricterLo, stricterUp, lp.Lower(j), lp.Upper(j), oldLo, oldUp, _tolerances));

        RemoveRow(lp, i);

        _remRows++;
        _remNzos++;
        ++_stat[(int)SimpleStep.SingletonRow];

        return SimplifierResult.Okay;
    }

    /// <summary>aggregate variable x_j to x_j = (rhs - aik * x_k) / aij from row i: aij * x_j + aik * x_k = rhs</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SimplifierResult AggregateVars(SPxLPBase<R> lp, SVectorBase<R> row, ref int i)
    {
        Debug.Assert(row.Size == 2);
        Debug.Assert(Spx.EQrel(lp.Lhs(i), lp.Rhs(i), Feastol()));

        R rhs = lp.Rhs(i);
        Debug.Assert(rhs < Num<R>.Infinity && rhs > Num<R>.MinusInfinity);

        int j = row.Index(0);
        int k = row.Index(1);
        R aij = row.Value(0);
        R aik = row.Value(1);
        R lowerJ = lp.Lower(j);
        R upperJ = lp.Upper(j);
        R lowerK = lp.Lower(k);
        R upperK = lp.Upper(k);
        R feastol = Feastol();
        R epsZero = EpsZero();
        R eps = Num<R>.From(_tolerances!.Epsilon);

        // fixed variables should be removed by simplifyCols()
        if (Spx.EQrel(lowerJ, upperJ, feastol) || Spx.EQrel(lowerK, upperK, feastol))
            return SimplifierResult.Okay;

        Debug.Assert(Spx.IsNotZero(aij, epsZero) && Spx.IsNotZero(aik, epsZero));

        // determine which variable can be aggregated without requiring bound tightening of the other variable
        R newLoJ;
        R newUpJ;
        R newLoK;
        R newUpK;

        if (aij * aik < R.Zero)
        {
            // orientation persists
            newLoJ = (upperK >= Num<R>.Infinity) ? Num<R>.MinusInfinity : (rhs - aik * upperK) / aij;
            newUpJ = (lowerK <= Num<R>.MinusInfinity) ? Num<R>.Infinity : (rhs - aik * lowerK) / aij;
            newLoK = (upperJ >= Num<R>.Infinity) ? Num<R>.MinusInfinity : (rhs - aij * upperJ) / aik;
            newUpK = (lowerJ <= Num<R>.MinusInfinity) ? Num<R>.Infinity : (rhs - aij * lowerJ) / aik;
        }
        else if (aij * aik > R.Zero)
        {
            // orientation is reversed
            newLoJ = (lowerK <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : (rhs - aik * lowerK) / aij;
            newUpJ = (upperK >= Num<R>.Infinity) ? Num<R>.Infinity : (rhs - aik * upperK) / aij;
            newLoK = (lowerJ <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : (rhs - aij * lowerJ) / aik;
            newUpK = (upperJ >= Num<R>.Infinity) ? Num<R>.Infinity : (rhs - aij * upperJ) / aik;
        }
        else
            throw new SPxInternalCodeException("XMAISM12 This should never happen.");

        bool flipJk = false;

        if (newLoJ <= Num<R>.MinusInfinity && newUpJ >= Num<R>.Infinity)
        {
            // no bound tightening on x_j when x_k is aggregated
            flipJk = true;
        }
        else if (newLoK <= Num<R>.MinusInfinity && newUpK >= Num<R>.Infinity)
        {
            // no bound tightening on x_k when x_j is aggregated
            flipJk = false;
        }
        else if (Spx.LE(newLoJ, lowerJ, eps) && Spx.GE(newUpJ, upperJ, eps))
        {
            if (Spx.LE(newLoK, lowerK, eps) && Spx.GE(newUpK, upperK, eps))
            {
                // both variables' bounds are not affected by aggregation; choose the better aggregation coeff (aik/aij)
                if (R.Abs(aij) > R.Abs(aik))
                    flipJk = false;
                else
                    flipJk = true;
            }
            else
                flipJk = false;
        }
        else if (Spx.LE(newLoK, lowerK, eps) && Spx.GE(newUpK, upperK, eps))
        {
            flipJk = true;
        }
        else
        {
            if (R.Abs(aij) > R.Abs(aik))
                flipJk = false;
            else
                flipJk = true;
        }

        if (flipJk)
        {
            (j, k) = (k, j);
            (aij, aik) = (aik, aij);
            (lowerJ, lowerK) = (lowerK, lowerJ);
            (upperJ, upperK) = (upperK, upperJ);
        }

        SVectorBase<R> colJ = lp.ColVector(j);
        SVectorBase<R> colK = lp.ColVector(k);

        // aggregation coefficients (x_j = aggr_coef * x_k + aggr_const)
        R aggrCoef = -(aik / aij);
        R aggrConst = rhs / aij;

        // replace all occurrences of x_j
        for (int r = 0; r < colJ.Size; ++r)
        {
            int rowR = colJ.Index(r);
            R arj = colJ.Value(r);

            // skip row i
            if (rowR == i)
                continue;

            // adapt sides of row r
            R lhsR = lp.Lhs(rowR);
            R rhsR = lp.Rhs(rowR);

            if (lhsR > Num<R>.MinusInfinity)
            {
                lp.ChangeLhs(rowR, lhsR - aggrConst * arj);
                _chgLRhs++;
            }

            if (rhsR < Num<R>.Infinity)
            {
                lp.ChangeRhs(rowR, rhsR - aggrConst * arj);
                _chgLRhs++;
            }

            R newcoef = aggrCoef * arj;
            int posRk = colK.Pos(rowR);

            // check whether x_k is also present in row r and get its coefficient
            if (posRk >= 0)
            {
                R ark = colK.Value(posRk);
                newcoef += ark;
                _remNzos++;
            }

            // add new column k to row r or adapt the coefficient a_rk
            lp.ChangeElement(rowR, k, newcoef);
        }

        // adapt objective function
        R objJ = lp.Obj(j);

        if (Spx.IsNotZero(objJ, epsZero))
        {
            AddObjoffset(aggrConst * objJ);
            R objK = lp.Obj(k);
            lp.ChangeObj(k, objK + aggrCoef * objJ);
        }

        // adapt bounds of x_k
        R scale1 = Spx.MaxAbs(rhs, aij * upperJ);
        R scale2 = Spx.MaxAbs(rhs, aij * lowerJ);

        if (scale1 < R.One)
            scale1 = R.One;

        if (scale2 < R.One)
            scale2 = R.One;

        R z1 = (rhs / scale1) - (aij * upperJ / scale1);
        R z2 = (rhs / scale2) - (aij * lowerJ / scale2);

        // just some rounding
        if (Spx.IsZero(z1, epsZero))
            z1 = R.Zero;

        if (Spx.IsZero(z2, epsZero))
            z2 = R.Zero;

        // determine which side has to be used for the bounds comparison below
        if (aik * aij > R.Zero)
        {
            newLoK = (upperJ >= Num<R>.Infinity) ? Num<R>.MinusInfinity : z1 * scale1 / aik;
            newUpK = (lowerJ <= Num<R>.MinusInfinity) ? Num<R>.Infinity : z2 * scale2 / aik;
        }
        else if (aik * aij < R.Zero)
        {
            newLoK = (lowerJ <= Num<R>.MinusInfinity) ? Num<R>.MinusInfinity : z2 * scale2 / aik;
            newUpK = (upperJ >= Num<R>.Infinity) ? Num<R>.Infinity : z1 * scale1 / aik;
        }
        else
            throw new SPxInternalCodeException("XMAISM12 This should never happen.");

        // change bounds of x_k if the new ones are tighter
        R oldlowerK = lowerK;
        R oldupperK = upperK;

        if (Spx.GT(newLoK, lowerK, epsZero))
        {
            lp.ChangeLower(k, newLoK);
            _chgBnds++;
        }

        if (Spx.LT(newUpK, upperK, epsZero))
        {
            lp.ChangeUpper(k, newUpK);
            _chgBnds++;
        }

        _hist.Add(new AggregationPS(lp, i, j, rhs, oldupperK, oldlowerK, _tolerances));

        RemoveRow(lp, i);
        RemoveCol(lp, j);

        _remRows++;
        _remCols++;
        _remNzos += 2;

        ++_stat[(int)SimpleStep.Aggregation];

        return SimplifierResult.Okay;
    }
}
