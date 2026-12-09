// Port of soplex.hpp (SoPlex 9.0.0): modification of the real and rational LP.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    private bool SyncAuto => GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeAuto;

    private bool SyncOnlyReal => GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeOnlyReal;

    private R InftyParam => Num<R>.From(GetRealParam(RealParam.Infty));

    /// <summary>converts a real value to a rational (exactly for binary floating point types)</summary>
    private static Rational ToRational(R v) => Conv<Rational, R>(v);

    private static T Conv<T, S>(S v) where T : struct, INumber<T> where S : struct, INumber<S> => T.CreateTruncating(v);

    // ------------------------------------------------------------------------------------------------------------
    // Modification of the real LP
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>adds a single row</summary>
    public void AddRowReal(LPRowBase<R> lprow)
    {
        AddRowRealInternal(lprow);

        if (SyncAuto)
        {
            _rationalLP!.AddRow(NumConvert.Row<Rational, R>(lprow));
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>adds multiple rows</summary>
    public void AddRowsReal(LPRowSetBase<R> lprowset)
    {
        AddRowsRealInternal(lprowset);

        if (SyncAuto)
        {
            _rationalLP!.AddRows(NumConvert.RowSet<Rational, R>(lprowset));
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>adds a single column</summary>
    public void AddColReal(LPColBase<R> lpcol)
    {
        AddColRealInternal(lpcol);

        if (SyncAuto)
        {
            _rationalLP!.AddCol(NumConvert.Col<Rational, R>(lpcol));
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>adds multiple columns</summary>
    public void AddColsReal(LPColSetBase<R> lpcolset)
    {
        AddColsRealInternal(lpcolset);

        if (SyncAuto)
        {
            _rationalLP!.AddCols(NumConvert.ColSet<Rational, R>(lpcolset));
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>replaces row i with lprow</summary>
    public void ChangeRowReal(int i, LPRowBase<R> lprow)
    {
        ChangeRowRealInternal(i, lprow);

        if (SyncAuto)
        {
            _rationalLP!.ChangeRow(i, NumConvert.Row<Rational, R>(lprow));
            _rowTypes[i] = RangeTypeReal(lprow.Lhs, lprow.Rhs);
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>changes left-hand side vector for constraints to lhs</summary>
    public void ChangeLhsReal(VectorBase<R> lhs)
    {
        ChangeLhsRealInternal(lhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeLhs(NumConvert.Vector<Rational, R>(lhs));

            for (int i = 0; i < NumRowsRational(); i++)
                _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), _rationalLP.Rhs(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes left-hand side of row i to lhs</summary>
    public void ChangeLhsReal(int i, R lhs)
    {
        ChangeLhsRealInternal(i, lhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeLhs(i, ToRational(lhs));
            _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), _rationalLP.Rhs(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes right-hand side vector to rhs</summary>
    public void ChangeRhsReal(VectorBase<R> rhs)
    {
        ChangeRhsRealInternal(rhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeRhs(NumConvert.Vector<Rational, R>(rhs));

            for (int i = 0; i < NumRowsRational(); i++)
                _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), _rationalLP.Rhs(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes right-hand side of row i to rhs</summary>
    public void ChangeRhsReal(int i, R rhs)
    {
        ChangeRhsRealInternal(i, rhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeRhs(i, ToRational(rhs));
            _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), _rationalLP.Rhs(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes left- and right-hand side vectors</summary>
    public void ChangeRangeReal(VectorBase<R> lhs, VectorBase<R> rhs)
    {
        ChangeRangeRealInternal(lhs, rhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeRange(NumConvert.Vector<Rational, R>(lhs), NumConvert.Vector<Rational, R>(rhs));

            for (int i = 0; i < NumRowsRational(); i++)
                _rowTypes[i] = RangeTypeReal(lhs[i], rhs[i]);
        }

        InvalidateSolution();
    }

    /// <summary>changes left- and right-hand side of row i</summary>
    public void ChangeRangeReal(int i, R lhs, R rhs)
    {
        ChangeRangeRealInternal(i, lhs, rhs);

        if (SyncAuto)
        {
            _rationalLP!.ChangeRange(i, ToRational(lhs), ToRational(rhs));
            _rowTypes[i] = RangeTypeReal(lhs, rhs);
        }

        InvalidateSolution();
    }

    /// <summary>replaces column i with lpcol</summary>
    public void ChangeColReal(int i, LPColBase<R> lpcol)
    {
        ChangeColRealInternal(i, lpcol);

        if (SyncAuto)
        {
            _rationalLP!.ChangeCol(i, NumConvert.Col<Rational, R>(lpcol));
            _colTypes[i] = RangeTypeReal(lpcol.Lower, lpcol.Upper);
            CompleteRangeTypesRational();
        }

        InvalidateSolution();
    }

    /// <summary>changes vector of lower bounds to lower</summary>
    public void ChangeLowerReal(VectorBase<R> lower)
    {
        ChangeLowerRealInternal(lower);

        if (SyncAuto)
        {
            _rationalLP!.ChangeLower(NumConvert.Vector<Rational, R>(lower));

            for (int i = 0; i < NumColsRational(); i++)
                _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), _rationalLP.Upper(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes lower bound of column i to lower</summary>
    public void ChangeLowerReal(int i, R lower)
    {
        ChangeLowerRealInternal(i, lower);

        if (SyncAuto)
        {
            _rationalLP!.ChangeLower(i, ToRational(lower));
            _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), _rationalLP.Upper(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes vector of upper bounds to upper</summary>
    public void ChangeUpperReal(VectorBase<R> upper)
    {
        ChangeUpperRealInternal(upper);

        if (SyncAuto)
        {
            _rationalLP!.ChangeUpper(NumConvert.Vector<Rational, R>(upper));

            for (int i = 0; i < NumColsRational(); i++)
                _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), _rationalLP.Upper(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes upper bound of column i to upper</summary>
    public void ChangeUpperReal(int i, R upper)
    {
        ChangeUpperRealInternal(i, upper);

        if (SyncAuto)
        {
            _rationalLP!.ChangeUpper(i, ToRational(upper));
            _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), _rationalLP.Upper(i));
        }

        InvalidateSolution();
    }

    /// <summary>changes vectors of column bounds to lower and upper</summary>
    public void ChangeBoundsReal(VectorBase<R> lower, VectorBase<R> upper)
    {
        ChangeBoundsRealInternal(lower, upper);

        if (SyncAuto)
        {
            _rationalLP!.ChangeBounds(NumConvert.Vector<Rational, R>(lower), NumConvert.Vector<Rational, R>(upper));

            for (int i = 0; i < NumColsRational(); i++)
                _colTypes[i] = RangeTypeReal(lower[i], upper[i]);
        }

        InvalidateSolution();
    }

    /// <summary>changes bounds of column i to lower and upper</summary>
    public void ChangeBoundsReal(int i, R lower, R upper)
    {
        ChangeBoundsRealInternal(i, lower, upper);

        if (SyncAuto)
        {
            _rationalLP!.ChangeBounds(i, ToRational(lower), ToRational(upper));
            _colTypes[i] = RangeTypeReal(lower, upper);
        }

        InvalidateSolution();
    }

    /// <summary>changes objective function vector to obj</summary>
    public void ChangeObjReal(VectorBase<R> obj)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeObj(obj, scale);

        if (SyncAuto)
            _rationalLP!.ChangeObj(NumConvert.Vector<Rational, R>(obj));

        InvalidateSolution();
    }

    /// <summary>changes objective coefficient of column i to obj</summary>
    public void ChangeObjReal(int i, R obj)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeObj(i, obj, scale);

        if (SyncAuto)
            _rationalLP!.ChangeObj(i, ToRational(obj));

        InvalidateSolution();
    }

    /// <summary>changes matrix entry in row i and column j to val</summary>
    public void ChangeElementReal(int i, int j, R val)
    {
        ChangeElementRealInternal(i, j, val);

        if (SyncAuto)
            _rationalLP!.ChangeElement(i, j, ToRational(val));

        InvalidateSolution();
    }

    /// <summary>removes row i</summary>
    public void RemoveRowReal(int i)
    {
        RemoveRowRealInternal(i);

        if (SyncAuto)
        {
            _rationalLP!.RemoveRow(i);

            if (i < _rationalLP.NRows)
            {
                _rowTypes[i] = _rowTypes[_rationalLP.NRows];
                Debug.Assert(_rowTypes[i] == RangeTypeRational(LhsRational(i), RhsRational(i)));
            }

            _rowTypes.ReSize(_rationalLP.NRows);
        }

        InvalidateSolution();
    }

    /// <summary>removes all rows with an index i such that perm[i] &lt; 0; upon completion, perm[i] &gt;= 0 indicates the
    /// new index where row i has been moved to; note that perm must point to an array of size at least numRows()</summary>
    public void RemoveRowsReal(Span<int> perm)
    {
        int oldsize = NumRows;
        RemoveRowsRealInternal(perm);

        if (SyncAuto)
        {
            _rationalLP!.RemoveRows(perm);

            for (int i = 0; i < oldsize; i++)
            {
                if (perm[i] >= 0)
                    _rowTypes[perm[i]] = _rowTypes[i];
            }

            _rowTypes.ReSize(_rationalLP.NRows);
        }

        InvalidateSolution();
    }

    /// <summary>remove all rows with indices in array idx of size n; an array perm of size numRows() may be passed
    /// as buffer memory</summary>
    public void RemoveRowsReal(ReadOnlySpan<int> idx, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumRows];
            IdxToPerm(idx, n, p, NumRows);
            RemoveRowsReal(p);
        }
        else
        {
            IdxToPerm(idx, n, perm, NumRows);
            RemoveRowsReal(perm);
        }
    }

    /// <summary>removes rows start to end including both</summary>
    public void RemoveRowRangeReal(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumRows];
            RangeToPerm(start, end, p, NumRows);
            RemoveRowsReal(p);
        }
        else
        {
            RangeToPerm(start, end, perm, NumRows);
            RemoveRowsReal(perm);
        }
    }

    /// <summary>removes column i</summary>
    public void RemoveColReal(int i)
    {
        RemoveColRealInternal(i);

        if (SyncAuto)
        {
            _rationalLP!.RemoveCol(i);

            if (i < _rationalLP.NCols)
            {
                _colTypes[i] = _colTypes[_rationalLP.NCols];
                Debug.Assert(_colTypes[i] == RangeTypeRational(LowerRational(i), UpperRational(i)));
            }

            _colTypes.ReSize(_rationalLP.NCols);
        }

        InvalidateSolution();
    }

    /// <summary>removes all columns with an index i such that perm[i] &lt; 0</summary>
    public void RemoveColsReal(Span<int> perm)
    {
        int oldsize = NumCols;
        RemoveColsRealInternal(perm);

        if (SyncAuto)
        {
            _rationalLP!.RemoveCols(perm);

            for (int i = 0; i < oldsize; i++)
            {
                if (perm[i] >= 0)
                    _colTypes[perm[i]] = _colTypes[i];
            }

            _colTypes.ReSize(_rationalLP.NCols);
        }

        InvalidateSolution();
    }

    /// <summary>remove all columns with indices in array idx of size n</summary>
    public void RemoveColsReal(ReadOnlySpan<int> idx, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumCols];
            IdxToPerm(idx, n, p, NumCols);
            RemoveColsReal(p);
        }
        else
        {
            IdxToPerm(idx, n, perm, NumCols);
            RemoveColsReal(perm);
        }
    }

    /// <summary>removes columns start to end including both</summary>
    public void RemoveColRangeReal(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumCols];
            RangeToPerm(start, end, p, NumCols);
            RemoveColsReal(p);
        }
        else
        {
            RangeToPerm(start, end, perm, NumCols);
            RemoveColsReal(perm);
        }
    }

    /// <summary>clears the LP</summary>
    public void ClearLPReal()
    {
        if (!_isRealLPLoaded)
        {
            _realLP = _solver;
            _isRealLPLoaded = true;
        }

        _realLP.Clear();
        _hasBasis = false;
        _isRealLPScaled = false;
        _optimizeCalls = 0;
        _unscaleCalls = 0;
        _rationalLUSolver.Clear();

        if (SyncAuto)
        {
            _rationalLP!.Clear();
            _rowTypes.Clear();
            _colTypes.Clear();
        }

        InvalidateSolution();
    }

    /// <summary>synchronizes real LP with rational LP, i.e., copies (rounded) rational LP into real LP, if sync mode
    /// is manual</summary>
    public void SyncLPReal()
    {
        Debug.Assert(IsConsistent());

        if (GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
            SyncLPRealInternal();
    }

    // ------------------------------------------------------------------------------------------------------------
    // Modification of the rational LP
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>adds a single row</summary>
    public void AddRowRational(LPRowBase<Rational> lprow)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.AddRow(lprow);
        CompleteRangeTypesRational();

        if (SyncAuto)
            AddRowRealInternal(NumConvert.Row<R, Rational>(lprow));

        InvalidateSolution();
    }

    /// <summary>adds multiple rows</summary>
    public void AddRowsRational(LPRowSetBase<Rational> lprowset)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.AddRows(lprowset);
        CompleteRangeTypesRational();

        if (SyncAuto)
            AddRowsRealInternal(NumConvert.RowSet<R, Rational>(lprowset));

        InvalidateSolution();
    }

    /// <summary>adds a single column</summary>
    public void AddColRational(LPColBase<Rational> lpcol)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.AddCol(lpcol);
        CompleteRangeTypesRational();

        if (SyncAuto)
            AddColRealInternal(NumConvert.Col<R, Rational>(lpcol));

        InvalidateSolution();
    }

    /// <summary>adds multiple columns</summary>
    public void AddColsRational(LPColSetBase<Rational> lpcolset)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.AddCols(lpcolset);
        CompleteRangeTypesRational();

        if (SyncAuto)
            AddColsRealInternal(NumConvert.ColSet<R, Rational>(lpcolset));

        InvalidateSolution();
    }

    /// <summary>replaces row i with lprow</summary>
    public void ChangeRowRational(int i, LPRowBase<Rational> lprow)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeRow(i, lprow);
        _rowTypes[i] = RangeTypeRational(lprow.Lhs, lprow.Rhs);
        CompleteRangeTypesRational();

        if (SyncAuto)
            ChangeRowRealInternal(i, NumConvert.Row<R, Rational>(lprow));

        InvalidateSolution();
    }

    /// <summary>changes left-hand side vector for constraints to lhs</summary>
    public void ChangeLhsRational(VectorBase<Rational> lhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeLhs(lhs);

        for (int i = 0; i < NumRowsRational(); i++)
            _rowTypes[i] = RangeTypeRational(lhs[i], _rationalLP.Rhs(i));

        if (SyncAuto)
            ChangeLhsRealInternal(NumConvert.Vector<R, Rational>(lhs));

        InvalidateSolution();
    }

    /// <summary>changes left-hand side of row i to lhs</summary>
    public void ChangeLhsRational(int i, Rational lhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeLhs(i, lhs);
        _rowTypes[i] = RangeTypeRational(lhs, _rationalLP.Rhs(i));

        if (SyncAuto)
            ChangeLhsRealInternal(i, R.CreateTruncating(lhs));

        InvalidateSolution();
    }

    /// <summary>changes right-hand side vector to rhs</summary>
    public void ChangeRhsRational(VectorBase<Rational> rhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeRhs(rhs);

        for (int i = 0; i < NumRowsRational(); i++)
            _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), rhs[i]);

        if (SyncAuto)
            ChangeRhsRealInternal(NumConvert.Vector<R, Rational>(rhs));

        InvalidateSolution();
    }

    /// <summary>changes right-hand side of row i to rhs</summary>
    public void ChangeRhsRational(int i, Rational rhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeRhs(i, rhs);
        _rowTypes[i] = RangeTypeRational(_rationalLP.Lhs(i), rhs);

        if (SyncAuto)
            ChangeRhsRealInternal(i, R.CreateTruncating(rhs));

        InvalidateSolution();
    }

    /// <summary>changes left- and right-hand side vectors</summary>
    public void ChangeRangeRational(VectorBase<Rational> lhs, VectorBase<Rational> rhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeRange(lhs, rhs);

        for (int i = 0; i < NumRowsRational(); i++)
            _rowTypes[i] = RangeTypeRational(lhs[i], rhs[i]);

        if (SyncAuto)
            ChangeRangeRealInternal(NumConvert.Vector<R, Rational>(lhs), NumConvert.Vector<R, Rational>(rhs));

        InvalidateSolution();
    }

    /// <summary>changes left- and right-hand side of row i</summary>
    public void ChangeRangeRational(int i, Rational lhs, Rational rhs)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeRange(i, lhs, rhs);
        _rowTypes[i] = RangeTypeRational(lhs, rhs);

        if (SyncAuto)
            ChangeRangeRealInternal(i, R.CreateTruncating(lhs), R.CreateTruncating(rhs));

        InvalidateSolution();
    }

    /// <summary>replaces column i with lpcol</summary>
    public void ChangeColRational(int i, LPColBase<Rational> lpcol)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeCol(i, lpcol);
        _colTypes[i] = RangeTypeRational(lpcol.Lower, lpcol.Upper);
        CompleteRangeTypesRational();

        if (SyncAuto)
            ChangeColRealInternal(i, NumConvert.Col<R, Rational>(lpcol));

        InvalidateSolution();
    }

    /// <summary>changes vector of lower bounds to lower</summary>
    public void ChangeLowerRational(VectorBase<Rational> lower)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeLower(lower);

        for (int i = 0; i < NumColsRational(); i++)
            _colTypes[i] = RangeTypeRational(lower[i], _rationalLP.Upper(i));

        if (SyncAuto)
            ChangeLowerRealInternal(NumConvert.Vector<R, Rational>(lower));

        InvalidateSolution();
    }

    /// <summary>changes lower bound of column i to lower</summary>
    public void ChangeLowerRational(int i, Rational lower)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeLower(i, lower);
        _colTypes[i] = RangeTypeRational(lower, _rationalLP.Upper(i));

        if (SyncAuto)
            ChangeLowerRealInternal(i, R.CreateTruncating(lower));

        InvalidateSolution();
    }

    /// <summary>changes vector of upper bounds to upper</summary>
    public void ChangeUpperRational(VectorBase<Rational> upper)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeUpper(upper);

        for (int i = 0; i < NumColsRational(); i++)
            _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), upper[i]);

        if (SyncAuto)
            ChangeUpperRealInternal(NumConvert.Vector<R, Rational>(upper));

        InvalidateSolution();
    }

    /// <summary>changes upper bound of column i to upper</summary>
    public void ChangeUpperRational(int i, Rational upper)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeUpper(i, upper);
        _colTypes[i] = RangeTypeRational(_rationalLP.Lower(i), upper);

        if (SyncAuto)
            ChangeUpperRealInternal(i, R.CreateTruncating(upper));

        InvalidateSolution();
    }

    /// <summary>changes vectors of column bounds to lower and upper</summary>
    public void ChangeBoundsRational(VectorBase<Rational> lower, VectorBase<Rational> upper)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeBounds(lower, upper);

        for (int i = 0; i < NumColsRational(); i++)
            _colTypes[i] = RangeTypeRational(lower[i], upper[i]);

        if (SyncAuto)
            ChangeBoundsRealInternal(NumConvert.Vector<R, Rational>(lower), NumConvert.Vector<R, Rational>(upper));

        InvalidateSolution();
    }

    /// <summary>changes bounds of column i to lower and upper</summary>
    public void ChangeBoundsRational(int i, Rational lower, Rational upper)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeBounds(i, lower, upper);
        _colTypes[i] = RangeTypeRational(lower, upper);

        if (SyncAuto)
            ChangeBoundsRealInternal(i, R.CreateTruncating(lower), R.CreateTruncating(upper));

        InvalidateSolution();
    }

    /// <summary>changes objective function vector to obj</summary>
    public void ChangeObjRational(VectorBase<Rational> obj)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeObj(obj);

        if (SyncAuto)
            _realLP.ChangeObj(NumConvert.Vector<R, Rational>(obj));

        InvalidateSolution();
    }

    /// <summary>changes objective coefficient of column i to obj</summary>
    public void ChangeObjRational(int i, Rational obj)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeObj(i, obj);

        if (SyncAuto)
            _realLP.ChangeObj(i, R.CreateTruncating(obj));

        InvalidateSolution();
    }

    /// <summary>changes matrix entry in row i and column j to val</summary>
    public void ChangeElementRational(int i, int j, Rational val)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.ChangeElement(i, j, val);

        if (SyncAuto)
            ChangeElementRealInternal(i, j, R.CreateTruncating(val));

        InvalidateSolution();
    }

    /// <summary>removes row i</summary>
    public void RemoveRowRational(int i)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.RemoveRow(i);

        if (i < _rationalLP.NRows)
        {
            _rowTypes[i] = _rowTypes[_rationalLP.NRows];
            Debug.Assert(_rowTypes[i] == RangeTypeRational(LhsRational(i), RhsRational(i)));
        }

        _rowTypes.ReSize(_rationalLP.NRows);

        if (SyncAuto)
            RemoveRowRealInternal(i);

        InvalidateSolution();
    }

    /// <summary>removes all rows with an index i such that perm[i] &lt; 0</summary>
    public void RemoveRowsRational(Span<int> perm)
    {
        if (SyncOnlyReal)
            return;

        int oldsize = NumRowsRational();
        _rationalLP!.RemoveRows(perm);

        for (int i = 0; i < oldsize; i++)
        {
            if (perm[i] >= 0)
                _rowTypes[perm[i]] = _rowTypes[i];
        }

        _rowTypes.ReSize(_rationalLP.NRows);

        if (SyncAuto)
            RemoveRowsRealInternal(perm);

        InvalidateSolution();
    }

    /// <summary>remove all rows with indices in array idx of size n</summary>
    public void RemoveRowsRational(ReadOnlySpan<int> idx, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumRowsRational()];
            IdxToPerm(idx, n, p, NumRowsRational());
            RemoveRowsRational(p);
        }
        else
        {
            IdxToPerm(idx, n, perm, NumRowsRational());
            RemoveRowsRational(perm);
        }
    }

    /// <summary>removes rows start to end including both</summary>
    public void RemoveRowRangeRational(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumRowsRational()];
            RangeToPerm(start, end, p, NumRowsRational());
            RemoveRowsRational(p);
        }
        else
        {
            RangeToPerm(start, end, perm, NumRowsRational());
            RemoveRowsRational(perm);
        }
    }

    /// <summary>removes column i</summary>
    public void RemoveColRational(int i)
    {
        if (SyncOnlyReal)
            return;

        _rationalLP!.RemoveCol(i);

        if (i < _rationalLP.NCols)
        {
            _colTypes[i] = _colTypes[_rationalLP.NCols];
            Debug.Assert(_colTypes[i] == RangeTypeRational(LowerRational(i), UpperRational(i)));
        }

        _colTypes.ReSize(_rationalLP.NCols);

        if (SyncAuto)
            RemoveColRealInternal(i);

        InvalidateSolution();
    }

    /// <summary>removes all columns with an index i such that perm[i] &lt; 0</summary>
    public void RemoveColsRational(Span<int> perm)
    {
        if (SyncOnlyReal)
            return;

        int oldsize = NumColsRational();
        _rationalLP!.RemoveCols(perm);

        for (int i = 0; i < oldsize; i++)
        {
            if (perm[i] >= 0)
                _colTypes[perm[i]] = _colTypes[i];
        }

        _colTypes.ReSize(_rationalLP.NCols);

        if (SyncAuto)
            RemoveColsRealInternal(perm);

        InvalidateSolution();
    }

    /// <summary>remove all columns with indices in array idx of size n</summary>
    public void RemoveColsRational(ReadOnlySpan<int> idx, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumColsRational()];
            IdxToPerm(idx, n, p, NumColsRational());
            RemoveColsRational(p);
        }
        else
        {
            IdxToPerm(idx, n, perm, NumColsRational());
            RemoveColsRational(perm);
        }
    }

    /// <summary>removes columns start to end including both</summary>
    public void RemoveColRangeRational(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            var p = new int[NumColsRational()];
            RangeToPerm(start, end, p, NumColsRational());
            RemoveColsRational(p);
        }
        else
        {
            RangeToPerm(start, end, perm, NumColsRational());
            RemoveColsRational(perm);
        }
    }

    /// <summary>clears the LP</summary>
    public void ClearLPRational()
    {
        _rationalLP!.Clear();
        _rationalLUSolver.Clear();
        _rowTypes.Clear();
        _colTypes.Clear();

        if (SyncAuto)
        {
            if (!_isRealLPLoaded)
            {
                _realLP = _solver;
                _isRealLPLoaded = true;
            }

            _realLP.Clear();
            _hasBasis = false;
            _isRealLPScaled = false;
            _optimizeCalls = 0;
            _unscaleCalls = 0;
        }

        InvalidateSolution();
    }

    /// <summary>synchronizes rational LP with real LP, i.e., copies real LP to rational LP, if sync mode is manual</summary>
    public void SyncLPRational()
    {
        Debug.Assert(IsConsistent());

        if (GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
            SyncLPRationalInternal();
    }

    // ------------------------------------------------------------------------------------------------------------
    // Private helpers
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>extends sparse vector to hold newmax entries if and only if it holds no more free entries</summary>
    private static void EnsureDSVectorRationalMemory(DSVectorBase<Rational> vec, int newmax)
    {
        Debug.Assert(newmax > vec.Size);

        if (vec.Size >= vec.Max)
            vec.SetMax(newmax);
    }

    /// <summary>creates a permutation for removing rows/columns from an array of indices</summary>
    private static void IdxToPerm(ReadOnlySpan<int> idx, int idxSize, Span<int> perm, int permSize)
    {
        Debug.Assert(idxSize >= 0);
        Debug.Assert(permSize >= 0);

        for (int i = 0; i < permSize; i++)
            perm[i] = i;

        for (int i = 0; i < idxSize; i++)
        {
            Debug.Assert(idx[i] >= 0);
            Debug.Assert(idx[i] < permSize);
            perm[idx[i]] = -1;
        }
    }

    /// <summary>creates a permutation for removing rows/columns from a range of indices</summary>
    private static void RangeToPerm(int start, int end, Span<int> perm, int permSize)
    {
        Debug.Assert(permSize >= 0);

        for (int i = 0; i < permSize; i++)
            perm[i] = (i < start || i > end) ? i : -1;
    }

    /// <summary>checks consistency</summary>
    private bool IsConsistent()
    {
        Debug.Assert(_rationalLP != null || GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeOnlyReal);
        Debug.Assert(!ReferenceEquals(_realLP, _solver) || _isRealLPLoaded);
        Debug.Assert(ReferenceEquals(_realLP, _solver) || !_isRealLPLoaded);
        Debug.Assert(!_hasBasis || _isRealLPLoaded || _basisStatusRows.Size == NumRows);
        Debug.Assert(!_hasBasis || _isRealLPLoaded || _basisStatusCols.Size == NumCols);
        Debug.Assert(_rationalLP == null || _colTypes.Size == NumColsRational());
        Debug.Assert(_rationalLP == null || _rowTypes.Size == NumRowsRational());
        return true;
    }

    /// <summary>should solving process be stopped?</summary>
    private bool IsSolveStopped(out bool stoppedTime, out bool stoppedIter)
    {
        stoppedTime = GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty)
                      && _statistics.SolvingTime.Time() >= GetRealParam(RealParam.TimeLimit);
        stoppedIter = (GetIntParam(IntParam.IterLimit) >= 0 && _statistics.Iterations >= GetIntParam(IntParam.IterLimit))
                      || (GetIntParam(IntParam.RefLimit) >= 0 && _statistics.Refinements >= GetIntParam(IntParam.RefLimit))
                      || (GetIntParam(IntParam.StallRefLimit) >= 0 && _statistics.StallRefinements >= GetIntParam(IntParam.StallRefLimit));

        return stoppedTime || stoppedIter;
    }

    /// <summary>determines RangeType from real bounds</summary>
    private RangeType RangeTypeReal(R lower, R upper)
    {
        Debug.Assert(lower <= upper);

        if (lower <= Num<R>.MinusInfinity)
        {
            if (upper >= Num<R>.Infinity)
                return RangeType.Free;
            else
                return RangeType.Upper;
        }
        else
        {
            if (upper >= Num<R>.Infinity)
                return RangeType.Lower;
            else if (lower == upper)
                return RangeType.Fixed;
            else
                return RangeType.Boxed;
        }
    }

    /// <summary>determines RangeType from rational bounds</summary>
    private RangeType RangeTypeRational(Rational lower, Rational upper)
    {
        Debug.Assert(lower <= upper);

        if (lower <= _rationalNegInfty)
        {
            if (upper >= _rationalPosInfty)
                return RangeType.Free;
            else
                return RangeType.Upper;
        }
        else
        {
            if (upper >= _rationalPosInfty)
                return RangeType.Lower;
            else if (lower == upper)
                return RangeType.Fixed;
            else
                return RangeType.Boxed;
        }
    }

    /// <summary>switches RANGETYPE_LOWER to RANGETYPE_UPPER and vice versa</summary>
    private static RangeType SwitchRangeType(RangeType rangeType)
    {
        if (rangeType == RangeType.Lower)
            return RangeType.Upper;
        else if (rangeType == RangeType.Upper)
            return RangeType.Lower;
        else
            return rangeType;
    }

    /// <summary>checks whether RangeType corresponds to finite lower bound</summary>
    private static bool LowerFinite(RangeType rangeType)
        => rangeType == RangeType.Lower || rangeType == RangeType.Boxed || rangeType == RangeType.Fixed;

    /// <summary>checks whether RangeType corresponds to finite upper bound</summary>
    private static bool UpperFinite(RangeType rangeType)
        => rangeType == RangeType.Upper || rangeType == RangeType.Boxed || rangeType == RangeType.Fixed;

    private bool SolverHasBasis => _solver._basis.Status > SPxBasisStatus.NoProblem;

    /// <summary>adds a single row to the real LP and adjusts basis</summary>
    private void AddRowRealInternal(LPRowBase<R> lprow)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddRow(lprow, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
            _basisStatusRows.Append(VarStatus.Basic);

        _rationalLUSolver.Clear();
    }

    /// <summary>adds a single row to the real LP and adjusts basis</summary>
    private void AddRowRealInternal(R lhs, SVectorBase<R> lprow, R rhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddRow(lhs, lprow, rhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
            _basisStatusRows.Append(VarStatus.Basic);

        _rationalLUSolver.Clear();
    }

    /// <summary>adds multiple rows to the real LP and adjusts basis</summary>
    private void AddRowsRealInternal(LPRowSetBase<R> lprowset)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddRows(lprowset, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
            _basisStatusRows.Append(lprowset.Num, VarStatus.Basic);

        _rationalLUSolver.Clear();
    }

    /// <summary>adds a single column to the real LP and adjusts basis</summary>
    private void AddColRealInternal(LPColBase<R> lpcol)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddCol(lpcol, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (lpcol.Lower > -InftyParam)
                _basisStatusCols.Append(VarStatus.OnLower);
            else if (lpcol.Upper < InftyParam)
                _basisStatusCols.Append(VarStatus.OnUpper);
            else
                _basisStatusCols.Append(VarStatus.Zero);
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>adds a single column to the real LP and adjusts basis</summary>
    private void AddColRealInternal(R obj, R lower, SVectorBase<R> lpcol, R upper)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddCol(obj, lower, lpcol, upper, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
            _basisStatusRows.Append(VarStatus.Basic); // sic! (C++ appends to the row statuses)

        _rationalLUSolver.Clear();
    }

    /// <summary>adds multiple columns to the real LP and adjusts basis</summary>
    private void AddColsRealInternal(LPColSetBase<R> lpcolset)
    {
        bool scale = _realLP.IsScaled;
        _realLP.AddCols(lpcolset, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = 0; i < lpcolset.Num; i++)
            {
                if (lpcolset.Lower[i] > -InftyParam)
                    _basisStatusCols.Append(VarStatus.OnLower);
                else if (lpcolset.Upper[i] < InftyParam)
                    _basisStatusCols.Append(VarStatus.OnUpper);
                else
                    _basisStatusCols.Append(VarStatus.Zero);
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>replaces row i with lprow and adjusts basis</summary>
    private void ChangeRowRealInternal(int i, LPRowBase<R> lprow)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeRow(i, lprow, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusRows[i] != VarStatus.Basic)
                _hasBasis = false;
            else if (_basisStatusRows[i] == VarStatus.OnLower && lprow.Lhs <= -InftyParam)
                _basisStatusRows[i] = (lprow.Rhs < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            else if (_basisStatusRows[i] == VarStatus.OnUpper && lprow.Rhs >= InftyParam)
                _basisStatusRows[i] = (lprow.Lhs > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes left-hand side vector for constraints to lhs and adjusts basis</summary>
    private void ChangeLhsRealInternal(VectorBase<R> lhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeLhs(lhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumRows - 1; i >= 0; i--)
            {
                if (_basisStatusRows[i] == VarStatus.OnLower && lhs[i] <= -InftyParam)
                    _basisStatusRows[i] = (RhsReal(i) < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes left-hand side of row i to lhs and adjusts basis</summary>
    private void ChangeLhsRealInternal(int i, R lhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeLhs(i, lhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis && _basisStatusRows[i] == VarStatus.OnLower && lhs <= -InftyParam)
            _basisStatusRows[i] = (RhsReal(i) < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;

        _rationalLUSolver.Clear();
    }

    /// <summary>changes right-hand side vector to rhs and adjusts basis</summary>
    private void ChangeRhsRealInternal(VectorBase<R> rhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeRhs(rhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumRows - 1; i >= 0; i--)
            {
                if (_basisStatusRows[i] == VarStatus.OnUpper && rhs[i] >= InftyParam)
                    _basisStatusRows[i] = (LhsReal(i) > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes right-hand side of row i to rhs and adjusts basis</summary>
    private void ChangeRhsRealInternal(int i, R rhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeRhs(i, rhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis && _basisStatusRows[i] == VarStatus.OnUpper && rhs >= InftyParam)
            _basisStatusRows[i] = (LhsReal(i) > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;

        _rationalLUSolver.Clear();
    }

    /// <summary>changes left- and right-hand side vectors and adjusts basis</summary>
    private void ChangeRangeRealInternal(VectorBase<R> lhs, VectorBase<R> rhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeRange(lhs, rhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumRows - 1; i >= 0; i--)
            {
                if (_basisStatusRows[i] == VarStatus.OnLower && lhs[i] <= -InftyParam)
                    _basisStatusRows[i] = (rhs[i] < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
                else if (_basisStatusRows[i] == VarStatus.OnUpper && rhs[i] >= InftyParam)
                    _basisStatusRows[i] = (lhs[i] > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes left- and right-hand side of row i and adjusts basis</summary>
    private void ChangeRangeRealInternal(int i, R lhs, R rhs)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeRange(i, lhs, rhs, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusRows[i] == VarStatus.OnLower && lhs <= -InftyParam)
                _basisStatusRows[i] = (rhs < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            else if (_basisStatusRows[i] == VarStatus.OnUpper && rhs >= InftyParam)
                _basisStatusRows[i] = (lhs > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>replaces column i with lpcol and adjusts basis</summary>
    private void ChangeColRealInternal(int i, LPColBase<R> lpcol)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeCol(i, lpcol, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusCols[i] == VarStatus.Basic)
                _hasBasis = false;
            else if (_basisStatusCols[i] == VarStatus.OnLower && lpcol.Lower <= -InftyParam)
                _basisStatusCols[i] = (lpcol.Upper < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            else if (_basisStatusCols[i] == VarStatus.OnUpper && lpcol.Upper >= InftyParam)
                _basisStatusCols[i] = (lpcol.Lower > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes vector of lower bounds to lower and adjusts basis</summary>
    private void ChangeLowerRealInternal(VectorBase<R> lower)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeLower(lower, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumCols - 1; i >= 0; i--)
            {
                if (_basisStatusCols[i] == VarStatus.OnLower && lower[i] <= -InftyParam)
                    _basisStatusCols[i] = (UpperReal(i) < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes lower bound of column i to lower and adjusts basis</summary>
    private void ChangeLowerRealInternal(int i, R lower)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeLower(i, lower, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis && _basisStatusCols[i] == VarStatus.OnLower && lower <= -InftyParam)
            _basisStatusCols[i] = (UpperReal(i) < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;

        _rationalLUSolver.Clear();
    }

    /// <summary>changes vector of upper bounds to upper and adjusts basis</summary>
    private void ChangeUpperRealInternal(VectorBase<R> upper)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeUpper(upper, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumCols - 1; i >= 0; i--)
            {
                if (_basisStatusCols[i] == VarStatus.OnUpper && upper[i] >= InftyParam)
                    _basisStatusCols[i] = (LowerReal(i) > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes upper bound of column i to upper and adjusts basis</summary>
    private void ChangeUpperRealInternal(int i, R upper)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeUpper(i, upper, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis && _basisStatusCols[i] == VarStatus.OnUpper && upper >= InftyParam)
            _basisStatusCols[i] = (LowerReal(i) > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;

        _rationalLUSolver.Clear();
    }

    /// <summary>changes vectors of column bounds to lower and upper and adjusts basis</summary>
    private void ChangeBoundsRealInternal(VectorBase<R> lower, VectorBase<R> upper)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeBounds(lower, upper, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumCols - 1; i >= 0; i--)
            {
                if (_basisStatusCols[i] == VarStatus.OnLower && lower[i] <= -InftyParam)
                    _basisStatusCols[i] = (upper[i] < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
                else if (_basisStatusCols[i] == VarStatus.OnUpper && upper[i] >= InftyParam)
                    _basisStatusCols[i] = (lower[i] > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes bounds of column i to lower and upper and adjusts basis</summary>
    private void ChangeBoundsRealInternal(int i, R lower, R upper)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeBounds(i, lower, upper, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusCols[i] == VarStatus.OnLower && lower <= -InftyParam)
                _basisStatusCols[i] = (upper < InftyParam) ? VarStatus.OnUpper : VarStatus.Zero;
            else if (_basisStatusCols[i] == VarStatus.OnUpper && upper >= InftyParam)
                _basisStatusCols[i] = (lower > -InftyParam) ? VarStatus.OnLower : VarStatus.Zero;
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>changes matrix entry in row i and column j to val and adjusts basis</summary>
    private void ChangeElementRealInternal(int i, int j, R val)
    {
        bool scale = _realLP.IsScaled;
        _realLP.ChangeElement(i, j, val, scale);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            // C++ tests _basisStatusCols[i] (with the row index); kept, but guarded against out-of-range access
            if (_basisStatusRows[i] != VarStatus.Basic && i < _basisStatusCols.Size && _basisStatusCols[i] == VarStatus.Basic)
                _hasBasis = false;
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>removes row i and adjusts basis</summary>
    private void RemoveRowRealInternal(int i)
    {
        _realLP.RemoveRow(i);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusRows[i] != VarStatus.Basic)
                _hasBasis = false;
            else
            {
                _basisStatusRows[i] = _basisStatusRows[_basisStatusRows.Size - 1];
                _basisStatusRows.RemoveLast();
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>removes all rows with an index i such that perm[i] &lt; 0 and adjusts basis</summary>
    private void RemoveRowsRealInternal(Span<int> perm)
    {
        _realLP.RemoveRows(perm);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumRows - 1; i >= 0 && _hasBasis; i--)
            {
                if (perm[i] < 0 && _basisStatusRows[i] != VarStatus.Basic)
                    _hasBasis = false;
                else if (perm[i] >= 0 && perm[i] != i)
                {
                    Debug.Assert(perm[i] < NumRows);
                    Debug.Assert(perm[perm[i]] < 0);

                    _basisStatusRows[perm[i]] = _basisStatusRows[i];
                }
            }

            if (_hasBasis)
                _basisStatusRows.ReSize(NumRows);
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>removes column i and adjusts basis</summary>
    private void RemoveColRealInternal(int i)
    {
        _realLP.RemoveCol(i);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            if (_basisStatusCols[i] == VarStatus.Basic)
                _hasBasis = false;
            else
            {
                _basisStatusCols[i] = _basisStatusCols[_basisStatusCols.Size - 1];
                _basisStatusCols.RemoveLast();
            }
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>removes all columns with an index i such that perm[i] &lt; 0 and adjusts basis</summary>
    private void RemoveColsRealInternal(Span<int> perm)
    {
        _realLP.RemoveCols(perm);

        if (_isRealLPLoaded)
            _hasBasis = SolverHasBasis;
        else if (_hasBasis)
        {
            for (int i = NumCols - 1; i >= 0 && _hasBasis; i--)
            {
                if (perm[i] < 0 && _basisStatusCols[i] == VarStatus.Basic)
                    _hasBasis = false;
                else if (perm[i] >= 0 && perm[i] != i)
                {
                    Debug.Assert(perm[i] < NumCols);
                    Debug.Assert(perm[perm[i]] < 0);

                    _basisStatusCols[perm[i]] = _basisStatusCols[i];
                }
            }

            if (_hasBasis)
                _basisStatusCols.ReSize(NumCols);
        }

        _rationalLUSolver.Clear();
    }

    /// <summary>invalidates solution</summary>
    private void InvalidateSolution()
    {
        _status = SPxSolverStatus.Unknown;

        _solReal.Invalidate();
        _hasSolReal = false;

        _solRational.Invalidate();
        _hasSolRational = false;
    }

    /// <summary>enables simplifier and scaler according to current parameters</summary>
    private void EnableSimplifierAndScaler()
    {
        // type of simplifier
        switch (GetIntParam(IntParam.Simplifier))
        {
            case SoPlexConst.SimplifierOff:
                _simplifier = null;
                _boostedSimplifier = null;
                break;

            case SoPlexConst.SimplifierAuto:
            case SoPlexConst.SimplifierInternal:
            // PaPILO is not available in this port: fall back to the internal simplifier (as C++ without PaPILO)
            case SoPlexConst.SimplifierPapilo:
                _simplifier = _simplifierMainSM;
                _simplifier.SetMinReduction(Num<R>.From(GetRealParam(RealParam.MinRed)));
                _boostedSimplifier = _boostedSimplifierMainSM;
                _boostedSimplifier.SetMinReduction(Num<BigFloat>.From(GetRealParam(RealParam.MinRed)));
                break;

            default:
                break;
        }

        // type of scaler
        switch (GetIntParam(IntParam.Scaler))
        {
            case SoPlexConst.ScalerOff:
                _scaler = null;
                _boostedScaler = null;
                break;

            case SoPlexConst.ScalerUniequi:
                _scaler = _scalerUniequi;
                _boostedScaler = _boostedScalerUniequi;
                break;

            case SoPlexConst.ScalerBiequi:
                _scaler = _scalerBiequi;
                _boostedScaler = _boostedScalerBiequi;
                break;

            case SoPlexConst.ScalerGeo1:
                _scaler = _scalerGeo1;
                _boostedScaler = _boostedScalerGeo1;
                break;

            case SoPlexConst.ScalerGeo8:
                _scaler = _scalerGeo8;
                _boostedScaler = _boostedScalerGeo8;
                break;

            case SoPlexConst.ScalerLeastsq:
                _scaler = _scalerLeastsq;
                _boostedScaler = _boostedScalerLeastsq;
                break;

            case SoPlexConst.ScalerGeoequi:
                _scaler = _scalerGeoequi;
                _boostedScaler = _boostedScalerGeoequi;
                break;

            default:
                break;
        }
    }

    /// <summary>disables simplifier and scaler</summary>
    private void DisableSimplifierAndScaler()
    {
        _simplifier = null;
        _boostedSimplifier = null;

        // preserve scaler when persistent scaling is used
        if (!_isRealLPScaled)
        {
            _scaler = null;
            _boostedScaler = null;
        }
        else
            Debug.Assert(GetBoolParam(BoolParam.PersistentScaling));
    }

    /// <summary>ensures that the rational LP is available; performs no sync</summary>
    private void EnsureRationalLP()
    {
        if (_rationalLP == null)
        {
            _rationalLP = new SPxLPBase<Rational>();
            _rationalLP.SetOutstream(spxout);
            _rationalLP.SetTolerances(_tolerances);
        }
    }
}
