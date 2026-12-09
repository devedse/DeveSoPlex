// Port of spxlpbase.h and the non-I/O parts of spxlpbase_real.hpp / spxlpbase_rational.hpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Optimization sense.</summary>
public enum SPxSense
{
    Maximize = 1,
    Minimize = -1,
}

/// <summary>
/// Saving LPs in a form suitable for SoPlex. An LP consists of a row set (lhs &lt;= Ax &lt;= rhs) and a column
/// set (bounds, objective) kept consistent. Note: as in SoPlex, the objective is internally stored as
/// maximization objective (MaxObj).
/// </summary>
public partial class SPxLPBase<R> where R : struct, INumber<R>
{
    /// <summary>row part (C++: base class LPRowSetBase)</summary>
    internal readonly LPRowSetBase<R> _rows;
    /// <summary>column part (C++: base class LPColSetBase)</summary>
    internal readonly LPColSetBase<R> _cols;

    /// <summary>optimization sense.</summary>
    private SPxSense _thesense;
    /// <summary>offset computed, e.g., in simplification step</summary>
    private R _offset;
    /// <summary>true, if scaling has been performed</summary>
    private bool _isScaled;
    /// <summary>points to the scaler if the lp has been scaled, to nullptr otherwise</summary>
    internal SPxScaler<R>? _lpScaler;

    /// <summary>message handler</summary>
    public SPxOut? spxout;

    protected Tolerances? _tolerances;

    public SPxLPBase()
    {
        _rows = new LPRowSetBase<R>();
        _cols = new LPColSetBase<R>();
        ClearLP();
    }

    /// <summary>Copy constructor.</summary>
    public SPxLPBase(SPxLPBase<R> old)
    {
        _rows = new LPRowSetBase<R>(old._rows);
        _cols = new LPColSetBase<R>(old._cols);
        _thesense = old._thesense;
        _offset = old._offset;
        _isScaled = old._isScaled;
        _lpScaler = old._lpScaler;
        spxout = old.spxout;
        _tolerances = old._tolerances;
    }

    /// <summary>Converting copy (e.g. Rational to Real).</summary>
    public static SPxLPBase<R> From<S>(SPxLPBase<S> old) where S : struct, INumber<S>
    {
        var lp = new SPxLPBase<R>();
        lp.AssignFrom(old);
        return lp;
    }

    /// <summary>Assignment operator.</summary>
    public SPxLPBase<R> Assign(SPxLPBase<R> old)
    {
        if (!ReferenceEquals(this, old))
        {
            _rows.Assign(old._rows);
            _cols.Assign(old._cols);
            _thesense = old._thesense;
            _offset = old._offset;
            _isScaled = old._isScaled;
            _lpScaler = old._lpScaler;
            spxout = old.spxout;
            _tolerances = old._tolerances;
        }
        return this;
    }

    /// <summary>Assignment operator converting the number type.</summary>
    public SPxLPBase<R> AssignFrom<S>(SPxLPBase<S> old) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
            return Assign(Unsafe.As<SPxLPBase<R>>(old));

        // C++ asserts old.lp_scaler == nullptr (SoPlex issue #161), but the assertion fails in C++ debug builds as
        // well when a persistently scaled real LP is synced into the rational LP (e.g. switching to exact solving
        // after a real solve). As in C++ release builds, the scaler is not copied.
        _rows.Assign(old._rows);
        _cols.Assign(old._cols);
        _thesense = old.SpxSense();
        _offset = R.CreateTruncating(old.ObjOffset());
        _isScaled = old.IsScaled;
        _tolerances = old.Tolerances;
        _lpScaler = null;
        spxout = old.spxout;
        return this;
    }

    // -------------------------------------------------------------------------------------------
    // Access
    // -------------------------------------------------------------------------------------------

    public void SetOutstream(SPxOut newOutstream) => spxout = newOutstream;

    /// <summary>returns current tolerances</summary>
    public Tolerances? Tolerances => _tolerances;

    /// <summary>set tolerances</summary>
    public virtual void SetTolerances(Tolerances? tolerances) => _tolerances = tolerances;

    /// <summary>Returns true if and only if the LP is scaled.</summary>
    public bool IsScaled => _isScaled;

    /// <summary>set whether the LP is scaled or not</summary>
    public void SetScalingInfo(bool scaled) => _isScaled = scaled;

    /// <summary>Returns number of rows in LP.</summary>
    public int NRows
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _rows.Num;
    }

    /// <summary>Returns number of columns in LP.</summary>
    public int NCols
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _cols.Num;
    }

    /// <summary>Returns number of nonzeros in LP.</summary>
    public int NNzos()
    {
        int n = 0;
        for (int i = 0; i < NCols; ++i)
            n += ColVector(i).Size;
        return n;
    }

    /// <summary>Gets <paramref name="i"/>'th row.</summary>
    public void GetRow(int i, LPRowBase<R> row)
    {
        row.Lhs = Lhs(i);
        row.Rhs = Rhs(i);
        row.Obj = RowObj(i);
        row.SetRowVector(RowVector(i));
    }

    /// <summary>Gets row with identifier <paramref name="id"/>.</summary>
    public void GetRow(SPxRowId id, LPRowBase<R> row) => GetRow(Number(id), row);

    /// <summary>Gets rows <paramref name="start"/>,... <paramref name="end"/>.</summary>
    public void GetRows(int start, int end, LPRowSetBase<R> set)
    {
        set.Clear();
        for (int i = start; i <= end; i++)
            set.Add(Lhs(i), RowVector(i), Rhs(i), RowObj(i));
    }

    /// <summary>Gets row vector of row <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SVectorBase<R> RowVector(int i) => _rows[i];

    /// <summary>Gets row vector of row with identifier <paramref name="id"/>.</summary>
    public SVectorBase<R> RowVector(SPxRowId id) => _rows[(DataKey)id];

    /// <summary>Returns right hand side vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public VectorBase<R> Rhs() => _rows.Rhs;

    /// <summary>Returns right hand side of row number <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R Rhs(int i) => _rows.Rhs[i];

    /// <summary>Returns right hand side of row with identifier <paramref name="id"/>.</summary>
    public R Rhs(SPxRowId id) => _rows.Rhs[_rows.Number(id)];

    /// <summary>Gets (internal and possibly scaled) right hand side vector.</summary>
    public void GetRhs(VectorBase<R> vec) => vec.Assign(_rows.Rhs);

    /// <summary>Returns left hand side vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public VectorBase<R> Lhs() => _rows.Lhs;

    /// <summary>Returns left hand side of row number <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R Lhs(int i) => _rows.Lhs[i];

    /// <summary>Returns left hand side of row with identifier <paramref name="id"/>.</summary>
    public R Lhs(SPxRowId id) => _rows.Lhs[_rows.Number(id)];

    /// <summary>Gets row objective function vector.</summary>
    public void GetRowObj(VectorBase<R> prowobj)
    {
        prowobj.Assign(_rows.Obj);
        if (SpxSense() == SPxSense.Minimize)
            prowobj.MulAssign(Num<R>.MinusOne);
    }

    public R RowObj(int i) => SpxSense() == SPxSense.Minimize ? -MaxRowObj(i) : MaxRowObj(i);

    public R RowObj(SPxRowId id) => SpxSense() == SPxSense.Minimize ? -MaxRowObj(id) : MaxRowObj(id);

    /// <summary>Returns row objective function vector after transformation to a maximization problem.</summary>
    public VectorBase<R> MaxRowObj() => _rows.Obj;

    public R MaxRowObj(int i) => _rows.Obj[i];

    public R MaxRowObj(SPxRowId id) => _rows.Obj[_rows.Number(id)];

    /// <summary>Returns the inequality type of the <paramref name="i"/>'th row.</summary>
    public LPRowType RowType(int i) => _rows.Type(i);

    /// <summary>Returns the inequality type of the row with identifier <paramref name="id"/>.</summary>
    public LPRowType RowType(SPxRowId id) => _rows.Type((DataKey)id);

    /// <summary>Gets <paramref name="i"/>'th column.</summary>
    public void GetCol(int i, LPColBase<R> col)
    {
        col.Upper = Upper(i);
        col.Lower = Lower(i);
        col.Obj = Obj(i);
        col.SetColVector(ColVector(i));
    }

    /// <summary>Gets column with identifier <paramref name="id"/>.</summary>
    public void GetCol(SPxColId id, LPColBase<R> col) => GetCol(Number(id), col);

    /// <summary>Gets columns <paramref name="start"/>, ..., <paramref name="end"/>.</summary>
    public void GetCols(int start, int end, LPColSetBase<R> set)
    {
        if (_isScaled)
        {
            var lpcol = new LPColBase<R>();
            for (int i = start; i <= end; i++)
            {
                GetCol(i, lpcol);
                set.Add(lpcol);
            }
        }
        else
        {
            set.Clear();
            for (int i = start; i <= end; i++)
                set.Add(Obj(i), Lower(i), ColVector(i), Upper(i));
        }
    }

    /// <summary>Returns column vector of column <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SVectorBase<R> ColVector(int i) => _cols[i];

    /// <summary>Returns column vector of column with identifier <paramref name="id"/>.</summary>
    public SVectorBase<R> ColVector(SPxColId id) => _cols[(DataKey)id];

    /// <summary>Gets objective vector.</summary>
    public void GetObj(VectorBase<R> pobj)
    {
        pobj.Assign(_cols.MaxObj);
        if (SpxSense() == SPxSense.Minimize)
            pobj.MulAssign(Num<R>.MinusOne);
    }

    /// <summary>Returns objective value of column <paramref name="i"/>.</summary>
    public R Obj(int i)
    {
        R res = MaxObj(i);
        if (SpxSense() == SPxSense.Minimize)
            res *= Num<R>.MinusOne;
        return res;
    }

    /// <summary>Returns objective value of column with identifier <paramref name="id"/>.</summary>
    public R Obj(SPxColId id) => Obj(Number(id));

    /// <summary>Returns objective vector for maximization problem.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public VectorBase<R> MaxObj() => _cols.MaxObj;

    /// <summary>Returns objective value of column <paramref name="i"/> for maximization problem.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R MaxObj(int i) => _cols.MaxObj[i];

    /// <summary>Returns objective value of column with identifier <paramref name="id"/> for maximization problem.</summary>
    public R MaxObj(SPxColId id) => MaxObj(Number(id));

    /// <summary>Returns upper bound vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public VectorBase<R> Upper() => _cols.Upper;

    /// <summary>Returns upper bound of column <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R Upper(int i) => _cols.Upper[i];

    /// <summary>Returns upper bound of column with identifier <paramref name="id"/>.</summary>
    public R Upper(SPxColId id) => _cols.Upper[_cols.Number(id)];

    /// <summary>Returns lower bound vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public VectorBase<R> Lower() => _cols.Lower;

    /// <summary>Returns lower bound of column <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R Lower(int i) => _cols.Lower[i];

    /// <summary>Returns lower bound of column with identifier <paramref name="id"/>.</summary>
    public R Lower(SPxColId id) => _cols.Lower[_cols.Number(id)];

    /// <summary>Returns the optimization sense.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SPxSense SpxSense() => _thesense;

    /// <summary>Returns the objective function value offset.</summary>
    public R ObjOffset() => _offset;

    /// <summary>Returns the row number of the row with identifier <paramref name="id"/>.</summary>
    public int Number(SPxRowId id) => _rows.Number(id);

    /// <summary>Returns the column number of the column with identifier <paramref name="id"/>.</summary>
    public int Number(SPxColId id) => _cols.Number(id);

    /// <summary>Returns the row or column number for identifier <paramref name="id"/>.</summary>
    public int Number(SPxId id) => id.Type == SPxId.IdType.ColId ? _cols.Number(id) : _rows.Number(id);

    /// <summary>Returns the row identifier for row <paramref name="id"/>.</summary>
    public bool Has(SPxRowId id) => _rows.Has(id);

    public bool Has(SPxColId id) => _cols.Has(id);

    public bool Has(SPxId id) => id.Type == SPxId.IdType.ColId ? _cols.Has(id) : _rows.Has(id);

    /// <summary>Returns the row identifier for row <paramref name="n"/>.</summary>
    public SPxRowId RId(int n) => new(_rows.Key(n));

    /// <summary>Returns the column identifier for column <paramref name="n"/>.</summary>
    public SPxColId CId(int n) => new(_cols.Key(n));

    // -------------------------------------------------------------------------------------------
    // Extension
    // -------------------------------------------------------------------------------------------

    public virtual void AddRow(LPRowBase<R> row, bool scale = false) => DoAddRow(row, scale);

    public virtual void AddRow(R lhsValue, SVectorBase<R> rowVec, R rhsValue, bool scale = false)
        => DoAddRow(lhsValue, rowVec, rhsValue, scale);

    /// <summary>Adds a row given by arrays (possibly of another number type).</summary>
    public void AddRow<S>(S lhsValue, ReadOnlySpan<S> rowValues, ReadOnlySpan<int> rowIndices, int rowSize, S rhsValue)
        where S : struct, INumber<S>
    {
        int idx = NRows;
        int oldColNumber = NCols;

        _rows.Add(out _, lhsValue, rowValues, rowIndices, rowSize, rhsValue);

        for (int j = rowSize - 1; j >= 0; --j)
        {
            S val = rowValues[j];
            int i = rowIndices[j];

            // create new columns if required
            if (i >= NCols)
            {
                var empty = new LPColBase<R>();
                for (int k = NCols; k <= i; ++k)
                    _cols.Add(empty);
            }

            Debug.Assert(i < NCols);
            _cols.Add2(i, 1, [idx], [val]);
        }

        AddedRows(1);
        AddedCols(NCols - oldColNumber);
    }

    public virtual void AddRow(out SPxRowId id, LPRowBase<R> row, bool scale = false)
    {
        AddRow(row, scale);
        id = RId(NRows - 1);
    }

    public virtual void AddRows(LPRowSetBase<R> pset, bool scale = false) => DoAddRows(pset, scale);

    /// <summary>Adds rows given in compressed row format (possibly of another number type).</summary>
    public void AddRows<S>(ReadOnlySpan<S> lhsValues, ReadOnlySpan<S> rowValues, ReadOnlySpan<int> rowIndices,
        ReadOnlySpan<int> rowStarts, ReadOnlySpan<int> rowLengths, int numRows, int numValues, ReadOnlySpan<S> rhsValues)
        where S : struct, INumber<S>
    {
        int i, j, k, idx;
        var newCols = new int[NCols];
        int oldRowNumber = NRows;
        int oldColNumber = NCols;

        _rows.MemRemax(oldRowNumber + numRows);

        for (i = 0; i < numRows; i++)
        {
            Debug.Assert(numValues <= 0 || rowStarts[i] + rowLengths[i] <= numValues);

            if (numValues <= 0)
                _rows.Add<S>(out _, lhsValues[i], ReadOnlySpan<S>.Empty, ReadOnlySpan<int>.Empty, 0, rhsValues[i]);
            else
                _rows.Add(out _, lhsValues[i], rowValues[rowStarts[i]..], rowIndices[rowStarts[i]..], rowLengths[i], rhsValues[i]);
        }

        // count additional nonzeros per column
        for (i = NCols - 1; i >= 0; --i)
            newCols[i] = 0;

        for (i = oldRowNumber; i < NRows; ++i)
        {
            SVectorBase<R> vec = RowVector(i);
            for (j = 0; j < vec.Size; ++j)
            {
                Debug.Assert(vec.Index(j) >= 0 && vec.Index(j) < oldColNumber);
                ++newCols[vec.Index(j)];
            }
        }

        // extend columns as required (backward because of memory efficiency reasons)
        for (i = NCols - 1; i >= 0; --i)
        {
            if (newCols[i] > 0)
            {
                int len = newCols[i] + ColVector(i).Size;
                _cols.Xtend(i, len);
                ColVectorW(i).SetSize(len);
            }
        }

        // insert new elements to column file
        for (i = NRows - 1; i >= oldRowNumber; --i)
        {
            SVectorBase<R> vec = RowVector(i);
            for (j = vec.Size - 1; j >= 0; --j)
            {
                k = vec.Index(j);
                SVectorBase<R> col = ColVectorW(k);
                idx = col.Size - newCols[k];
                Debug.Assert(newCols[k] > 0 && idx >= 0);
                newCols[k]--;
                col.Index(idx) = i;
                col.Value(idx) = vec.Value(j);
            }
        }

        Debug.Assert(numRows == NRows - oldRowNumber);
        AddedRows(NRows - oldRowNumber);
        AddedCols(NCols - oldColNumber);
    }

    public virtual void AddRows(Span<SPxRowId> id, LPRowSetBase<R> set, bool scale = false)
    {
        int i = NRows;
        AddRows(set, scale);
        for (int j = 0; i < NRows; ++i, ++j)
            id[j] = RId(i);
    }

    public virtual void AddCol(LPColBase<R> col, bool scale = false) => DoAddCol(col, scale);

    public virtual void AddCol(R objValue, R lowerValue, SVectorBase<R> colVec, R upperValue, bool scale = false)
        => DoAddCol(objValue, lowerValue, colVec, upperValue, scale);

    /// <summary>Adds a column given by arrays (possibly of another number type).</summary>
    public void AddCol<S>(S objValue, S lowerValue, ReadOnlySpan<S> colValues, ReadOnlySpan<int> colIndices, int colSize, S upperValue)
        where S : struct, INumber<S>
    {
        int idx = NCols;
        int oldRowNumber = NRows;

        _cols.Add(out _, objValue, lowerValue, colValues, colIndices, colSize, upperValue);

        if (_thesense != SPxSense.Maximize)
            _cols.MaxObj[idx] *= Num<R>.MinusOne;

        for (int j = colSize - 1; j >= 0; --j)
        {
            S val = colValues[j];
            int i = colIndices[j];

            // create new rows if required
            if (i >= NRows)
            {
                var empty = new LPRowBase<R>();
                for (int k = NRows; k <= i; ++k)
                    _rows.Add(empty);
            }

            Debug.Assert(i < NRows);
            _rows.Add2(i, 1, [idx], [val]);
        }

        AddedCols(1);
        AddedRows(NRows - oldRowNumber);
    }

    public virtual void AddCol(out SPxColId id, LPColBase<R> col, bool scale = false)
    {
        AddCol(col, scale);
        id = CId(NCols - 1);
    }

    public virtual void AddCols(LPColSetBase<R> pset, bool scale = false) => DoAddCols(pset, scale);

    /// <summary>Adds columns given in compressed column format (possibly of another number type).</summary>
    public void AddCols<S>(ReadOnlySpan<S> objValue, ReadOnlySpan<S> lowerValues, ReadOnlySpan<S> colValues,
        ReadOnlySpan<int> colIndices, ReadOnlySpan<int> colStarts, ReadOnlySpan<int> colLengths, int numCols,
        int numValues, ReadOnlySpan<S> upperValues)
        where S : struct, INumber<S>
    {
        int i, j, k, idx;
        var newRows = new int[NRows];
        int oldColNumber = NCols;
        int oldRowNumber = NRows;
        idx = NCols;

        _cols.MemRemax(oldColNumber + numCols);

        for (i = 0; i < numCols; i++)
        {
            Debug.Assert(numValues <= 0 || colStarts[i] + colLengths[i] <= numValues);

            if (numValues <= 0)
                _cols.Add<S>(out _, objValue[i], lowerValues[i], ReadOnlySpan<S>.Empty, ReadOnlySpan<int>.Empty, 0, upperValues[i]);
            else
                _cols.Add(out _, objValue[i], lowerValues[i], colValues[colStarts[i]..], colIndices[colStarts[i]..], colLengths[i], upperValues[i]);

            if (_thesense != SPxSense.Maximize)
                _cols.MaxObj[idx + i] *= Num<R>.MinusOne;
        }

        // count additional nonzeros per row
        for (i = NRows - 1; i >= 0; --i)
            newRows[i] = 0;

        for (i = oldColNumber; i < NCols; ++i)
        {
            SVectorBase<R> vec = ColVector(i);
            for (j = 0; j < vec.Size; ++j)
            {
                Debug.Assert(vec.Index(j) >= 0 && vec.Index(j) < oldRowNumber);
                ++newRows[vec.Index(j)];
            }
        }

        // extend rows as required
        for (i = NRows - 1; i >= 0; --i)
        {
            if (newRows[i] > 0)
            {
                int len = newRows[i] + RowVector(i).Size;
                _rows.Xtend(i, len);
                RowVectorW(i).SetSize(len);
            }
        }

        // insert new elements to row file
        for (i = NCols - 1; i >= oldColNumber; --i)
        {
            SVectorBase<R> vec = ColVector(i);
            for (j = vec.Size - 1; j >= 0; --j)
            {
                k = vec.Index(j);
                SVectorBase<R> row = RowVectorW(k);
                idx = row.Size - newRows[k];
                Debug.Assert(newRows[k] > 0 && idx >= 0);
                newRows[k]--;
                row.Index(idx) = i;
                row.Value(idx) = vec.Value(j);
            }
        }

        Debug.Assert(numCols == NCols - oldColNumber);
        AddedCols(NCols - oldColNumber);
        AddedRows(NRows - oldRowNumber);
    }

    public virtual void AddCols(Span<SPxColId> id, LPColSetBase<R> set, bool scale = false)
    {
        int i = NCols;
        AddCols(set, scale);
        for (int j = 0; i < NCols; ++i, ++j)
            id[j] = CId(i);
    }

    // -------------------------------------------------------------------------------------------
    // Shrinking
    // -------------------------------------------------------------------------------------------

    /// <summary>Removes <paramref name="i"/>'th row.</summary>
    public virtual void RemoveRow(int i)
    {
        if (i < 0)
            return;
        DoRemoveRow(i);
    }

    /// <summary>Removes row with identifier <paramref name="id"/>.</summary>
    public virtual void RemoveRow(SPxRowId id) => RemoveRow(Number(id));

    /// <summary>Removes multiple rows: all rows with perm[i] &lt; 0; afterwards perm holds the new row numbers.</summary>
    public virtual void RemoveRows(Span<int> perm) => DoRemoveRows(perm);

    /// <summary>Removes <paramref name="n"/> rows with identifiers <paramref name="id"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void RemoveRows(ReadOnlySpan<SPxRowId> id, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            RemoveRows(id, n, new int[NRows]);
            return;
        }

        for (int i = NRows - 1; i >= 0; --i)
            perm[i] = i;

        while (n-- > 0)
            perm[Number(id[n])] = -1;

        RemoveRows(perm);
    }

    /// <summary>Removes <paramref name="n"/> rows with numbers <paramref name="nums"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void RemoveRows(ReadOnlySpan<int> nums, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            RemoveRows(nums, n, new int[NRows]);
            return;
        }

        for (int i = NRows - 1; i >= 0; --i)
            perm[i] = i;

        while (n-- > 0)
            perm[nums[n]] = -1;

        RemoveRows(perm);
    }

    /// <summary>Removes rows from <paramref name="start"/> to <paramref name="end"/> (including both).</summary>
    public virtual void RemoveRowRange(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            int i = end - start + 1;
            var p = new int[i];
            while (--i >= 0)
                p[i] = start + i;
            RemoveRows((ReadOnlySpan<int>)p, end - start + 1);
            return;
        }

        int k;
        for (k = 0; k < start; ++k)
            perm[k] = k;
        for (; k <= end; ++k)
            perm[k] = -1;
        for (; k < NRows; ++k)
            perm[k] = k;

        RemoveRows(perm);
    }

    /// <summary>Removes <paramref name="i"/>'th column.</summary>
    public virtual void RemoveCol(int i)
    {
        if (i < 0)
            return;
        DoRemoveCol(i);
    }

    /// <summary>Removes column with identifier <paramref name="id"/>.</summary>
    public virtual void RemoveCol(SPxColId id) => RemoveCol(Number(id));

    /// <summary>Removes multiple columns: all with perm[i] &lt; 0; afterwards perm holds the new column numbers.</summary>
    public virtual void RemoveCols(Span<int> perm) => DoRemoveCols(perm);

    /// <summary>Removes <paramref name="n"/> columns with identifiers <paramref name="id"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void RemoveCols(ReadOnlySpan<SPxColId> id, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            RemoveCols(id, n, new int[NCols]);
            return;
        }

        for (int i = NCols - 1; i >= 0; --i)
            perm[i] = i;

        while (n-- > 0)
            perm[Number(id[n])] = -1;

        RemoveCols(perm);
    }

    /// <summary>Removes <paramref name="n"/> columns with numbers <paramref name="nums"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void RemoveCols(ReadOnlySpan<int> nums, int n, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            RemoveCols(nums, n, new int[NCols]);
            return;
        }

        for (int i = NCols - 1; i >= 0; --i)
            perm[i] = i;

        while (n-- > 0)
            perm[nums[n]] = -1;

        RemoveCols(perm);
    }

    /// <summary>Removes columns from <paramref name="start"/> to <paramref name="end"/> (including both).</summary>
    public virtual void RemoveColRange(int start, int end, Span<int> perm = default)
    {
        if (perm.IsEmpty)
        {
            int i = end - start + 1;
            var p = new int[i];
            while (--i >= 0)
                p[i] = start + i;
            RemoveCols((ReadOnlySpan<int>)p, end - start + 1);
            return;
        }

        int k;
        for (k = 0; k < start; ++k)
            perm[k] = k;
        for (; k <= end; ++k)
            perm[k] = -1;
        for (; k < NCols; ++k)
            perm[k] = k;

        RemoveCols(perm);
    }

    /// <summary>clears the LP.</summary>
    public virtual void Clear() => ClearLP();

    private void ClearLP()
    {
        _rows.Clear();
        _cols.Clear();
        _thesense = SPxSense.Maximize;
        _offset = R.Zero;
        _isScaled = false;
        _lpScaler = null;
        _cols._scaleExpSize = 0;
        _rows._scaleExpSize = 0;
    }

    // -------------------------------------------------------------------------------------------
    // Statistics
    // -------------------------------------------------------------------------------------------

    /// <summary>prints problem statistics</summary>
    public void PrintProblemStatistics(OStream os)
    {
        int countLower = 0;
        int countUpper = 0;
        int countBoxed = 0;
        int countFreeCol = 0;

        int countEqual = 0;
        int countLhs = 0;
        int countRhs = 0;
        int countRanged = 0;
        int countFreeRow = 0;

        for (int i = 0; i < NCols; i++)
        {
            bool hasLower = false;
            bool hasUpper = false;

            if (Lower(i) > Num<R>.MinusInfinity)
            {
                countLower++;
                hasLower = true;
            }

            if (Upper(i) < Num<R>.Infinity)
            {
                countUpper++;
                hasUpper = true;
            }

            if (hasUpper && hasLower)
            {
                countBoxed++;
                countLower--;
                countUpper--;
            }

            if (!hasUpper && !hasLower)
                countFreeCol++;
        }

        for (int i = 0; i < NRows; i++)
        {
            bool hasRhs = false;
            bool hasLhs = false;

            if (Lhs(i) > Num<R>.MinusInfinity)
            {
                countLhs++;
                hasLhs = true;
            }

            if (Rhs(i) < Num<R>.Infinity)
            {
                countRhs++;
                hasRhs = true;
            }

            if (hasRhs && hasLhs)
            {
                if (Spx.EQ(Lhs(i), Rhs(i), Num<R>.From(_tolerances!.Epsilon)))
                    countEqual++;
                else
                    countRanged++;

                countLhs--;
                countRhs--;
            }

            if (!hasRhs && !hasLhs)
                countFreeRow++;
        }

        SPxOut.SetFixed(os);
        os.Write("  Columns           : ").Write(NCols).Write("\n")
          .Write("              boxed : ").Write(countBoxed).Write("\n")
          .Write("        lower bound : ").Write(countLower).Write("\n")
          .Write("        upper bound : ").Write(countUpper).Write("\n")
          .Write("               free : ").Write(countFreeCol).Write("\n")
          .Write("  Rows              : ").Write(NRows).Write("\n")
          .Write("              equal : ").Write(countEqual).Write("\n")
          .Write("             ranged : ").Write(countRanged).Write("\n")
          .Write("                lhs : ").Write(countLhs).Write("\n")
          .Write("                rhs : ").Write(countRhs).Write("\n")
          .Write("               free : ").Write(countFreeRow).Write("\n")
          .Write("  Nonzeros          : ").Write(NNzos()).Write("\n")
          .Write("         per column : ").Write(R.CreateTruncating(NNzos()) / R.CreateTruncating(NCols)).Write("\n")
          .Write("            per row : ").Write(R.CreateTruncating(NNzos()) / R.CreateTruncating(NRows)).Write("\n")
          .Write("           sparsity : ").Write(R.CreateTruncating(NNzos()) / R.CreateTruncating(NCols) / R.CreateTruncating(NRows)).Write("\n")
          .Write("    min. abs. value : ").Write(MinAbsNzo()).Write("\n")
          .Write("    max. abs. value : ").Write(MaxAbsNzo()).Write("\n");
    }

    // -------------------------------------------------------------------------------------------
    // Manipulation
    // -------------------------------------------------------------------------------------------

    /// <summary>Changes objective vector to <paramref name="newObj"/>.</summary>
    public virtual void ChangeObj(VectorBase<R> newObj, bool scale = false)
    {
        ChangeMaxObj(newObj, scale);
        if (SpxSense() == SPxSense.Minimize)
            _cols.MaxObj.MulAssign(Num<R>.MinusOne);
    }

    /// <summary>Changes <paramref name="i"/>'th objective vector element to <paramref name="newVal"/>.</summary>
    public virtual void ChangeObj(int i, R newVal, bool scale = false)
    {
        ChangeMaxObj(i, newVal, scale);
        if (SpxSense() == SPxSense.Minimize)
            _cols.MaxObj[i] *= Num<R>.MinusOne;
    }

    /// <summary>changes <paramref name="i"/>'th objective vector element (value of another number type).</summary>
    public void ChangeObjValue<S>(int i, S newVal) where S : struct, INumber<S>
    {
        _cols.MaxObj[i] = R.CreateTruncating(newVal);
        if (SpxSense() == SPxSense.Minimize)
            _cols.MaxObj[i] *= Num<R>.MinusOne;
    }

    public virtual void ChangeObj(SPxColId id, R newVal, bool scale = false) => ChangeObj(Number(id), newVal, scale);

    /// <summary>Changes objective vector to <paramref name="newObj"/> (maximization form).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ChangeMaxObj(VectorBase<R> newObj, bool scale = false)
    {
        Debug.Assert(MaxObj().Dim == newObj.Dim);
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            for (int i = 0; i < MaxObj().Dim; i++)
                _cols.MaxObj[i] = _lpScaler!.ScaleObj(this, i, newObj[i]);
        }
        else
            _cols.MaxObj.Assign(newObj);
    }

    /// <summary>Changes <paramref name="i"/>'th objective vector element to <paramref name="newVal"/> (maximization form).</summary>
    public virtual void ChangeMaxObj(int i, R newVal, bool scale = false)
    {
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            _cols.MaxObj[i] = _lpScaler!.ScaleObj(this, i, newVal);
        }
        else
            _cols.MaxObj[i] = newVal;
    }

    /// <summary>changes <paramref name="i"/>'th objective vector element (maximization form, another number type).</summary>
    public void ChangeMaxObjValue<S>(int i, S newVal) where S : struct, INumber<S>
        => _cols.MaxObj[i] = R.CreateTruncating(newVal);

    public virtual void ChangeMaxObj(SPxColId id, R newVal, bool scale = false) => ChangeMaxObj(Number(id), newVal, scale);

    /// <summary>Changes vector of lower bounds to <paramref name="newLower"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ChangeLower(VectorBase<R> newLower, bool scale = false)
    {
        Debug.Assert(Lower().Dim == newLower.Dim);
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            for (int i = 0; i < Lower().Dim; i++)
                _cols.Lower[i] = _lpScaler!.ScaleLower(this, i, newLower[i]);
        }
        else
            _cols.Lower.Assign(newLower);
    }

    /// <summary>changes <paramref name="i"/>'th lower bound to <paramref name="newLower"/>.</summary>
    public virtual void ChangeLower(int i, R newLower, bool scale = false)
    {
        if (scale && newLower > Num<R>.MinusInfinity)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            _cols.Lower[i] = _lpScaler!.ScaleLower(this, i, newLower);
        }
        else
            _cols.Lower[i] = newLower;
    }

    /// <summary>changes <paramref name="i"/>'th lower bound (another number type).</summary>
    public void ChangeLowerValue<S>(int i, S newLower) where S : struct, INumber<S>
        => _cols.Lower[i] = R.CreateTruncating(newLower);

    public virtual void ChangeLower(SPxColId id, R newLower, bool scale = false) => ChangeLower(Number(id), newLower, scale);

    /// <summary>Changes vector of upper bounds to <paramref name="newUpper"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ChangeUpper(VectorBase<R> newUpper, bool scale = false)
    {
        Debug.Assert(Upper().Dim == newUpper.Dim);
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            for (int i = 0; i < Upper().Dim; i++)
                _cols.Upper[i] = _lpScaler!.ScaleUpper(this, i, newUpper[i]);
        }
        else
            _cols.Upper.Assign(newUpper);
    }

    /// <summary>Changes <paramref name="i"/>'th upper bound to <paramref name="newUpper"/>.</summary>
    public virtual void ChangeUpper(int i, R newUpper, bool scale = false)
    {
        if (scale && newUpper < Num<R>.Infinity)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            _cols.Upper[i] = _lpScaler!.ScaleUpper(this, i, newUpper);
        }
        else
            _cols.Upper[i] = newUpper;
    }

    /// <summary>changes <paramref name="i"/>'th upper bound (another number type).</summary>
    public void ChangeUpperValue<S>(int i, S newUpper) where S : struct, INumber<S>
        => _cols.Upper[i] = R.CreateTruncating(newUpper);

    public virtual void ChangeUpper(SPxColId id, R newUpper, bool scale = false) => ChangeUpper(Number(id), newUpper, scale);

    /// <summary>Changes variable bounds to <paramref name="newLower"/> and <paramref name="newUpper"/>.</summary>
    public virtual void ChangeBounds(VectorBase<R> newLower, VectorBase<R> newUpper, bool scale = false)
    {
        ChangeLower(newLower, scale);
        ChangeUpper(newUpper, scale);
    }

    /// <summary>Changes bounds of column <paramref name="i"/>.</summary>
    public virtual void ChangeBounds(int i, R newLower, R newUpper, bool scale = false)
    {
        ChangeLower(i, newLower, scale);
        ChangeUpper(i, newUpper, scale);
    }

    /// <summary>Changes bounds of column <paramref name="i"/> (another number type).</summary>
    public void ChangeBoundsValue<S>(int i, S newLower, S newUpper) where S : struct, INumber<S>
    {
        _cols.Lower[i] = R.CreateTruncating(newLower);
        _cols.Upper[i] = R.CreateTruncating(newUpper);
    }

    public virtual void ChangeBounds(SPxColId id, R newLower, R newUpper, bool scale = false)
        => ChangeBounds(Number(id), newLower, newUpper, scale);

    /// <summary>Changes left hand side vector for constraints to <paramref name="newLhs"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ChangeLhs(VectorBase<R> newLhs, bool scale = false)
    {
        Debug.Assert(Lhs().Dim == newLhs.Dim);
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            for (int i = 0; i < Lhs().Dim; i++)
                _rows.Lhs[i] = _lpScaler!.ScaleLhs(this, i, newLhs[i]);
        }
        else
            _rows.Lhs.Assign(newLhs);
    }

    /// <summary>Changes <paramref name="i"/>'th left hand side value to <paramref name="newLhs"/>.</summary>
    public virtual void ChangeLhs(int i, R newLhs, bool scale = false)
    {
        if (scale && newLhs > Num<R>.MinusInfinity)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            _rows.Lhs[i] = _lpScaler!.ScaleLhs(this, i, newLhs);
        }
        else
            _rows.Lhs[i] = newLhs;
    }

    /// <summary>Changes <paramref name="i"/>'th left hand side value (another number type).</summary>
    public void ChangeLhsValue<S>(int i, S newLhs) where S : struct, INumber<S>
        => _rows.Lhs[i] = R.CreateTruncating(newLhs);

    public virtual void ChangeLhs(SPxRowId id, R newLhs, bool scale = false) => ChangeLhs(Number(id), newLhs, scale);

    /// <summary>Changes right hand side vector for constraints to <paramref name="newRhs"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ChangeRhs(VectorBase<R> newRhs, bool scale = false)
    {
        Debug.Assert(Rhs().Dim == newRhs.Dim);
        if (scale)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            for (int i = 0; i < Rhs().Dim; i++)
                _rows.Rhs[i] = _lpScaler!.ScaleRhs(this, i, newRhs[i]);
        }
        else
            _rows.Rhs.Assign(newRhs);
    }

    /// <summary>Changes <paramref name="i"/>'th right hand side value to <paramref name="newRhs"/>.</summary>
    public virtual void ChangeRhs(int i, R newRhs, bool scale = false)
    {
        if (scale && newRhs < Num<R>.Infinity)
        {
            Debug.Assert(_isScaled && _lpScaler != null);
            _rows.Rhs[i] = _lpScaler!.ScaleRhs(this, i, newRhs);
        }
        else
            _rows.Rhs[i] = newRhs;
    }

    public virtual void ChangeRhs(SPxRowId id, R newRhs, bool scale = false) => ChangeRhs(Number(id), newRhs, scale);

    /// <summary>Changes left and right hand side vectors.</summary>
    public virtual void ChangeRange(VectorBase<R> newLhs, VectorBase<R> newRhs, bool scale = false)
    {
        ChangeLhs(newLhs, scale);
        ChangeRhs(newRhs, scale);
    }

    /// <summary>Changes left and right hand side of row <paramref name="i"/>.</summary>
    public virtual void ChangeRange(int i, R newLhs, R newRhs, bool scale = false)
    {
        ChangeLhs(i, newLhs, scale);
        ChangeRhs(i, newRhs, scale);
    }

    /// <summary>Changes left and right hand side of row <paramref name="i"/> (another number type).</summary>
    public void ChangeRangeValue<S>(int i, S newLhs, S newRhs) where S : struct, INumber<S>
    {
        _rows.Lhs[i] = R.CreateTruncating(newLhs);
        _rows.Rhs[i] = R.CreateTruncating(newRhs);
    }

    public virtual void ChangeRange(SPxRowId id, R newLhs, R newRhs, bool scale = false)
        => ChangeRange(Number(id), newLhs, newRhs, scale);

    /// <summary>Changes row objective function vector to <paramref name="newRowObj"/>.</summary>
    public virtual void ChangeRowObj(VectorBase<R> newRowObj, bool scale = false)
    {
        Debug.Assert(MaxRowObj().Dim == newRowObj.Dim);
        _rows.Obj.Assign(newRowObj);
        if (SpxSense() == SPxSense.Minimize)
            _rows.Obj.MulAssign(Num<R>.MinusOne);
    }

    /// <summary>Changes <paramref name="i"/>'th row objective function value to <paramref name="newRowObj"/>.</summary>
    public virtual void ChangeRowObj(int i, R newRowObj, bool scale = false)
    {
        _rows.Obj[i] = newRowObj;
        if (SpxSense() == SPxSense.Minimize)
            _rows.Obj[i] *= Num<R>.MinusOne;
    }

    public virtual void ChangeRowObj(SPxRowId id, R newRowObj, bool scale = false) => ChangeRowObj(Number(id), newRowObj, scale);

    /// <summary>Clears row objective function values for all rows.</summary>
    public virtual void ClearRowObjs() => _rows.Obj.Clear();

    /// <summary>Replaces <paramref name="n"/>'th row of LP.</summary>
    public virtual void ChangeRow(int n, LPRowBase<R> newRow, bool scale = false)
    {
        if (n < 0)
            return;

        int j;
        SVectorBase<R> row = RowVectorW(n);

        for (j = row.Size - 1; j >= 0; --j)
        {
            SVectorBase<R> col = ColVectorW(row.Index(j));
            int position = col.Pos(n);
            Debug.Assert(position != -1);
            if (position >= 0)
                col.Remove(position);
        }

        row.Clear();

        ChangeLhs(n, newRow.Lhs, scale);
        ChangeRhs(n, newRow.Rhs, scale);
        ChangeRowObj(n, newRow.Obj, scale);

        SVectorBase<R> newrow = newRow.RowVector;

        for (j = newrow.Size - 1; j >= 0; --j)
        {
            int idx = newrow.Index(j);
            R val = newrow.Value(j);

            if (scale)
                val = Spx.Ldexp(val, _rows._scaleExp[n] + _cols._scaleExp[idx]);

            _rows.Add2(n, 1, [idx], [val]);
            _cols.Add2(idx, 1, [n], [val]);
        }
    }

    public virtual void ChangeRow(SPxRowId id, LPRowBase<R> newRow, bool scale = false) => ChangeRow(Number(id), newRow, scale);

    /// <summary>Replaces <paramref name="n"/>'th column of LP.</summary>
    public virtual void ChangeCol(int n, LPColBase<R> newCol, bool scale = false)
    {
        if (n < 0)
            return;

        int j;
        SVectorBase<R> col = ColVectorW(n);

        for (j = col.Size - 1; j >= 0; --j)
        {
            SVectorBase<R> row = RowVectorW(col.Index(j));
            int position = row.Pos(n);
            Debug.Assert(position != -1);
            if (position >= 0)
                row.Remove(position);
        }

        col.Clear();

        ChangeUpper(n, newCol.Upper, scale);
        ChangeLower(n, newCol.Lower, scale);
        ChangeObj(n, newCol.Obj, scale);

        SVectorBase<R> newcol = newCol.ColVector;

        for (j = newcol.Size - 1; j >= 0; --j)
        {
            int idx = newcol.Index(j);
            R val = newcol.Value(j);

            if (scale)
                val = Spx.Ldexp(val, _cols._scaleExp[n] + _rows._scaleExp[idx]);

            _cols.Add2(n, 1, [idx], [val]);
            _rows.Add2(idx, 1, [n], [val]);
        }
    }

    public virtual void ChangeCol(SPxColId id, LPColBase<R> newCol, bool scale = false) => ChangeCol(Number(id), newCol, scale);

    /// <summary>Changes LP element (<paramref name="i"/>, <paramref name="j"/>) to <paramref name="val"/>.</summary>
    public virtual void ChangeElement(int i, int j, R val, bool scale = false)
    {
        if (i < 0 || j < 0)
            return;

        SVectorBase<R> row = RowVectorW(i);
        SVectorBase<R> col = ColVectorW(j);

        R newVal = R.Zero;

        if (Spx.IsNotZero(val, Num<R>.From(_tolerances!.Epsilon)))
        {
            if (scale)
            {
                Debug.Assert(_isScaled && _lpScaler != null);
                newVal = _lpScaler!.ScaleElement(this, i, j, val);
            }
            else
                newVal = val;
        }

        ChangeElementInternal(i, j, row, col, newVal);
    }

    private void ChangeElementInternal(int i, int j, SVectorBase<R> row, SVectorBase<R> col, R newVal)
    {
        if (newVal != R.Zero)
        {
            if (row.Pos(j) >= 0 && col.Pos(i) >= 0)
            {
                row.Value(row.Pos(j)) = newVal;
                col.Value(col.Pos(i)) = newVal;
            }
            else
            {
                _rows.Add2(i, 1, [j], [newVal]);
                _cols.Add2(j, 1, [i], [newVal]);
            }
        }
        else if (row.Pos(j) >= 0 && col.Pos(i) >= 0)
        {
            row.Remove(row.Pos(j));
            col.Remove(col.Pos(i));
        }
    }

    /// <summary>Changes LP element (<paramref name="i"/>, <paramref name="j"/>) (value of another number type).</summary>
    public void ChangeElementValue<S>(int i, int j, S val) where S : struct, INumber<S>
    {
        if (i < 0 || j < 0)
            return;
        ChangeElementInternal(i, j, RowVectorW(i), ColVectorW(j), R.CreateTruncating(val));
    }

    public virtual void ChangeElement(SPxRowId rid, SPxColId cid, R val, bool scale = false)
        => ChangeElement(Number(rid), Number(cid), val, scale);

    /// <summary>Changes optimization sense to <paramref name="sns"/>.</summary>
    public virtual void ChangeSense(SPxSense sns)
    {
        if (sns != _thesense)
        {
            _cols.MaxObj.MulAssign(Num<R>.MinusOne);
            _rows.Obj.MulAssign(Num<R>.MinusOne);
        }
        _thesense = sns;
    }

    public void ChangeObjOffset(R o) => _offset = o;

    // -------------------------------------------------------------------------------------------
    // Activities
    // -------------------------------------------------------------------------------------------

    /// <summary>Computes activity of the rows for a given primal vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ComputePrimalActivity(VectorBase<R> primal, VectorBase<R> activity, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (primal.Dim != ncols)
            throw new SPxInternalCodeException("XSPXLP01 Primal vector for computing row activity has wrong dimension");

        if (activity.Dim != nrows)
            throw new SPxInternalCodeException("XSPXLP02 Activity vector computing row activity has wrong dimension");

        int c;
        for (c = 0; c < ncols; ++c)
        {
            if (primal[c] != R.Zero)
                break;
        }

        if (c >= ncols)
        {
            activity.Clear();
            return;
        }

        if (UseUnscaled(unscaled))
        {
            var tmp = new DSVectorBase<R>(nrows);
            _lpScaler!.GetColUnscaled(this, c, tmp);
            activity.Assign(tmp);
            activity.MulAssign(primal[c]);
            ++c;

            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                {
                    _lpScaler.GetColUnscaled(this, c, tmp);
                    activity.MultAdd(primal[c], tmp);
                }
            }
        }
        else
        {
            activity.Assign(ColVector(c));
            activity.MulAssign(primal[c]);
            ++c;

            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                    activity.MultAdd(primal[c], ColVector(c));
            }
        }
    }

    /// <summary>Computes activity of a single row for a given primal vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual R ComputePrimalActivity(int i, VectorBase<R> primal, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (primal.Dim != ncols)
            throw new SPxInternalCodeException("XSPXLP03 Primal vector for computing row activity has wrong dimension");

        if (i < 0 || i >= nrows)
            throw new SPxInternalCodeException("XSPXLP04 Dual index out of row range");

        int c;
        for (c = 0; c < ncols; ++c)
        {
            if (primal[c] != R.Zero)
                break;
        }

        if (c >= ncols)
            return R.Zero;

        R activity;

        if (UseUnscaled(unscaled))
        {
            activity = primal[c] * _lpScaler!.GetCoefUnscaled(this, i, c);
            ++c;
            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                    activity += primal[c] * _lpScaler.GetCoefUnscaled(this, i, c);
            }
        }
        else
        {
            activity = primal[c] * ColVector(c)[i];
            ++c;
            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                    activity += primal[c] * ColVector(c)[i];
            }
        }

        return activity;
    }

    /// <summary>Computes activity of the rows <paramref name="ids"/> for a given primal vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ComputePrimalActivity(IReadOnlyList<int> ids, VectorBase<R> primal, VectorBase<R> activity, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (primal.Dim != ncols)
            throw new SPxInternalCodeException("XSPXLP05 Primal vector for computing row activity has wrong dimension");

        if (activity.Dim != nrows)
            throw new SPxInternalCodeException("XSPXLP06 Activity vector computing row activity has wrong dimension");

        int c;
        for (c = 0; c < ncols; ++c)
        {
            if (primal[c] != R.Zero)
                break;
        }

        if (c >= ncols)
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= nrows)
                    throw new SPxInternalCodeException("XSPXLP07 Dual index out of row range");
                activity[i] = R.Zero;
            }
            return;
        }

        if (UseUnscaled(unscaled))
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= nrows)
                    throw new SPxInternalCodeException("XSPXLP08 Dual index out of row range");
                activity[i] = primal[c] * _lpScaler!.GetCoefUnscaled(this, i, c);
            }
            ++c;
            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                {
                    foreach (int i in ids)
                        activity[i] += primal[c] * _lpScaler!.GetCoefUnscaled(this, i, c);
                }
            }
        }
        else
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= nrows)
                    throw new SPxInternalCodeException("XSPXLP09 Dual index out of row range");
                activity[i] = primal[c] * ColVector(c)[i];
            }
            ++c;
            for (; c < ncols; ++c)
            {
                if (primal[c] != R.Zero)
                {
                    foreach (int i in ids)
                        activity[i] += primal[c] * ColVector(c)[i];
                }
            }
        }
    }

    /// <summary>Updates activity of the rows for a given primal vector; activity does not need to be zero.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void AddPrimalActivity(SVectorBase<R> primal, VectorBase<R> activity)
    {
        if (activity.Dim != NRows)
            throw new SPxInternalCodeException("XSPXLP03 Activity vector computing row activity has wrong dimension");

        for (int i = primal.Size - 1; i >= 0; i--)
        {
            Debug.Assert(primal.Index(i) >= 0 && primal.Index(i) < NCols);
            activity.MultAdd(primal.Value(i), ColVector(primal.Index(i)));
        }
    }

    /// <summary>Computes "dual" activity of the columns for a given dual vector, i.e., y^T A.</summary>
    public virtual void ComputeDualActivity(VectorBase<R> dual, VectorBase<R> activity, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (dual.Dim != nrows)
            throw new SPxInternalCodeException("XSPXLP10 Dual vector for computing dual activity has wrong dimension");

        if (activity.Dim != ncols)
            throw new SPxInternalCodeException("XSPXLP11 Activity vector computing dual activity has wrong dimension");

        int r;
        for (r = 0; r < nrows; ++r)
        {
            if (dual[r] != R.Zero)
                break;
        }

        if (r >= nrows)
        {
            activity.Clear();
            return;
        }

        if (UseUnscaled(unscaled))
        {
            var tmp = new DSVectorBase<R>(ncols);
            _lpScaler!.GetRowUnscaled(this, r, tmp);
            activity.Assign(tmp);
            activity.MulAssign(dual[r]);
            ++r;

            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                {
                    _lpScaler.GetRowUnscaled(this, r, tmp);
                    activity.MultAdd(dual[r], tmp);
                }
            }
        }
        else
        {
            activity.Assign(RowVector(r));
            activity.MulAssign(dual[r]);
            ++r;

            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                    activity.MultAdd(dual[r], RowVector(r));
            }
        }
    }

    /// <summary>Computes "dual" activity for a single column i, i.e., y^T A_i.</summary>
    public virtual R ComputeDualActivity(int i, VectorBase<R> dual, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (dual.Dim != nrows)
            throw new SPxInternalCodeException("XSPXLP12 Dual vector for computing dual activity has wrong dimension");

        if (i < 0 || i >= ncols)
            throw new SPxInternalCodeException("XSPXLP13 Primal index out of column range");

        int r;
        for (r = 0; r < nrows; ++r)
        {
            if (dual[r] != R.Zero)
                break;
        }

        if (r >= nrows)
            return R.Zero;

        R activity;

        if (UseUnscaled(unscaled))
        {
            activity = dual[r] * _lpScaler!.GetCoefUnscaled(this, r, i);
            ++r;
            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                    activity += dual[r] * _lpScaler.GetCoefUnscaled(this, r, i);
            }
        }
        else
        {
            activity = dual[r] * RowVector(r)[i];
            ++r;
            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                    activity += dual[r] * RowVector(r)[i];
            }
        }

        return activity;
    }

    /// <summary>Computes "dual" activity for the columns <paramref name="ids"/>.</summary>
    public virtual void ComputeDualActivity(IReadOnlyList<int> ids, VectorBase<R> dual, VectorBase<R> activity, bool unscaled = true)
    {
        int ncols = NCols;
        int nrows = NRows;

        if (dual.Dim != nrows)
            throw new SPxInternalCodeException("XSPXLP14 Dual vector for computing dual activity has wrong dimension");

        if (activity.Dim != ncols)
            throw new SPxInternalCodeException("XSPXLP15 Activity vector computing dual activity has wrong dimension");

        int r;
        for (r = 0; r < nrows; ++r)
        {
            if (dual[r] != R.Zero)
                break;
        }

        if (r >= nrows)
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= ncols)
                    throw new SPxInternalCodeException("XSPXLP16 Primal index out of column range");
                activity[i] = R.Zero;
            }
            return;
        }

        if (UseUnscaled(unscaled))
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= ncols)
                    throw new SPxInternalCodeException("XSPXLP17 Primal index out of column range");
                activity[i] = dual[r] * _lpScaler!.GetCoefUnscaled(this, r, i);
            }
            ++r;
            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                {
                    foreach (int i in ids)
                        activity[i] += dual[r] * _lpScaler!.GetCoefUnscaled(this, r, i);
                }
            }
        }
        else
        {
            foreach (int i in ids)
            {
                if (i < 0 || i >= ncols)
                    throw new SPxInternalCodeException("XSPXLP18 Primal index out of column range");
                activity[i] = dual[r] * RowVector(r)[i];
            }
            ++r;
            for (; r < nrows; ++r)
            {
                if (dual[r] != R.Zero)
                {
                    foreach (int i in ids)
                        activity[i] += dual[r] * RowVector(r)[i];
                }
            }
        }
    }

    /// <summary>Updates "dual" activity of the columns for a given sparse dual vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void AddDualActivity(SVectorBase<R> dual, VectorBase<R> activity)
    {
        if (activity.Dim != NCols)
            throw new SPxInternalCodeException("XSPXLP04 Activity vector computing dual activity has wrong dimension");

        for (int i = dual.Size - 1; i >= 0; i--)
        {
            Debug.Assert(dual.Index(i) >= 0 && dual.Index(i) < NRows);
            activity.MultAdd(dual.Value(i), RowVector(dual.Index(i)));
        }
    }

    /// <summary>Updates "dual" activity of the columns for a given dense dual vector (activity -= y^T A).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void SubDualActivity(VectorBase<R> dual, VectorBase<R> activity)
    {
        if (dual.Dim != NRows)
            throw new SPxInternalCodeException("XSPXLP02 Dual vector for computing dual activity has wrong dimension");

        if (activity.Dim != NCols)
            throw new SPxInternalCodeException("XSPXLP04 Activity vector computing dual activity has wrong dimension");

        for (int r = 0; r < NRows; r++)
        {
            if (dual[r] != R.Zero)
                activity.MultSub(dual[r], RowVector(r));
        }
    }

    /// <summary>true if the activity / nonzero computations must unscale; the Rational specializations of
    /// spxlpbase_rational.hpp ignore the scaling (a Rational LP copied from a scaled real LP keeps _isScaled but has
    /// no scaler)</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private bool UseUnscaled(bool unscaled) => typeof(R) != typeof(Rational) && unscaled && _isScaled;

    /// <summary>Absolute smallest non-zero element in (possibly scaled) LP.</summary>
    public virtual R MinAbsNzo(bool unscaled = true)
    {
        R mini = Num<R>.Infinity;

        if (UseUnscaled(unscaled))
        {
            Debug.Assert(_lpScaler != null);
            for (int i = 0; i < NCols; ++i)
            {
                R m = _lpScaler!.GetColMinAbsUnscaled(this, i);
                if (m < mini)
                    mini = m;
            }
        }
        else
        {
            for (int i = 0; i < NCols; ++i)
            {
                R m = ColVector(i).MinAbs();
                if (m < mini)
                    mini = m;
            }
        }

        Debug.Assert(mini >= R.Zero);
        return mini;
    }

    /// <summary>Absolute biggest non-zero element in (in rational case possibly scaled) LP.</summary>
    public virtual R MaxAbsNzo(bool unscaled = true)
    {
        R maxi = R.Zero;

        if (UseUnscaled(unscaled))
        {
            Debug.Assert(_lpScaler != null);
            for (int i = 0; i < NCols; ++i)
            {
                R m = _lpScaler!.GetColMaxAbsUnscaled(this, i);
                if (m > maxi)
                    maxi = m;
            }
        }
        else
        {
            for (int i = 0; i < NCols; ++i)
            {
                R m = ColVector(i).MaxAbs();
                if (m > maxi)
                    maxi = m;
            }
        }

        Debug.Assert(maxi >= R.Zero);
        return maxi;
    }

    // -------------------------------------------------------------------------------------------
    // Unscaled access (spxlpbase_real.hpp)
    // -------------------------------------------------------------------------------------------

    /// <summary>If the LP is scaled persistently, unscale it.</summary>
    public void UnscaleLP()
    {
        spxout?.Msg(SPxOut.Verbosity.Info3, "remove persistent scaling of LP\n");

        if (_lpScaler != null)
            _lpScaler.Unscale(this);
        else
            spxout?.Msg(SPxOut.Verbosity.Info3, "no LP scaler available\n");
    }

    /// <summary>Gets unscaled row vector of row <paramref name="i"/>.</summary>
    public void GetRowVectorUnscaled(int i, DSVectorBase<R> vec)
    {
        Debug.Assert(i >= 0 && i < NRows);
        if (_isScaled)
            _lpScaler!.GetRowUnscaled(this, i, vec);
        else
            vec.Assign(_rows.RowVector(i));
    }

    /// <summary>Gets unscaled right hand side vector.</summary>
    public void GetRhsUnscaled(VectorBase<R> vec)
    {
        if (_isScaled)
            _lpScaler!.GetRhsUnscaled(this, vec);
        else
            vec.Assign(_rows.Rhs);
    }

    /// <summary>Returns unscaled right hand side of row number <paramref name="i"/>.</summary>
    public R RhsUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NRows);
        return _isScaled ? _lpScaler!.RhsUnscaled(this, i) : _rows.Rhs[i];
    }

    public R RhsUnscaled(SPxRowId id) => RhsUnscaled(Number(id));

    /// <summary>Returns unscaled left hand side vector.</summary>
    public void GetLhsUnscaled(VectorBase<R> vec)
    {
        if (_isScaled)
            _lpScaler!.GetLhsUnscaled(this, vec);
        else
            vec.Assign(_rows.Lhs);
    }

    /// <summary>Returns unscaled left hand side of row number <paramref name="i"/>.</summary>
    public R LhsUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NRows);
        return _isScaled ? _lpScaler!.LhsUnscaled(this, i) : _rows.Lhs[i];
    }

    public R LhsUnscaled(SPxRowId id) => LhsUnscaled(Number(id));

    /// <summary>Gets unscaled column <paramref name="i"/>.</summary>
    public void GetColVectorUnscaled(int i, DSVectorBase<R> vec)
    {
        Debug.Assert(i >= 0 && i < NCols);
        if (_isScaled)
            _lpScaler!.GetColUnscaled(this, i, vec);
        else
            vec.Assign(_cols.ColVector(i));
    }

    public void GetColVectorUnscaled(SPxColId id, DSVectorBase<R> vec) => GetColVectorUnscaled(Number(id), vec);

    /// <summary>Gets unscaled objective vector.</summary>
    public void GetObjUnscaled(VectorBase<R> pobj)
    {
        if (_isScaled)
            _lpScaler!.GetMaxObjUnscaled(this, pobj);
        else
            pobj.Assign(_cols.MaxObj);

        if (SpxSense() == SPxSense.Minimize)
            pobj.MulAssign(Num<R>.MinusOne);
    }

    /// <summary>Returns unscaled objective value of column <paramref name="i"/>.</summary>
    public R ObjUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NCols);
        R res = _isScaled ? _lpScaler!.MaxObjUnscaled(this, i) : MaxObj(i);

        if (SpxSense() == SPxSense.Minimize)
            res *= Num<R>.MinusOne;

        return res;
    }

    public R ObjUnscaled(SPxColId id) => ObjUnscaled(Number(id));

    /// <summary>Returns unscaled objective vector for maximization problem.</summary>
    public void MaxObjUnscaled(VectorBase<R> vec)
    {
        if (_isScaled)
            _lpScaler!.GetMaxObjUnscaled(this, vec);
        else
            vec.Assign(_cols.MaxObj);
    }

    /// <summary>Returns unscaled objective value of column <paramref name="i"/> for maximization problem.</summary>
    public R MaxObjUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NCols);
        return _isScaled ? _lpScaler!.MaxObjUnscaled(this, i) : _cols.MaxObj[i];
    }

    public R MaxObjUnscaled(SPxColId id) => MaxObjUnscaled(Number(id));

    /// <summary>Gets unscaled upper bound vector.</summary>
    public void GetUpperUnscaled(VectorBase<R> vec)
    {
        if (_isScaled)
            _lpScaler!.GetUpperUnscaled(this, vec);
        else
            vec.Assign(_cols.Upper);
    }

    /// <summary>Returns unscaled upper bound of column <paramref name="i"/>.</summary>
    public R UpperUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NCols);
        return _isScaled ? _lpScaler!.UpperUnscaled(this, i) : _cols.Upper[i];
    }

    public R UpperUnscaled(SPxColId id) => UpperUnscaled(Number(id));

    /// <summary>Gets unscaled lower bound vector.</summary>
    public void GetLowerUnscaled(VectorBase<R> vec)
    {
        if (_isScaled)
            _lpScaler!.GetLowerUnscaled(this, vec);
        else
            vec.Assign(_cols.Lower);
    }

    /// <summary>Returns unscaled lower bound of column <paramref name="i"/>.</summary>
    public R LowerUnscaled(int i)
    {
        Debug.Assert(i >= 0 && i < NCols);
        return _isScaled ? _lpScaler!.LowerUnscaled(this, i) : _cols.Lower[i];
    }

    public R LowerUnscaled(SPxColId id) => LowerUnscaled(Number(id));

    // -------------------------------------------------------------------------------------------
    // Consistency
    // -------------------------------------------------------------------------------------------

    /// <summary>Consistency check.</summary>
    public bool IsConsistent()
    {
        if (_tolerances == null && NCols != 0)
            return Spx.MsgInconsistent("SPxLPBase");
#if ENABLE_CONSISTENCY_CHECKS
        for (int i = NCols - 1; i >= 0; --i)
        {
            SVectorBase<R> v = ColVector(i);
            for (int j = v.Size - 1; j >= 0; --j)
            {
                SVectorBase<R> w = RowVector(v.Index(j));
                int n = w.Pos(i);
                if (n < 0 || v.Value(j) != w.Value(n))
                    return Spx.MsgInconsistent("SPxLPBase");
            }
        }
        for (int i = NRows - 1; i >= 0; --i)
        {
            SVectorBase<R> v = RowVector(i);
            for (int j = v.Size - 1; j >= 0; --j)
            {
                SVectorBase<R> w = ColVector(v.Index(j));
                int n = w.Pos(i);
                if (n < 0 || v.Value(j) != w.Value(n))
                    return Spx.MsgInconsistent("SPxLPBase");
            }
        }
        return _rows.IsConsistent() && _cols.IsConsistent();
#else
        return true;
#endif
    }

    // -------------------------------------------------------------------------------------------
    // Protected write access
    // -------------------------------------------------------------------------------------------

    /// <summary>Returns right hand side of row <paramref name="i"/> (writable).</summary>
    protected internal ref R RhsW(int i) => ref _rows.Rhs[i];

    /// <summary>Returns left hand side of row <paramref name="i"/> (writable).</summary>
    protected internal ref R LhsW(int i) => ref _rows.Lhs[i];

    /// <summary>Returns objective function value of row <paramref name="i"/> (writable).</summary>
    protected internal ref R MaxRowObjW(int i) => ref _rows.Obj[i];

    /// <summary>Returns objective value of column <paramref name="i"/> for maximization problem (writable).</summary>
    protected internal ref R MaxObjW(int i) => ref _cols.MaxObj[i];

    /// <summary>Returns upper bound of column <paramref name="i"/> (writable).</summary>
    protected internal ref R UpperW(int i) => ref _cols.Upper[i];

    /// <summary>Returns lower bound of column <paramref name="i"/> (writable).</summary>
    protected internal ref R LowerW(int i) => ref _cols.Lower[i];

    /// <summary>Returns the LP as an LPRowSetBase.</summary>
    protected internal LPRowSetBase<R> LPRowSet => _rows;

    /// <summary>Returns the LP as an LPColSetBase.</summary>
    protected internal LPColSetBase<R> LPColSet => _cols;

    /// <summary>The column vector (writable).</summary>
    protected internal SVectorBase<R> ColVectorW(int i) => _cols[i];

    /// <summary>The row vector (writable).</summary>
    protected internal SVectorBase<R> RowVectorW(int i) => _rows[i];

    /// <summary>Internal helper method to remove row <paramref name="j"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void DoRemoveRow(int j)
    {
        SVectorBase<R> vec = RowVector(j);

        // remove row vector from column file
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            SVectorBase<R> remvec = ColVectorW(vec.Index(i));
            int position = remvec.Pos(j);
            if (position >= 0)
                remvec.Remove(position);
        }

        // move last row to removed position
        int idx = NRows - 1;
        if (j != idx)
        {
            SVectorBase<R> lVec = RowVector(idx);
            for (int i = lVec.Size - 1; i >= 0; --i)
            {
                SVectorBase<R> movevec = ColVectorW(lVec.Index(i));
                int position = movevec.Pos(idx);
                Debug.Assert(position != -1);
                if (position >= 0)
                    movevec.Index(position) = j;
            }
        }

        _rows.Remove(j);
    }

    /// <summary>Internal helper method to remove rows.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void DoRemoveRows(Span<int> perm)
    {
        int j = NCols;

        _rows.Remove(perm);

        for (int i = 0; i < j; ++i)
        {
            SVectorBase<R> vec = ColVectorW(i);
            for (int k = vec.Size - 1; k >= 0; --k)
            {
                int idx = vec.Index(k);
                if (perm[idx] < 0)
                    vec.Remove(k);
                else
                    vec.Index(k) = perm[idx];
            }
        }
    }

    /// <summary>Internal helper method to remove column <paramref name="j"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void DoRemoveCol(int j)
    {
        SVectorBase<R> vec = ColVector(j);
        int i;

        // remove column vector from row file
        for (i = vec.Size - 1; i >= 0; --i)
        {
            SVectorBase<R> remvec = RowVectorW(vec.Index(i));
            int position = remvec.Pos(j);
            Debug.Assert(position != -1);
            if (position >= 0)
                remvec.Remove(position);
        }

        // move last column to removed position
        int idx = NCols - 1;
        if (j != idx)
        {
            SVectorBase<R> lVec = ColVector(idx);
            for (i = lVec.Size - 1; i >= 0; --i)
            {
                SVectorBase<R> movevec = RowVectorW(lVec.Index(i));
                int position = movevec.Pos(idx);
                Debug.Assert(position != -1);
                if (position >= 0)
                    movevec.Index(position) = j;
            }
        }

        _cols.Remove(j);
    }

    /// <summary>Internal helper method to remove columns.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void DoRemoveCols(Span<int> perm)
    {
        int nrows = NRows;

        _cols.Remove(perm);

        for (int i = 0; i < nrows; ++i)
        {
            SVectorBase<R> vec = RowVectorW(i);
            for (int k = vec.Size - 1; k >= 0; --k)
            {
                int idx = vec.Index(k);
                if (perm[idx] < 0)
                    vec.Remove(k);
                else
                    vec.Index(k) = perm[idx];
            }
        }
    }

    /// <summary>Called after the given number of rows are added to the problem.</summary>
    protected virtual void AddedRows(int newrows) { }

    /// <summary>Called after the given number of columns are added to the problem.</summary>
    protected virtual void AddedCols(int newcols) { }

    /// <summary>adds the last <paramref name="n"/> vectors of <paramref name="addset"/> transposed to <paramref name="set"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected void Added2Set(SVSetBase<R> set, SVSetBase<R> addset, int n)
    {
        if (n == 0)
            return;

        var more = new int[set.Num];

        for (int i = set.Num - 1; i >= 0; --i)
            more[i] = 0;

        int tot = 0;
        int end = addset.Num;

        for (int i = addset.Num - n; i < end; ++i)
        {
            SVectorBase<R> vec = addset[i];
            tot += vec.Size;
            for (int j = vec.Size - 1; j >= 0; --j)
                more[vec.Index(j)]++;
        }

        if (set.MemMax < tot)
            set.MemRemax(tot);

        for (int i = set.Num - 1; i >= 0; --i)
        {
            int j = set[i].Size;
            set.Xtend(set[i], j + more[i]);
            set[i].SetSize(j + more[i]);
            more[i] = j;
        }

        for (int i = addset.Num - n; i < addset.Num; ++i)
        {
            SVectorBase<R> vec = addset[i];
            for (int j = vec.Size - 1; j >= 0; --j)
            {
                int k = vec.Index(j);
                int m = more[k]++;
                SVectorBase<R> lXtend = set[k];
                lXtend.Index(m) = i;
                lXtend.Value(m) = vec.Value(j);
            }
        }
    }

    // -------------------------------------------------------------------------------------------
    // Private helpers for adding rows/columns
    // -------------------------------------------------------------------------------------------

    private void DoAddRow(LPRowBase<R> row, bool scale = false)
    {
        int idx = NRows;
        int oldColNumber = NCols;
        int newRowScaleExp = 0;
        int nnz = 0;

        _rows.Add(row);

        SVectorBase<R> vec = RowVectorW(idx);
        int[] colscaleExp = _cols._scaleExp;

        // compute new row scaling factor and apply it to the sides
        if (scale && _lpScaler != null)
        {
            newRowScaleExp = _lpScaler.ComputeScaleExp(vec, colscaleExp);

            if (Rhs(idx) < Num<R>.Infinity)
                RhsW(idx) = Spx.Ldexp(RhsW(idx), newRowScaleExp);

            if (Lhs(idx) > Num<R>.MinusInfinity)
                LhsW(idx) = Spx.Ldexp(LhsW(idx), newRowScaleExp);

            MaxRowObjW(idx) = Spx.Ldexp(MaxRowObjW(idx), newRowScaleExp);

            _rows._scaleExp[idx] = newRowScaleExp;
        }

        // now insert nonzeros to column file also
        for (int j = 0; j < vec.Size; ++j)
        {
            int i = vec.Index(j);

            // apply new row and existing column scaling factors to new values in RowSet
            if (scale)
                vec.Value(j) = Spx.Ldexp(vec.Value(j), newRowScaleExp + colscaleExp[i]);

            R val = vec.Value(j);

            // create new columns if required
            if (i >= NCols)
            {
                var empty = new LPColBase<R>();
                for (int k = NCols; k <= i; ++k)
                    _cols.Add(empty);
                colscaleExp = _cols._scaleExp;
            }

            Debug.Assert(i < NCols);

            // skip zeros
            if (val != R.Zero)
            {
                _cols.Add2(i, 1, [idx], [val]);
                // the row vector may have been moved by Add2 on the column set: no, different sets
                if (nnz < j)
                    vec.Element(nnz) = vec.Element(j);
                ++nnz;
            }
        }

        vec.SetSize(nnz);

        AddedRows(1);
        AddedCols(NCols - oldColNumber);
    }

    private void DoAddRow(R lhsValue, SVectorBase<R> rowVec, R rhsValue, bool scale = false)
    {
        int idx = NRows;
        int oldColNumber = NCols;
        int newRowScaleExp = 0;
        int nnz = 0;

        _rows.Add(lhsValue, rowVec, rhsValue, R.Zero);
        int[] colscaleExp = _cols._scaleExp;

        if (scale)
        {
            newRowScaleExp = _lpScaler!.ComputeScaleExp(rowVec, colscaleExp);

            if (Rhs(idx) < Num<R>.Infinity)
                RhsW(idx) = Spx.Ldexp(RhsW(idx), newRowScaleExp);

            if (Lhs(idx) > Num<R>.MinusInfinity)
                LhsW(idx) = Spx.Ldexp(LhsW(idx), newRowScaleExp);

            MaxRowObjW(idx) = Spx.Ldexp(MaxRowObjW(idx), newRowScaleExp);

            _rows._scaleExp[idx] = newRowScaleExp;
        }

        SVectorBase<R> vec = RowVectorW(idx);

        // now insert nonzeros to column file also
        for (int j = 0; j < vec.Size; ++j)
        {
            int i = vec.Index(j);

            // apply new row and existing column scaling factors to new values in RowSet
            if (scale)
                vec.Value(j) = Spx.Ldexp(vec.Value(j), newRowScaleExp + colscaleExp[i]);

            R val = vec.Value(j);

            // create new columns if required
            if (i >= NCols)
            {
                var empty = new LPColBase<R>();
                for (int k = NCols; k <= i; ++k)
                    _cols.Add(empty);
                colscaleExp = _cols._scaleExp;
            }

            Debug.Assert(i < NCols);

            // skip zeros
            if (val != R.Zero)
            {
                _cols.Add2(i, 1, [idx], [val]);
                if (nnz < j)
                    vec.Element(nnz) = vec.Element(j);
                ++nnz;
            }
        }

        vec.SetSize(nnz);

        AddedRows(1);
        AddedCols(NCols - oldColNumber);
    }

    private void DoAddRows(LPRowSetBase<R> set, bool scale = false)
    {
        int i, j, k, ii, idx;
        var newCols = new int[NCols];
        int oldRowNumber = NRows;
        int oldColNumber = NCols;

        if (!ReferenceEquals(set, _rows))
            _rows.Add(set);

        // count additional nonzeros per column
        for (i = NCols - 1; i >= 0; --i)
            newCols[i] = 0;

        for (i = oldRowNumber; i < NRows; ++i)
        {
            SVectorBase<R> vec = RowVector(i);

            for (j = 0; j < vec.Size; ++j)
            {
                ii = vec.Index(j);

                // create new columns if required
                if (ii >= NCols)
                {
                    var empty = new LPColBase<R>();
                    Array.Resize(ref newCols, ii + 1);

                    for (k = NCols; k <= ii; ++k)
                    {
                        newCols[k] = 0;
                        _cols.Add(empty);
                    }
                }

                Debug.Assert(ii < NCols);
                newCols[ii]++;
            }
        }

        // extend columns as required (backward because of memory efficiency reasons)
        for (i = NCols - 1; i >= 0; --i)
        {
            if (newCols[i] > 0)
            {
                int len = newCols[i] + ColVector(i).Size;
                _cols.Xtend(i, len);

                // preset the sizes: beware that this can irritate a consistency check call from xtend(). We need to set the
                // sizes here, because a possible garbage collection called from xtend might destroy the sizes again.
                ColVectorW(i).SetSize(len);
            }
        }

        // compute new row scaling factor and insert new elements to column file
        for (i = NRows - 1; i >= oldRowNumber; --i)
        {
            SVectorBase<R> vec = RowVectorW(i);
            int newRowScaleExp = 0;
            int nnz = 0;

            int[] colscaleExp = _cols._scaleExp;

            // compute new row scaling factor and apply it to the sides
            if (scale)
            {
                newRowScaleExp = _lpScaler!.ComputeScaleExp(vec, colscaleExp);

                if (Rhs(i) < Num<R>.Infinity)
                    RhsW(i) = Spx.Ldexp(RhsW(i), newRowScaleExp);

                if (Lhs(i) > Num<R>.MinusInfinity)
                    LhsW(i) = Spx.Ldexp(LhsW(i), newRowScaleExp);

                MaxRowObjW(i) = Spx.Ldexp(MaxRowObjW(i), newRowScaleExp);

                _rows._scaleExp[i] = newRowScaleExp;
            }

            for (j = 0; j < vec.Size; ++j)
            {
                k = vec.Index(j);
                SVectorBase<R> col = ColVectorW(k);
                idx = col.Size - newCols[k];
                Debug.Assert(newCols[k] > 0 && idx >= 0);
                newCols[k]--;
                col.Index(idx) = i;

                // apply new row and existing column scaling factors to both ColSet and RowSet
                if (scale)
                    vec.Value(j) = Spx.Ldexp(vec.Value(j), newRowScaleExp + colscaleExp[k]);

                // skip zeros
                if (vec.Value(j) != R.Zero)
                {
                    col.Value(idx) = vec.Value(j);
                    if (nnz < j)
                        vec.Element(nnz) = vec.Element(j);
                    ++nnz;
                }
                else
                    col.SetSize(col.Size - 1);
            }

            vec.SetSize(nnz);
        }

        Debug.Assert(set.Num == NRows - oldRowNumber);
        AddedRows(NRows - oldRowNumber);
        AddedCols(NCols - oldColNumber);
    }

    private void DoAddCol(LPColBase<R> col, bool scale = false)
    {
        int idx = NCols;
        int oldRowNumber = NRows;
        int newColScaleExp = 0;
        int nnz = 0;

        _cols.Add(col);

        if (_thesense != SPxSense.Maximize)
            _cols.MaxObj[idx] *= Num<R>.MinusOne;

        SVectorBase<R> vec = ColVectorW(idx);
        int[] rowscaleExp = _rows._scaleExp;

        if (scale)
        {
            newColScaleExp = _lpScaler!.ComputeScaleExp(vec, rowscaleExp);

            if (Upper(idx) < Num<R>.Infinity)
                UpperW(idx) = Spx.Ldexp(UpperW(idx), -newColScaleExp);

            if (Lower(idx) > Num<R>.MinusInfinity)
                LowerW(idx) = Spx.Ldexp(LowerW(idx), -newColScaleExp);

            MaxObjW(idx) = Spx.Ldexp(MaxObjW(idx), newColScaleExp);

            _cols._scaleExp[idx] = newColScaleExp;
        }

        // now insert nonzeros to row file also
        for (int j = 0; j < vec.Size; ++j)
        {
            int i = vec.Index(j);

            // apply new column and existing row scaling factors to new values in ColSet
            if (scale)
                vec.Value(j) = Spx.Ldexp(vec.Value(j), newColScaleExp + rowscaleExp[i]);

            R val = vec.Value(j);

            // create new rows if required
            if (i >= NRows)
            {
                var empty = new LPRowBase<R>();
                for (int k = NRows; k <= i; ++k)
                    _rows.Add(empty);
                rowscaleExp = _rows._scaleExp;
            }

            Debug.Assert(i < NRows);

            // skip zeros
            if (val != R.Zero)
            {
                _rows.Add2(i, 1, [idx], [val]);
                if (nnz < j)
                    vec.Element(nnz) = vec.Element(j);
                ++nnz;
            }
        }

        vec.SetSize(nnz);

        AddedCols(1);
        AddedRows(NRows - oldRowNumber);
    }

    private void DoAddCol(R objValue, R lowerValue, SVectorBase<R> colVec, R upperValue, bool scale = false)
    {
        int idx = NCols;
        int oldRowNumber = NRows;
        int newColScaleExp = 0;
        int nnz = 0;

        _cols.Add(objValue, lowerValue, colVec, upperValue);

        if (_thesense != SPxSense.Maximize)
            _cols.MaxObj[idx] *= Num<R>.MinusOne;

        int[] rowscaleExp = _rows._scaleExp;

        if (scale)
        {
            newColScaleExp = _lpScaler!.ComputeScaleExp(colVec, rowscaleExp);

            if (Upper(idx) < Num<R>.Infinity)
                UpperW(idx) = Spx.Ldexp(UpperW(idx), -newColScaleExp);

            if (Lower(idx) > Num<R>.MinusInfinity)
                LowerW(idx) = Spx.Ldexp(LowerW(idx), -newColScaleExp);

            MaxObjW(idx) = Spx.Ldexp(MaxObjW(idx), newColScaleExp);

            _cols._scaleExp[idx] = newColScaleExp;
        }

        SVectorBase<R> vec = ColVectorW(idx);

        // now insert nonzeros to row file also
        for (int j = 0; j < vec.Size; ++j)
        {
            int i = vec.Index(j);

            // apply new column and existing row scaling factors to new values in ColSet
            if (scale)
                vec.Value(j) = Spx.Ldexp(vec.Value(j), newColScaleExp + rowscaleExp[i]);

            R val = vec.Value(j);

            // create new rows if required
            if (i >= NRows)
            {
                var empty = new LPRowBase<R>();
                for (int k = NRows; k <= i; ++k)
                    _rows.Add(empty);
                rowscaleExp = _rows._scaleExp;
            }

            Debug.Assert(i < NRows);

            // skip zeros
            if (val != R.Zero)
            {
                _rows.Add2(i, 1, [idx], [val]);
                if (nnz < j)
                    vec.Element(nnz) = vec.Element(j);
                ++nnz;
            }
        }

        vec.SetSize(nnz);

        AddedCols(1);
        AddedRows(NRows - oldRowNumber);
    }

    private void DoAddCols(LPColSetBase<R> set, bool scale = false)
    {
        int i, j;
        int oldColNumber = NCols;
        int oldRowNumber = NRows;
        var newRows = new int[NRows];

        if (!ReferenceEquals(set, _cols))
            _cols.Add(set);

        // count additional nonzeros per row
        for (i = NRows - 1; i >= 0; --i)
            newRows[i] = 0;

        for (i = oldColNumber; i < NCols; ++i)
        {
            SVectorBase<R> vec = ColVector(i);

            for (j = 0; j < vec.Size; ++j)
            {
                int l = vec.Index(j);

                // create new rows if required
                if (l >= NRows)
                {
                    var empty = new LPRowBase<R>();
                    Array.Resize(ref newRows, l + 1);

                    for (int k = NRows; k <= l; ++k)
                    {
                        newRows[k] = 0;
                        _rows.Add(empty);
                    }
                }

                Debug.Assert(l < NRows);
                newRows[l]++;
            }
        }

        // extend rows as required
        for (i = 0; i < NRows; ++i)
        {
            if (newRows[i] > 0)
            {
                int len = newRows[i] + RowVector(i).Size;
                _rows.Xtend(i, len);
                RowVectorW(i).SetSize(len);
            }
        }

        // insert new elements to row file
        for (i = oldColNumber; i < NCols; ++i)
        {
            // C++ multiplies by 1 for maximization (no-op)
            if (_thesense != SPxSense.Maximize)
                _cols.MaxObj[i] *= Num<R>.MinusOne;

            SVectorBase<R> vec = ColVectorW(i);
            int newColScaleExp = 0;
            int nnz = 0;

            int[] rowscaleExp = _rows._scaleExp;

            // compute new column scaling factor and apply it to the bounds
            if (scale)
            {
                newColScaleExp = _lpScaler!.ComputeScaleExp(vec, rowscaleExp);

                if (Upper(i) < Num<R>.Infinity)
                    UpperW(i) = Spx.Ldexp(UpperW(i), -newColScaleExp);

                if (Lower(i) > Num<R>.MinusInfinity)
                    LowerW(i) = Spx.Ldexp(LowerW(i), -newColScaleExp);

                MaxObjW(i) = Spx.Ldexp(MaxObjW(i), newColScaleExp);

                _cols._scaleExp[i] = newColScaleExp;
            }

            for (j = 0; j < vec.Size; ++j)
            {
                int k = vec.Index(j);
                SVectorBase<R> row = RowVectorW(k);
                int idx = row.Size - newRows[k];
                Debug.Assert(newRows[k] > 0);
                newRows[k]--;
                row.Index(idx) = i;

                // apply new column and existing row scaling factors to both ColSet and RowSet
                if (scale)
                    vec.Value(j) = Spx.Ldexp(vec.Value(j), newColScaleExp + rowscaleExp[k]);

                // skip zeros
                if (vec.Value(j) != R.Zero)
                {
                    row.Value(idx) = vec.Value(j);
                    if (nnz < j)
                        vec.Element(nnz) = vec.Element(j);
                    ++nnz;
                }
                else
                    row.SetSize(row.Size - 1);
            }

            vec.SetSize(nnz);
        }

        Debug.Assert(set.Num == NCols - oldColNumber);
        AddedCols(NCols - oldColNumber);
        AddedRows(NRows - oldRowNumber);
    }
}
