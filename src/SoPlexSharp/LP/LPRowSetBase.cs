// Port of lprowsetbase.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Set of LP rows: a <see cref="SVSetBase{R}"/> of row vectors plus left hand side, right hand side and objective vectors.</summary>
public class LPRowSetBase<R> : SVSetBase<R> where R : struct, INumber<R>
{
    private readonly VectorBase<R> _left;
    private readonly VectorBase<R> _right;
    private readonly VectorBase<R> _object;

    /// <summary>scaling exponents (C++ DataArray&lt;int&gt; scaleExp)</summary>
    internal int[] _scaleExp = [];
    internal int _scaleExpSize;

    public LPRowSetBase(int pmax = -1, int pmemmax = -1) : base(pmax, pmemmax)
    {
        _left = new VectorBase<R>(0);
        _right = new VectorBase<R>(0);
        _object = new VectorBase<R>(0);
    }

    /// <summary>Copy constructor.</summary>
    public LPRowSetBase(LPRowSetBase<R> rs) : base(rs)
    {
        _left = new VectorBase<R>(rs._left);
        _right = new VectorBase<R>(rs._right);
        _object = new VectorBase<R>(rs._object);
        _scaleExp = (int[])rs._scaleExp.Clone();
        _scaleExpSize = rs._scaleExpSize;
    }

    /// <summary>Returns the inner SVSetBase (C++ rowSet()).</summary>
    public SVSetBase<R> RowSet => this;

    // DataArray<int>::reSize semantics (grows storage, keeps content)
    internal void ScaleExpReSize(int n)
    {
        if (n > _scaleExp.Length)
            Array.Resize(ref _scaleExp, Math.Max(n, (int)(1.2 * n)));
        _scaleExpSize = n;
    }

    /// <summary>scaling exponent of element <paramref name="i"/>.</summary>
    public ref int ScaleExp(int i) => ref _scaleExp[i];

    /// <summary>scaling exponents</summary>
    public Span<int> ScaleExps => _scaleExp.AsSpan(0, _scaleExpSize);

    /// <summary>Returns the vector of left hand sides.</summary>
    public VectorBase<R> Lhs => _left;

    /// <summary>Returns the vector of right hand sides.</summary>
    public VectorBase<R> Rhs => _right;

    /// <summary>Returns the vector of objective coefficients.</summary>
    public VectorBase<R> Obj => _object;

    /// <summary>Returns the row vector of row <paramref name="i"/>.</summary>
    public SVectorBase<R> RowVector(int i) => this[i];

    /// <summary>Returns the row vector of row with DataKey <paramref name="k"/>.</summary>
    public SVectorBase<R> RowVector(DataKey k) => this[k];

    /// <summary>Returns the inequality type of the <paramref name="i"/>'th LPRowBase.</summary>
    public LPRowType Type(int i)
    {
        if (_right[i] >= Num<R>.Infinity)
            return LPRowType.GreaterEqual;
        if (_left[i] <= Num<R>.MinusInfinity)
            return LPRowType.LessEqual;
        if (_left[i] == _right[i])
            return LPRowType.Equal;
        return LPRowType.Range;
    }

    /// <summary>Returns the inequality type of the row with DataKey <paramref name="k"/>.</summary>
    public LPRowType Type(DataKey k) => Type(Number(k));

    /// <summary>Changes the inequality type of row <paramref name="i"/> to <paramref name="t"/>.</summary>
    public void SetType(int i, LPRowType t)
    {
        switch (t)
        {
            case LPRowType.LessEqual:
                _left[i] = Num<R>.MinusInfinity;
                break;
            case LPRowType.Equal:
                if (_left[i] > Num<R>.MinusInfinity)
                    _right[i] = _left[i];
                else
                    _left[i] = _right[i];
                break;
            case LPRowType.GreaterEqual:
                _right[i] = Num<R>.Infinity;
                break;
            case LPRowType.Range:
                SPxOut.Error("EROWST01 RANGE not supported in LPRowSet::setType()\n");
                throw new SPxInternalCodeException("XROWST01 This should never happen.");
            default:
                throw new SPxInternalCodeException("XROWST02 This should never happen.");
        }
    }

    /// <summary>Returns the value of the <paramref name="i"/>'th LPRowBase.</summary>
    public R Value(int i)
    {
        if (_right[i] < Num<R>.Infinity)
            return _right[i];
        Debug.Assert(_left[i] > Num<R>.MinusInfinity);
        return _left[i];
    }

    /// <summary>Returns the value of the row with DataKey <paramref name="k"/>.</summary>
    public R Value(DataKey k) => Value(Number(k));

    /// <summary>Adds an LP row.</summary>
    public void Add(LPRowBase<R> row)
    {
        Add(out _, row);
    }

    /// <summary>Adds an LP row and returns its DataKey.</summary>
    public void Add(out DataKey pkey, LPRowBase<R> prow)
    {
        Add(out pkey, prow.Lhs, prow.RowVector, prow.Rhs, prow.Obj);
    }

    /// <summary>Adds an LP row given by its components.</summary>
    public void Add(R plhs, SVectorBase<R> prowVector, R prhs, R pobj, int pscaleExp = 0)
    {
        Add(out _, plhs, prowVector, prhs, pobj, pscaleExp);
    }

    /// <summary>Adds an LP row given by its components and returns its DataKey.</summary>
    public void Add(out DataKey newkey, R newlhs, SVectorBase<R> newrowVector, R newrhs, R newobj, int newscaleExp = 0)
    {
        base.Add(out newkey, newrowVector);

        if (Num > _left.Dim)
        {
            _left.ReDim(Num);
            _right.ReDim(Num);
            _object.ReDim(Num);
            ScaleExpReSize(Num);
        }

        _left[Num - 1] = newlhs;
        _right[Num - 1] = newrhs;
        _object[Num - 1] = newobj;
        _scaleExp[Num - 1] = newscaleExp;
    }

    /// <summary>Adds an LP row given by value arrays (C++ template add with pointers).</summary>
    public void Add<S>(out DataKey newkey, S lhsValue, ReadOnlySpan<S> rowValues, ReadOnlySpan<int> rowIndices, int rowSize, S rhsValue, S? objValue = null) where S : struct, INumber<S>
    {
        base.Add(out newkey, rowValues, rowIndices, rowSize);

        if (Num > _left.Dim)
        {
            _left.ReDim(Num);
            _right.ReDim(Num);
            _object.ReDim(Num);
        }
        // C++ does not resize scaleExp here; we keep it in sync to avoid out-of-range accesses
        if (Num > _scaleExpSize)
            ScaleExpReSize(Num);

        _left[Num - 1] = R.CreateTruncating(lhsValue);
        _right[Num - 1] = R.CreateTruncating(rhsValue);
        _object[Num - 1] = objValue.HasValue ? R.CreateTruncating(objValue.Value) : R.Zero;
    }

    /// <summary>Adds all rows of <paramref name="newset"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(LPRowSetBase<R> newset)
    {
        int i = Num;
        base.Add(newset);

        if (Num > _left.Dim)
        {
            _left.ReDim(Num);
            _right.ReDim(Num);
            _object.ReDim(Num);
            ScaleExpReSize(Num);
        }

        for (int j = 0; i < Num; ++i, ++j)
        {
            _left[i] = newset._left[j];
            _right[i] = newset._right[j];
            _object[i] = newset._object[j];
            _scaleExp[i] = newset._scaleExp[j];
        }
    }

    /// <summary>Adds all rows of <paramref name="newset"/> and returns their keys.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(Span<DataKey> keys, LPRowSetBase<R> newset)
    {
        int i = Num;
        Add(newset);
        for (int j = 0; i < Num; ++i, ++j)
            keys[j] = Key(i);
    }

    /// <summary>Extends row <paramref name="n"/> to fit <paramref name="newmax"/> nonzeros.</summary>
    public void Xtend(int n, int newmax) => Xtend(RowVector(n), newmax);

    /// <summary>Extends row with DataKey <paramref name="pkey"/> to fit <paramref name="pnewmax"/> nonzeros.</summary>
    public void Xtend(DataKey pkey, int pnewmax) => Xtend(RowVector(pkey), pnewmax);

    /// <summary>Adds <paramref name="n"/> nonzeros to row with key <paramref name="k"/>.</summary>
    public void Add2(DataKey k, int n, ReadOnlySpan<int> idx, ReadOnlySpan<R> val) => Add2(RowVector(k), n, idx, val);

    /// <summary>Adds <paramref name="n"/> nonzeros to row <paramref name="i"/>.</summary>
    public void Add2(int i, int n, ReadOnlySpan<int> idx, ReadOnlySpan<R> val) => Add2(RowVector(i), n, idx, val);

    /// <summary>Adds <paramref name="n"/> nonzeros of another type to row <paramref name="i"/>.</summary>
    public void Add2<S>(int i, int n, ReadOnlySpan<int> idx, ReadOnlySpan<S> val) where S : struct, INumber<S>
        => Add2(RowVector(i), n, idx, val);

    /// <summary>Creates a new LP row (C++ defaults: lhs 0, rhs 1, obj 0).</summary>
    public new SVectorBase<R> Create(int pnonzeros = 0) => Create(out _, pnonzeros, R.Zero, R.One, R.Zero);

    /// <summary>Creates a new LP row with given sides (obj 0).</summary>
    public SVectorBase<R> Create(int pnonzeros, R plhs, R prhs) => Create(out _, pnonzeros, plhs, prhs, R.Zero);

    /// <summary>Creates a new LP row with given parameters and returns its vector.</summary>
    public SVectorBase<R> Create(int pnonzeros, R newlhs, R newrhs, R newobj, int newscaleExp = 0)
        => Create(out _, pnonzeros, newlhs, newrhs, newobj, newscaleExp);

    /// <summary>Creates a new LP row with given parameters and returns its vector and key.</summary>
    public SVectorBase<R> Create(out DataKey newkey, int nonzeros, R newlhs, R newrhs, R newobj, int newscaleExp = 0)
    {
        if (Num + 1 > _left.Dim)
        {
            _left.ReDim(Num + 1);
            _right.ReDim(Num + 1);
            _object.ReDim(Num + 1);
            ScaleExpReSize(Num + 1);
        }

        _left[Num] = newlhs;
        _right[Num] = newrhs;
        _object[Num] = newobj;
        _scaleExp[Num] = newscaleExp;

        return base.Create(out newkey, nonzeros);
    }

    /// <summary>Removes <paramref name="i"/>'th row.</summary>
    public new void Remove(int i)
    {
        base.Remove(i);
        _left[i] = _left[Num];
        _right[i] = _right[Num];
        _object[i] = _object[Num];
        _scaleExp[i] = _scaleExp[Num];
        _left.ReDim(Num);
        _right.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes row with DataKey <paramref name="k"/>.</summary>
    public new void Remove(DataKey k) => Remove(Number(k));

    /// <summary>Removes multiple elements: all with perm[i] &lt; 0.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public new void Remove(Span<int> perm)
    {
        int j = Num;
        base.Remove(perm);

        for (int i = 0; i < j; ++i)
        {
            if (perm[i] >= 0 && perm[i] != i)
            {
                _left[perm[i]] = _left[i];
                _right[perm[i]] = _right[i];
                _object[perm[i]] = _object[i];
                _scaleExp[perm[i]] = _scaleExp[i];
            }
        }

        _left.ReDim(Num);
        _right.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes <paramref name="n"/> rows with numbers <paramref name="nums"/>.</summary>
    public new void Remove(ReadOnlySpan<int> nums, int n) => Remove(nums, n, new int[Num]);

    /// <summary>Removes <paramref name="n"/> rows with numbers <paramref name="nums"/>, storing the permutation in <paramref name="perm"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public new void Remove(ReadOnlySpan<int> nums, int n, Span<int> perm)
    {
        base.Remove(nums, n, perm);

        int j = Num;
        // note: C++ loops only to the new number of elements here
        for (int i = 0; i < j; ++i)
        {
            if (perm[i] >= 0 && perm[i] != i)
            {
                _left[perm[i]] = _left[i];
                _right[perm[i]] = _right[i];
                _object[perm[i]] = _object[i];
                _scaleExp[perm[i]] = _scaleExp[i];
            }
        }

        _left.ReDim(Num);
        _right.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes all LProws.</summary>
    public void Clear()
    {
        base.Clear();
        _left.ReDim(Num);
        _right.ReDim(Num);
        _object.ReDim(Num);
        _scaleExpSize = 0;
    }

    /// <summary>Reallocates memory to be able to store <paramref name="newmax"/> LProws.</summary>
    public new void ReMax(int newmax = 0)
    {
        base.ReMax(newmax);
        if (Max > _left.Dim)
        {
            _left.ReSize(Max);
            _right.ReSize(Max);
            _object.ReSize(Max);
        }
        ScaleExpReSize(Max);
    }

    /// <summary>Checks consistency.</summary>
    public override bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        int ldim = _left.Dim;
        if (ldim != _right.Dim || ldim != _object.Dim || ldim != Num)
            return Spx.MsgInconsistent("LPRowSetBase");
        return base.IsConsistent();
#else
        return true;
#endif
    }

    /// <summary>Assignment operator.</summary>
    public LPRowSetBase<R> Assign(LPRowSetBase<R> rs)
    {
        if (!ReferenceEquals(this, rs))
        {
            base.Assign(rs);
            _left.Assign(rs._left);
            _right.Assign(rs._right);
            _object.Assign(rs._object);
            _scaleExp = (int[])rs._scaleExp.Clone();
            _scaleExpSize = rs._scaleExpSize;
        }
        return this;
    }

    /// <summary>Assignment operator converting the number type.</summary>
    public LPRowSetBase<R> Assign<S>(LPRowSetBase<S> rs) where S : struct, INumber<S>
    {
        base.Assign(rs);
        _left.Assign(rs.Lhs);
        _right.Assign(rs.Rhs);
        _object.Assign(rs.Obj);
        _scaleExp = (int[])rs._scaleExp.Clone();
        _scaleExpSize = rs._scaleExpSize;
        return this;
    }
}
