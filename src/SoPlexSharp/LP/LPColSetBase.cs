// Port of lpcolsetbase.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Set of LP cols: a <see cref="SVSetBase{R}"/> of col vectors plus lower bound, upper bound and objective vectors.</summary>
public class LPColSetBase<R> : SVSetBase<R> where R : struct, INumber<R>
{
    private readonly VectorBase<R> _low;
    private readonly VectorBase<R> _up;
    private readonly VectorBase<R> _object;

    /// <summary>scaling exponents (C++ DataArray&lt;int&gt; scaleExp)</summary>
    internal int[] _scaleExp = [];
    internal int _scaleExpSize;

    public LPColSetBase(int pmax = -1, int pmemmax = -1) : base(pmax, pmemmax)
    {
        _low = new VectorBase<R>(0);
        _up = new VectorBase<R>(0);
        _object = new VectorBase<R>(0);
    }

    /// <summary>Copy constructor.</summary>
    public LPColSetBase(LPColSetBase<R> rs) : base(rs)
    {
        _low = new VectorBase<R>(rs._low);
        _up = new VectorBase<R>(rs._up);
        _object = new VectorBase<R>(rs._object);
        _scaleExp = (int[])rs._scaleExp.Clone();
        _scaleExpSize = rs._scaleExpSize;
    }

    /// <summary>Returns the inner SVSetBase (C++ colSet()).</summary>
    public SVSetBase<R> ColSet => this;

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

    /// <summary>Returns the vector of lower bounds.</summary>
    public VectorBase<R> Lower => _low;

    /// <summary>Returns the vector of upper bounds.</summary>
    public VectorBase<R> Upper => _up;

    /// <summary>Returns the vector of objective coefficients.</summary>
    public VectorBase<R> MaxObj => _object;

    /// <summary>Returns the col vector of col <paramref name="i"/>.</summary>
    public SVectorBase<R> ColVector(int i) => this[i];

    /// <summary>Returns the col vector of col with DataKey <paramref name="k"/>.</summary>
    public SVectorBase<R> ColVector(DataKey k) => this[k];

    /// <summary>Adds an LP col.</summary>
    public void Add(LPColBase<R> col)
    {
        Add(out _, col);
    }

    /// <summary>Adds an LP col and returns its DataKey.</summary>
    public void Add(out DataKey pkey, LPColBase<R> pcol)
    {
        Add(out pkey, pcol.Obj, pcol.Lower, pcol.ColVector, pcol.Upper);
    }

    /// <summary>Adds an LP col given by its components.</summary>
    public void Add(R pobj, R plower, SVectorBase<R> pcolVector, R pupper, int pscaleExp = 0)
    {
        Add(out _, pobj, plower, pcolVector, pupper, pscaleExp);
    }

    /// <summary>Adds an LP col given by its components and returns its DataKey.</summary>
    public void Add(out DataKey newkey, R obj, R newlower, SVectorBase<R> newcolVector, R newupper, int newscaleExp = 0)
    {
        base.Add(out newkey, newcolVector);

        if (Num > _low.Dim)
        {
            _low.ReDim(Num);
            _up.ReDim(Num);
            _object.ReDim(Num);
            ScaleExpReSize(Num);
        }

        _low[Num - 1] = newlower;
        _up[Num - 1] = newupper;
        _object[Num - 1] = obj;
        _scaleExp[Num - 1] = newscaleExp;
    }

    /// <summary>Adds an LP col given by value arrays (C++ template add with pointers).</summary>
    public void Add<S>(out DataKey newkey, S objValue, S lowerValue, ReadOnlySpan<S> colValues, ReadOnlySpan<int> colIndices, int colSize, S upperValue) where S : struct, INumber<S>
    {
        base.Add(out newkey, colValues, colIndices, colSize);

        if (Num > _low.Dim)
        {
            _low.ReDim(Num);
            _up.ReDim(Num);
            _object.ReDim(Num);
        }
        // C++ does not resize scaleExp here; we keep it in sync to avoid out-of-range accesses
        if (Num > _scaleExpSize)
            ScaleExpReSize(Num);

        _low[Num - 1] = R.CreateTruncating(lowerValue);
        _up[Num - 1] = R.CreateTruncating(upperValue);
        _object[Num - 1] = R.CreateTruncating(objValue);
    }

    /// <summary>Adds all cols of <paramref name="newset"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(LPColSetBase<R> newset)
    {
        int i = Num;
        base.Add(newset);

        if (Num > _low.Dim)
        {
            _low.ReDim(Num);
            _up.ReDim(Num);
            _object.ReDim(Num);
            ScaleExpReSize(Num);
        }

        for (int j = 0; i < Num; ++i, ++j)
        {
            _low[i] = newset._low[j];
            _up[i] = newset._up[j];
            _object[i] = newset._object[j];
            _scaleExp[i] = newset._scaleExp[j];
        }
    }

    /// <summary>Adds all cols of <paramref name="newset"/> and returns their keys.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(Span<DataKey> keys, LPColSetBase<R> newset)
    {
        int i = Num;
        Add(newset);
        for (int j = 0; i < Num; ++i, ++j)
            keys[j] = Key(i);
    }

    /// <summary>Extends col <paramref name="n"/> to fit <paramref name="newmax"/> nonzeros.</summary>
    public void Xtend(int n, int newmax) => Xtend(ColVector(n), newmax);

    /// <summary>Extends col with DataKey <paramref name="pkey"/> to fit <paramref name="pnewmax"/> nonzeros.</summary>
    public void Xtend(DataKey pkey, int pnewmax) => Xtend(ColVector(pkey), pnewmax);

    /// <summary>Adds <paramref name="n"/> nonzeros to col with key <paramref name="k"/>.</summary>
    public void Add2(DataKey k, int n, ReadOnlySpan<int> idx, ReadOnlySpan<R> val) => Add2(ColVector(k), n, idx, val);

    /// <summary>Adds <paramref name="n"/> nonzeros to col <paramref name="i"/>.</summary>
    public void Add2(int i, int n, ReadOnlySpan<int> idx, ReadOnlySpan<R> val) => Add2(ColVector(i), n, idx, val);

    /// <summary>Adds <paramref name="n"/> nonzeros of another type to col <paramref name="i"/>.</summary>
    public void Add2<S>(int i, int n, ReadOnlySpan<int> idx, ReadOnlySpan<S> val) where S : struct, INumber<S>
        => Add2(ColVector(i), n, idx, val);

    /// <summary>Creates a new LP column (C++ defaults: obj 1, lower 0, upper 1).</summary>
    public new SVectorBase<R> Create(int pnonzeros = 0) => Create(out _, pnonzeros, R.One, R.Zero, R.One);

    /// <summary>Creates a new LP col with given parameters and returns its vector.</summary>
    public SVectorBase<R> Create(int pnonzeros, R obj, R newlow, R newup, int newscaleExp = 0)
        => Create(out _, pnonzeros, obj, newlow, newup, newscaleExp);

    /// <summary>Creates a new LP col with given parameters and returns its vector and key.</summary>
    public SVectorBase<R> Create(out DataKey newkey, int nonzeros, R obj, R newlow, R newup, int newscaleExp = 0)
    {
        if (Num + 1 > _low.Dim)
        {
            _low.ReDim(Num + 1);
            _up.ReDim(Num + 1);
            _object.ReDim(Num + 1);
            ScaleExpReSize(Num + 1);
        }

        _low[Num] = newlow;
        _up[Num] = newup;
        _object[Num] = obj;
        _scaleExp[Num] = newscaleExp;

        return base.Create(out newkey, nonzeros);
    }

    /// <summary>Removes <paramref name="i"/>'th col.</summary>
    public new void Remove(int i)
    {
        base.Remove(i);
        _low[i] = _low[Num];
        _up[i] = _up[Num];
        _object[i] = _object[Num];
        _scaleExp[i] = _scaleExp[Num];
        _low.ReDim(Num);
        _up.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes col with DataKey <paramref name="k"/>.</summary>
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
                _low[perm[i]] = _low[i];
                _up[perm[i]] = _up[i];
                _object[perm[i]] = _object[i];
                _scaleExp[perm[i]] = _scaleExp[i];
            }
        }

        _low.ReDim(Num);
        _up.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes <paramref name="n"/> cols with numbers <paramref name="nums"/>.</summary>
    public new void Remove(ReadOnlySpan<int> nums, int n) => Remove(nums, n, new int[Num]);

    /// <summary>Removes <paramref name="n"/> cols with numbers <paramref name="nums"/>, storing the permutation in <paramref name="perm"/>.</summary>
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
                _low[perm[i]] = _low[i];
                _up[perm[i]] = _up[i];
                _object[perm[i]] = _object[i];
                _scaleExp[perm[i]] = _scaleExp[i];
            }
        }

        _low.ReDim(Num);
        _up.ReDim(Num);
        _object.ReDim(Num);
        ScaleExpReSize(Num);
    }

    /// <summary>Removes all LPcols.</summary>
    public void Clear()
    {
        base.Clear();
        _low.ReDim(Num);
        _up.ReDim(Num);
        _object.ReDim(Num);
        _scaleExpSize = 0;
    }

    /// <summary>Reallocates memory to be able to store <paramref name="newmax"/> LPcols.</summary>
    public new void ReMax(int newmax = 0)
    {
        base.ReMax(newmax);
        if (Max > _low.Dim)
        {
            _low.ReSize(Max);
            _up.ReSize(Max);
            _object.ReSize(Max);
        }
        ScaleExpReSize(Max);
    }

    /// <summary>Checks consistency.</summary>
    public override bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        int ldim = _low.Dim;
        if (ldim != _up.Dim || ldim != _object.Dim || ldim != Num)
            return Spx.MsgInconsistent("LPColSetBase");
        return base.IsConsistent();
#else
        return true;
#endif
    }

    /// <summary>Assignment operator.</summary>
    public LPColSetBase<R> Assign(LPColSetBase<R> rs)
    {
        if (!ReferenceEquals(this, rs))
        {
            base.Assign(rs);
            _low.Assign(rs._low);
            _up.Assign(rs._up);
            _object.Assign(rs._object);
            _scaleExp = (int[])rs._scaleExp.Clone();
            _scaleExpSize = rs._scaleExpSize;
        }
        return this;
    }

    /// <summary>Assignment operator converting the number type.</summary>
    public LPColSetBase<R> Assign<S>(LPColSetBase<S> rs) where S : struct, INumber<S>
    {
        base.Assign(rs);
        _low.Assign(rs.Lower);
        _up.Assign(rs.Upper);
        _object.Assign(rs.MaxObj);
        _scaleExp = (int[])rs._scaleExp.Clone();
        _scaleExpSize = rs._scaleExpSize;
        return this;
    }
}
