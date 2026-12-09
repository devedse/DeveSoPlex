// Port of svectorbase.h, dsvectorbase.h, unitvectorbase.h and the related parts of basevectors.h (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// Sparse vector: packed (index, value) pairs stored in a contiguous memory block that is provided externally
/// (C++: pointer, here: array + offset). The block may be shared with other vectors (see <see cref="SVSetBase{R}"/>).
/// </summary>
public class SVectorBase<R> where R : struct, INumber<R>
{
    /// <summary>memory block (shared) holding the nonzeros</summary>
    internal Nonzero<R>[] _mem;
    /// <summary>offset of the first nonzero of this vector in <see cref="_mem"/></summary>
    internal int _off;
    /// <summary>max number of nonzeros</summary>
    internal int _memsize;
    /// <summary>number of used nonzeros</summary>
    internal int _memused;

    /// <summary>Creates a vector using <paramref name="n"/> nonzeros of memory <paramref name="mem"/> from <paramref name="off"/>.</summary>
    public SVectorBase(int n = 0, Nonzero<R>[]? mem = null, int off = 0)
    {
        _mem = mem ?? [];
        SetMem(n, _mem, off);
    }

    /// <summary>Number of used indices.</summary>
    public int Size
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _memused;
    }

    /// <summary>Maximal number of indices.</summary>
    public int Max
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _memsize;
    }

    /// <summary>Dimension of the vector defined as maximal index + 1</summary>
    public int Dim()
    {
        int d = -1;
        for (int n = 0; n < _memused; n++)
        {
            int idx = _mem[_off + n].Idx;
            d = d > idx ? d : idx;
        }
        return d + 1;
    }

    /// <summary>Position of index <paramref name="i"/> (-1 if not present).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public int Pos(int i)
    {
        int n = _memused;
        Nonzero<R>[] m = _mem;
        int off = _off;
        for (int p = 0; p < n; ++p)
        {
            if (m[off + p].Idx == i)
                return p;
        }
        return -1;
    }

    /// <summary>Value to index <paramref name="i"/> (0 if not present).</summary>
    public R this[int i]
    {
        get
        {
            int n = Pos(i);
            return n >= 0 ? _mem[_off + n].Val : R.Zero;
        }
    }

    /// <summary>Reference to the <paramref name="n"/>'th nonzero element.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ref Nonzero<R> Element(int n)
    {
        Debug.Assert(n >= 0 && n < Max);
        return ref _mem[_off + n];
    }

    /// <summary>Reference to index of <paramref name="n"/>'th nonzero.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ref int Index(int n)
    {
        Debug.Assert(n >= 0 && n < Size);
        return ref _mem[_off + n].Idx;
    }

    /// <summary>Reference to value of <paramref name="n"/>'th nonzero.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ref R Value(int n)
    {
        Debug.Assert(n >= 0 && n < Size);
        return ref _mem[_off + n].Val;
    }

    /// <summary>The used nonzeros as span.</summary>
    public Span<Nonzero<R>> Elements
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => new(_mem, _off, _memused);
    }

    /// <summary>Append one nonzero (i, v) if v != 0.</summary>
    public void Add(int i, R v)
    {
        Debug.Assert(Size < Max);
        if (v != R.Zero)
        {
            int n = Size;
            ref Nonzero<R> e = ref _mem[_off + n];
            e.Idx = i;
            e.Val = v;
            SetSize(n + 1);
        }
    }

    /// <summary>Append one uninitialized nonzero.</summary>
    public void Add(int i)
    {
        int n = Size;
        Debug.Assert(n < Max);
        _mem[_off + n].Idx = i;
        SetSize(n + 1);
    }

    /// <summary>Append nonzeros of <paramref name="sv"/>.</summary>
    public void Add(SVectorBase<R> sv) => Add(sv.Size, sv._mem.AsSpan(sv._off, sv.Size));

    /// <summary>Append <paramref name="n"/> nonzeros.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(int n, ReadOnlySpan<int> i, ReadOnlySpan<R> v)
    {
        Debug.Assert(n + Size <= Max);
        if (n <= 0)
            return;

        int newnnz = 0;
        int e = _off + Size;
        for (int k = 0; k < n; k++)
        {
            if (v[k] != R.Zero)
            {
                _mem[e].Idx = i[k];
                _mem[e].Val = v[k];
                e++;
                ++newnnz;
            }
        }
        SetSize(Size + newnnz);
    }

    /// <summary>Append <paramref name="n"/> nonzeros of another number type.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add<S>(int n, ReadOnlySpan<int> i, ReadOnlySpan<S> v) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
        {
            Add(n, i, System.Runtime.InteropServices.MemoryMarshal.Cast<S, R>(v));
            return;
        }

        Debug.Assert(n + Size <= Max);
        if (n <= 0)
            return;

        int newnnz = 0;
        int e = _off + Size;
        for (int k = 0; k < n; k++)
        {
            if (v[k] != S.Zero)
            {
                R val = R.CreateTruncating(v[k]);
                _mem[e].Idx = i[k];
                _mem[e].Val = val;
                if (val != R.Zero)
                {
                    ++e;
                    ++newnnz;
                }
            }
        }
        SetSize(Size + newnnz);
    }

    /// <summary>Append <paramref name="n"/> nonzeros.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(int n, ReadOnlySpan<Nonzero<R>> e)
    {
        Debug.Assert(n + Size <= Max);
        if (n <= 0)
            return;

        int newnnz = 0;
        int ee = _off + Size;
        for (int k = 0; k < n; k++)
        {
            if (e[k].Val != R.Zero)
            {
                _mem[ee++] = e[k];
                ++newnnz;
            }
        }
        SetSize(Size + newnnz);
    }

    /// <summary>Remove nonzeros <paramref name="n"/> thru <paramref name="m"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(int n, int m)
    {
        Debug.Assert(n <= m && m < Size && n >= 0);
        ++m;

        int cpy = m - n;
        cpy = (Size - m >= cpy) ? cpy : Size - m;

        int e = _off + Size - 1;
        int r = _off + n;
        SetSize(Size - cpy);

        do
        {
            _mem[r++] = _mem[e--];
        }
        while (--cpy > 0);
    }

    /// <summary>Remove <paramref name="n"/>'th nonzero.</summary>
    public void Remove(int n)
    {
        Debug.Assert(n >= 0 && n < Size);
        int newsize = Size - 1;
        SetSize(newsize);
        if (n < newsize)
            _mem[_off + n] = _mem[_off + newsize];
    }

    /// <summary>Remove all indices.</summary>
    public void Clear() => SetSize(0);

    /// <summary>Sort nonzeros to increasing indices (insertion sort as in C++).</summary>
    public void Sort()
    {
        if (_mem.Length == 0)
            return;

        int s = _off;
        int e = s + Size;
        Nonzero<R>[] m = _mem;
        for (int l = s, w = s + 1; w < e; l = w, ++w)
        {
            if (m[l].Idx > m[w].Idx)
            {
                Nonzero<R> dummy = m[w];
                do
                {
                    m[l + 1] = m[l];
                    if (l-- == s)
                        break;
                }
                while (m[l].Idx > dummy.Idx);
                m[l + 1] = dummy;
            }
        }
    }

    /// <summary>Maximum absolute value, i.e., infinity norm.</summary>
    public R MaxAbs()
    {
        R maxi = R.Zero;
        for (int i = Size - 1; i >= 0; --i)
        {
            R a = R.Abs(_mem[_off + i].Val);
            if (a > maxi)
                maxi = a;
        }
        Debug.Assert(maxi >= R.Zero);
        return maxi;
    }

    /// <summary>Minimum absolute value.</summary>
    public R MinAbs()
    {
        R mini = Num<R>.Infinity;
        for (int i = Size - 1; i >= 0; --i)
        {
            R a = R.Abs(_mem[_off + i].Val);
            if (a < mini)
                mini = a;
        }
        Debug.Assert(mini >= R.Zero);
        return mini;
    }

    /// <summary>Euclidian norm.</summary>
    public R Length() => Spx.Sqrt(Length2());

    /// <summary>Squared euclidian norm.</summary>
    public R Length2()
    {
        R x = R.Zero;
        Nonzero<R>[] m = _mem;
        int end = _off + Size;
        for (int k = _off; k < end; k++)
            x += m[k].Val * m[k].Val;
        return x;
    }

    /// <summary>Scaling.</summary>
    public void operator *=(R x) => MulAssign(x);

    /// <summary>Scaling (C++ operator*=).</summary>
    public void MulAssign(R x)
    {
        Debug.Assert(x != R.Zero);
        Nonzero<R>[] m = _mem;
        int end = _off + Size;
        for (int k = _off; k < end; k++)
            m[k].Val *= x;
    }

    /// <summary>Inner product with a dense vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static R operator *(SVectorBase<R> a, VectorBase<R> w)
    {
        var x = new StableSum<R>();
        Nonzero<R>[] m = a._mem;
        R[] wv = w._val;
        int k = a._off;
        for (int i = a.Size - 1; i >= 0; --i, ++k)
            x.Add(m[k].Val * wv[m[k].Idx]);
        return x.Value;
    }

    /// <summary>Inner product with another sparse vector (both sorted by index).</summary>
    public static R operator *(SVectorBase<R> a, SVectorBase<R> w) => a.Dot(w);

    /// <summary>Inner product with another sparse vector (both sorted by index), possibly of another number type.</summary>
    public R Dot<S>(SVectorBase<S> w) where S : struct, INumber<S>
    {
        int n = Size;
        int m = w.Size;
        var x = new StableSum<R>();

        if (n == 0 || m == 0)
            return x.Value;

        int i = 0;
        int j = 0;
        int e = _off;
        Nonzero<S> wj = w.Element(j);

        while (true)
        {
            if (_mem[e].Idx == wj.Idx)
            {
                x.Add(_mem[e].Val * R.CreateTruncating(wj.Val));
                i++;
                j++;
                if (i == n || j == m)
                    break;
                e++;
                wj = w.Element(j);
            }
            else if (_mem[e].Idx < wj.Idx)
            {
                i++;
                if (i == n)
                    break;
                e++;
            }
            else
            {
                j++;
                if (j == m)
                    break;
                wj = w.Element(j);
            }
        }

        return x.Value;
    }

    /// <summary>Assignment operator (copies nonzeros, skipping zeros; memory must suffice).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SVectorBase<R> Assign(SVectorBase<R> sv)
    {
        if (!ReferenceEquals(this, sv))
        {
            int s = sv._off;
            int e = _off;
            int nnz = 0;
            int i = sv.Size;
            Debug.Assert(i <= Max);
            Nonzero<R>[] src = sv._mem, dst = _mem;
            // note: src and dst may be the same array (SVSetBase); C++ copies forward too
            while (i-- > 0)
            {
                if (src[s].Val != R.Zero)
                {
                    dst[e++] = src[s];
                    ++nnz;
                }
                ++s;
            }
            SetSize(nnz);
        }
        return this;
    }

    /// <summary>Assignment operator from another number type.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SVectorBase<R> Assign<S>(SVectorBase<S> sv) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
            return Assign(Unsafe.As<SVectorBase<R>>(sv));

        int s = sv._off;
        int e = _off;
        int nnz = 0;
        int i = sv.Size;
        Debug.Assert(i <= Max);
        while (i-- > 0)
        {
            if (sv._mem[s].Val != S.Zero)
            {
                R val = R.CreateTruncating(sv._mem[s].Val);
                _mem[e].Val = val;
                _mem[e].Idx = sv._mem[s].Idx;
                if (val != R.Zero)
                {
                    ++e;
                    ++nnz;
                }
            }
            ++s;
        }
        SetSize(nnz);
        return this;
    }

    /// <summary>Assignment operator from a dense vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SVectorBase<R> Assign<S>(VectorBase<S> vec) where S : struct, INumber<S>
    {
        int d = vec.Dim;
        int n = 0;
        int e = _off;
        Clear();
        for (int i = 0; i < d; ++i)
        {
            if (vec._val[i] != S.Zero)
            {
                Debug.Assert(n < Max);
                R val = R.CreateTruncating(vec._val[i]);
                _mem[e].Idx = i;
                _mem[e].Val = val;
                if (val != R.Zero)
                {
                    ++e;
                    ++n;
                }
            }
        }
        SetSize(n);
        return this;
    }

    /// <summary>Assignment operator from a setup semi-sparse vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SVectorBase<R> Assign<S>(SSVectorBase<S> sv) where S : struct, INumber<S>
    {
        Debug.Assert(sv.IsSetup());
        int n = sv.Size;
        Debug.Assert(n <= Max);
        int nnz = 0;
        int e = _off;
        for (int i = 0; i < n; ++i)
        {
            int idx = sv.Index(i);
            S v = sv._val[idx];
            if (v != S.Zero)
            {
                R val = R.CreateTruncating(v);
                _mem[e].Idx = idx;
                _mem[e].Val = val;
                if (val != R.Zero)
                {
                    ++e;
                    ++nnz;
                }
            }
        }
        SetSize(nnz);
        return this;
    }

    /// <summary>scale and assign: this = sv * 2^scaleExp</summary>
    public SVectorBase<R> ScaleAssign(int scaleExp, SVectorBase<R> sv)
    {
        if (!ReferenceEquals(this, sv))
        {
            int n = sv.Size;
            Debug.Assert(n <= Max);
            int nnz = 0;
            for (int i = 0; i < n; ++i)
            {
                ref Nonzero<R> d = ref _mem[_off + nnz];
                d.Val = Spx.Ldexp(sv.Value(i), scaleExp);
                d.Idx = sv.Index(i);
                if (d.Val != R.Zero)
                    ++nnz;
            }
            SetSize(nnz);
        }
        return this;
    }

    /// <summary>scale and assign: this[i] = sv[i] * 2^(+-scaleExp[index])</summary>
    public SVectorBase<R> ScaleAssign(ReadOnlySpan<int> scaleExp, SVectorBase<R> sv, bool negateExp = false)
    {
        if (!ReferenceEquals(this, sv))
        {
            int n = sv.Size;
            Debug.Assert(n <= Max);
            int nnz = 0;
            if (negateExp)
            {
                for (int i = 0; i < n; ++i)
                {
                    ref Nonzero<R> d = ref _mem[_off + nnz];
                    d.Val = Spx.Ldexp(sv.Value(i), -scaleExp[sv.Index(i)]);
                    d.Idx = sv.Index(i);
                    if (d.Val != R.Zero)
                        ++nnz;
                }
            }
            else
            {
                for (int i = 0; i < n; ++i)
                {
                    ref Nonzero<R> d = ref _mem[_off + nnz];
                    d.Val = Spx.Ldexp(sv.Value(i), scaleExp[sv.Index(i)]);
                    d.Idx = sv.Index(i);
                    if (d.Val != R.Zero)
                        ++nnz;
                }
            }
            SetSize(nnz);
        }
        return this;
    }

    /// <summary>Assignment from index and value arrays (zeros are skipped).</summary>
    public SVectorBase<R> AssignArray<S>(ReadOnlySpan<S> rowValues, ReadOnlySpan<int> rowIndices, int rowSize)
        where S : struct, INumber<S>
    {
        Debug.Assert(rowSize <= Max);
        int nnz = 0;
        for (int i = 0; i < rowSize; ++i)
        {
            ref Nonzero<R> d = ref _mem[_off + nnz];
            d.Val = R.CreateTruncating(rowValues[i]);
            d.Idx = rowIndices[i];
            if (d.Val != R.Zero)
                ++nnz;
        }
        SetSize(nnz);
        return this;
    }

    /// <summary>The memory array (C++ mem()).</summary>
    internal Nonzero<R>[] Mem => _mem;

    /// <summary>The offset of the first nonzero in <see cref="Mem"/>.</summary>
    internal int MemOffset => _off;

    /// <summary>Set the number of nonzeros.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void SetSize(int s)
    {
        Debug.Assert(_mem.Length > 0 || s == 0);
        _memused = s;
    }

    /// <summary>Set the maximum number of nonzeros.</summary>
    public void SetMax(int m)
    {
        _memsize = m;
    }

    /// <summary>Set the memory area where the nonzeros will be stored (size is reset to 0).</summary>
    public void SetMem(int n, Nonzero<R>[] elmem, int off)
    {
        Debug.Assert(n >= 0);
        _mem = elmem;
        _off = off;
        _memused = 0;
        _memsize = n;
    }

    /// <summary>consistency check</summary>
    public virtual bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        int mySize = Size;
        int myMax = Max;
        if (mySize < 0 || myMax < 0 || mySize > myMax)
            return Spx.MsgInconsistent("SVectorBase");
        for (int i = 1; i < mySize; ++i)
            for (int j = 0; j < i; ++j)
                if (_mem[_off + i].Idx == _mem[_off + j].Idx && _mem[_off + i].Val != R.Zero)
                    return Spx.MsgInconsistent("SVectorBase");
#endif
        return true;
    }

    /// <summary>checks whether the vector contains NaNs</summary>
    public bool HasNaNs()
    {
        if (!Num<R>.IsFloatingPoint)
            return false;
        for (int i = 0; i < Size; ++i)
            if (R.IsNaN(_mem[_off + i].Val))
                return true;
        return false;
    }

    /// <summary>checks whether the vector contains infinite values</summary>
    public bool HasInfs()
    {
        if (!Num<R>.IsFloatingPoint)
            return false;
        for (int i = 0; i < Size; ++i)
            if (R.IsInfinity(_mem[_off + i].Val))
                return true;
        return false;
    }

    /// <summary>returns sv * x as a new dynamic sparse vector</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static DSVectorBase<R> operator *(SVectorBase<R> v, R x)
    {
        int n = v.Size;
        var res = new DSVectorBase<R>(n);
        for (int i = 0; i < n; ++i)
            res.Add(v.Index(i), v.Value(i) * x);
        return res;
    }

    /// <summary>Output "a x0 + b x1 ..."</summary>
    public void Print(OStream os)
    {
        int n = Size;
        for (int i = 0, j = 0; i < n; ++i)
        {
            if (j != 0)
            {
                if (Value(i) < R.Zero)
                    os.Write(" - ").Write(-Value(i));
                else
                    os.Write(" + ").Write(Value(i));
            }
            else
                os.Write(Value(i));

            os.Write(" x").Write(Index(i));
            j = 1;

            if ((i + 1) % 4 == 0)
                os.Write("\n\t");
        }
    }

    public override string ToString()
    {
        var sb = new StringBuilder();
        Print(OStream.ForString(sb));
        return sb.ToString();
    }
}

/// <summary>Dynamic sparse vector: <see cref="SVectorBase{R}"/> with automatic memory management.</summary>
public class DSVectorBase<R> : SVectorBase<R> where R : struct, INumber<R>
{
    /// <summary>Creates a DSVectorBase ready to hold <paramref name="n"/> nonzeros (grows automatically).</summary>
    public DSVectorBase(int n = 8) : base()
    {
        AllocMem(n < 1 ? 2 : n);
    }

    /// <summary>Copy constructor from a sparse vector.</summary>
    public DSVectorBase(SVectorBase<R> old) : base()
    {
        AllocMem(old.Size);
        base.Assign(old);
    }

    /// <summary>Copy constructor from a sparse vector of another number type.</summary>
    public static DSVectorBase<R> From<S>(SVectorBase<S> old) where S : struct, INumber<S>
    {
        var res = new DSVectorBase<R>(old.Size);
        res.Assign(old);
        return res;
    }

    /// <summary>Constructs from a dense vector.</summary>
    public DSVectorBase(VectorBase<R> vec) : base()
    {
        AllocMem(vec.Dim < 1 ? 2 : vec.Dim);
        base.Assign(vec);
    }

    /// <summary>Constructs from a semi-sparse vector.</summary>
    public DSVectorBase(SSVectorBase<R> old) : base()
    {
        AllocMem(old.Size < 1 ? 2 : old.Size);
        base.Assign(old);
    }

    private void AllocMem(int n)
    {
        SetMem(n, new Nonzero<R>[n], 0);
    }

    private void MakeMem(int n)
    {
        Debug.Assert(n >= 0);
        if (Max - Size < n)
        {
            Debug.Assert(Size + n > 0);
            SetMax(Size + n);
        }
    }

    /// <summary>Assignment operator (grows memory as needed).</summary>
    public new DSVectorBase<R> Assign(SVectorBase<R> vec)
    {
        if (!ReferenceEquals(this, vec))
        {
            Clear();
            MakeMem(vec.Size);
            base.Assign(vec);
        }
        return this;
    }

    /// <summary>Assignment operator from another number type (grows memory as needed).</summary>
    public new DSVectorBase<R> Assign<S>(SVectorBase<S> vec) where S : struct, INumber<S>
    {
        if (!ReferenceEquals(this, vec))
        {
            Clear();
            MakeMem(vec.Size);
            base.Assign(vec);
        }
        return this;
    }

    /// <summary>Assignment operator from a dense vector.</summary>
    public new DSVectorBase<R> Assign<S>(VectorBase<S> vec) where S : struct, INumber<S>
    {
        Clear();
        SetMax(vec.Dim);
        base.Assign(vec);
        return this;
    }

    /// <summary>Assignment operator from a semi-sparse vector.</summary>
    public new DSVectorBase<R> Assign<S>(SSVectorBase<S> vec) where S : struct, INumber<S>
    {
        Clear();
        MakeMem(vec.Size);
        base.Assign(vec);
        return this;
    }

    /// <summary>Append nonzeros of <paramref name="vec"/> (clears this vector first, as in C++).</summary>
    public new void Add(SVectorBase<R> vec)
    {
        Clear();
        MakeMem(vec.Size);
        base.Add(vec);
    }

    /// <summary>Append one nonzero (i, v).</summary>
    public new void Add(int i, R v)
    {
        MakeMem(1);
        base.Add(i, v);
    }

    /// <summary>Append one uninitialized nonzero.</summary>
    public new void Add(int i)
    {
        MakeMem(1);
        base.Add(i);
    }

    /// <summary>Append <paramref name="n"/> nonzeros.</summary>
    public new void Add(int n, ReadOnlySpan<int> i, ReadOnlySpan<R> v)
    {
        MakeMem(n);
        base.Add(n, i, v);
    }

    /// <summary>Reset nonzero memory to &gt;= <paramref name="newmax"/> (at least Size).</summary>
    public new void SetMax(int newmax = 1)
    {
        int siz = Size;
        int len = newmax < siz ? siz : newmax;

        if (len == Max)
            return;

        var newmem = new Nonzero<R>[len];
        Array.Copy(_mem, _off, newmem, 0, siz);
        SetMem(len, newmem, 0);
        SetSize(siz);
    }

    public override bool IsConsistent() => base.IsConsistent();
}

/// <summary>Sparse vector e_i: a single nonzero with value 1.</summary>
public sealed class UnitVectorBase<R> : SVectorBase<R> where R : struct, INumber<R>
{
    public UnitVectorBase(int i = 0) : base(1, new Nonzero<R>[1], 0)
    {
        base.Add(i, R.One);
    }

    public UnitVectorBase(UnitVectorBase<R> rhs) : base(1, new Nonzero<R>[1], 0)
    {
        _mem[0] = rhs._mem[0];
        SetSize(1);
    }

    /// <summary>returns value = 1 (n must be 0)</summary>
    public new R Value(int n)
    {
        Debug.Assert(n == 0);
        return R.One;
    }

    public UnitVectorBase<R> Assign(UnitVectorBase<R> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            _mem[0] = rhs._mem[0];
            SetSize(1);
        }
        return this;
    }
}
