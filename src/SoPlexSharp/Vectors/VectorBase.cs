// Port of vectorbase.h and the VectorBase parts of basevectors.h (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>Sparse vector nonzero element (index and value).</summary>
[StructLayout(LayoutKind.Sequential)]
public struct Nonzero<R> where R : struct, INumber<R>
{
    /// <summary>Value of nonzero element.</summary>
    public R Val;
    /// <summary>Index of nonzero element.</summary>
    public int Idx;

    public Nonzero(int idx, R val)
    {
        Idx = idx;
        Val = val;
    }
}

/// <summary>
/// Dense vector. Provides dense linear algebra vectors with value semantics of the C++ class: assignment is
/// done with <see cref="Assign(VectorBase{R})"/>, arithmetic in place with the compound operators.
/// </summary>
public class VectorBase<R> where R : struct, INumber<R>
{
    /// <summary>Values of vector (capacity may exceed the dimension).</summary>
    internal R[] _val;
    /// <summary>Dimension of vector.</summary>
    internal int _dim;

    public VectorBase()
    {
        _val = [];
        _dim = 0;
    }

    /// <summary>Constructs a zero vector of dimension <paramref name="dimen"/>.</summary>
    public VectorBase(int dimen)
    {
        _val = dimen > 0 ? new R[dimen] : [];
        _dim = dimen;
    }

    /// <summary>Construct from values (copies the values).</summary>
    public VectorBase(int dimen, ReadOnlySpan<R> p)
    {
        _val = p[..dimen].ToArray();
        _dim = dimen;
    }

    /// <summary>Copy constructor.</summary>
    public VectorBase(VectorBase<R> vec)
    {
        _val = vec._val.AsSpan(0, vec._dim).ToArray();
        _dim = vec._dim;
    }

    /// <summary>Converting constructor (e.g. Real to Rational and vice versa).</summary>
    public static VectorBase<R> From<S>(VectorBase<S> vec) where S : struct, INumber<S>
    {
        var res = new VectorBase<R>();
        res.Assign(vec);
        return res;
    }

    /// <summary>Assignment operator (copy).</summary>
    public VectorBase<R> Assign(VectorBase<R> vec)
    {
        if (!ReferenceEquals(this, vec))
        {
            EnsureCapacity(vec._dim);
            Array.Copy(vec._val, _val, vec._dim);
            if (vec._dim < _dim)
                Array.Clear(_val, vec._dim, _dim - vec._dim);
            _dim = vec._dim;
        }
        return this;
    }

    /// <summary>Assignment operator converting between number types.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public VectorBase<R> Assign<S>(VectorBase<S> vec) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
            return Assign(Unsafe.As<VectorBase<R>>(vec));

        EnsureCapacity(vec._dim);
        for (int i = 0; i < vec._dim; i++)
            _val[i] = R.CreateTruncating(vec._val[i]);
        if (vec._dim < _dim)
            Array.Clear(_val, vec._dim, _dim - vec._dim);
        _dim = vec._dim;
        return this;
    }

    private void EnsureCapacity(int n)
    {
        if (_val.Length < n)
        {
            var nv = new R[n];
            Array.Copy(_val, nv, Math.Min(_dim, n));
            _val = nv;
        }
    }

    /// <summary>scale and assign: this = vec * 2^scaleExp</summary>
    public VectorBase<R> ScaleAssign(int scaleExp, VectorBase<R> vec)
    {
        if (!ReferenceEquals(this, vec))
        {
            Debug.Assert(Dim == vec.Dim);
            int dimen = Dim;
            for (int i = 0; i < dimen; i++)
                _val[i] = Spx.Ldexp(vec._val[i], scaleExp);
        }
        return this;
    }

    /// <summary>scale and assign: this[i] = vec[i] * 2^(+-scaleExp[i])</summary>
    public VectorBase<R> ScaleAssign(ReadOnlySpan<int> scaleExp, VectorBase<R> vec, bool negateExp = false)
    {
        if (!ReferenceEquals(this, vec))
        {
            Debug.Assert(Dim == vec.Dim);
            int dimen = Dim;
            if (negateExp)
            {
                for (int i = 0; i < dimen; i++)
                    _val[i] = Spx.Ldexp(vec._val[i], -scaleExp[i]);
            }
            else
            {
                for (int i = 0; i < dimen; i++)
                    _val[i] = Spx.Ldexp(vec._val[i], scaleExp[i]);
            }
        }
        return this;
    }

    /// <summary>Assignment operator: sets all values to 0 except the nonzeros of <paramref name="vec"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public VectorBase<R> Assign<S>(SVectorBase<S> vec) where S : struct, INumber<S>
    {
        int n = vec.Size;
        Clear();
        for (int i = 0; i < n; ++i)
        {
            Debug.Assert(vec.Index(i) < Dim);
            _val[vec.Index(i)] = Conv<S>(vec.Value(i));
        }
        return this;
    }

    /// <summary>Assign values of <paramref name="vec"/>: all other values remain unchanged (C++ assign()).</summary>
    public VectorBase<R> AssignValues<S>(SVectorBase<S> vec) where S : struct, INumber<S>
    {
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            Debug.Assert(vec.Index(i) < Dim);
            _val[vec.Index(i)] = Conv<S>(vec.Value(i));
        }
        return this;
    }

    /// <summary>Assignment operator: sets all values to 0 except the nonzeros of <paramref name="vec"/>.</summary>
    public VectorBase<R> Assign<S>(SSVectorBase<S> vec) where S : struct, INumber<S>
    {
        if (vec.IsSetup())
        {
            Clear();
            AssignValues(vec);
        }
        else
            Assign((VectorBase<S>)vec);
        return this;
    }

    /// <summary>Assign values of <paramref name="vec"/>: all other values remain unchanged (C++ assign()).</summary>
    public VectorBase<R> AssignValues<S>(SSVectorBase<S> vec) where S : struct, INumber<S>
    {
        Debug.Assert(vec.Dim <= Dim);
        if (vec.IsSetup())
        {
            int[] idx = vec._iset._idx;
            S[] vval = vec._val;
            for (int i = vec.Size - 1, k = 0; i >= 0; --i, ++k)
                _val[idx[k]] = Conv<S>(vval[idx[k]]);
        }
        else
            Assign((VectorBase<S>)vec);
        return this;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static R Conv<S>(S s) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
            return Unsafe.As<S, R>(ref s);
        return R.CreateTruncating(s);
    }

    /// <summary>Dimension of vector.</summary>
    public int Dim
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _dim;
    }

    /// <summary>Return <paramref name="n"/>'th value by reference.</summary>
    public ref R this[int n]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            Debug.Assert(n >= 0 && n < _dim);
            return ref _val[n];
        }
    }

    /// <summary>Equality operator (element-wise).</summary>
    public bool ValueEquals(VectorBase<R> other)
        => _dim == other._dim && _val.AsSpan(0, _dim).SequenceEqual(other._val.AsSpan(0, other._dim));

    /// <summary>Values as span (C++ get_ptr()/vec()).</summary>
    public Span<R> AsSpan()
    {
        return _val.AsSpan(0, _dim);
    }

    /// <summary>The underlying value array (length may exceed Dim).</summary>
    internal R[] Values => _val;

    /// <summary>Set vector to contain all-zeros (keeping the same length)</summary>
    public void Clear()
    {
        Array.Clear(_val, 0, _dim);
    }

    /// <summary>Addition.</summary>
    public void operator +=(VectorBase<R> vec) => PlusAssign(vec);

    /// <summary>In-place PlusAssign (C++ operator+=).</summary>
    public void PlusAssign(VectorBase<R> vec)
    {
        Debug.Assert(Dim == vec.Dim);
        int dimen = Dim;
        R[] v = _val, w = vec._val;
        for (int i = 0; i < dimen; i++)
            v[i] += w[i];
    }

    /// <summary>Addition of a sparse vector.</summary>
    public void operator +=(SVectorBase<R> vec) => PlusAssign(vec);

    /// <summary>In-place PlusAssign (C++ operator+=).</summary>
    public void PlusAssign(SVectorBase<R> vec)
    {
        Nonzero<R>[] m = vec._mem;
        int off = vec._off;
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            Debug.Assert(m[off + i].Idx >= 0 && m[off + i].Idx < Dim);
            _val[m[off + i].Idx] += m[off + i].Val;
        }
    }

    /// <summary>Addition of a semi-sparse vector.</summary>
    public void operator +=(SSVectorBase<R> vec) => PlusAssign(vec);

    /// <summary>In-place PlusAssign (C++ operator+=).</summary>
    public void PlusAssign(SSVectorBase<R> vec)
    {
        Debug.Assert(Dim == vec.Dim);
        if (vec.IsSetup())
        {
            for (int i = vec.Size - 1; i >= 0; --i)
                _val[vec.Index(i)] += vec.Value(i);
        }
        else
        {
            for (int i = Dim - 1; i >= 0; --i)
                _val[i] += vec._val[i];
        }
    }

    /// <summary>Subtraction.</summary>
    public void operator -=(VectorBase<R> vec) => MinusAssign(vec);

    /// <summary>In-place MinusAssign (C++ operator-=).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void MinusAssign(VectorBase<R> vec)
    {
        Debug.Assert(Dim == vec.Dim);
        int dimen = Dim;
        R[] v = _val, w = vec._val;
        for (int i = 0; i < dimen; i++)
            v[i] -= w[i];
    }

    /// <summary>Subtraction of a sparse vector.</summary>
    public void operator -=(SVectorBase<R> vec) => MinusAssign(vec);

    /// <summary>In-place MinusAssign (C++ operator-=).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void MinusAssign(SVectorBase<R> vec)
    {
        Nonzero<R>[] m = vec._mem;
        int off = vec._off;
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            Debug.Assert(m[off + i].Idx >= 0 && m[off + i].Idx < Dim);
            _val[m[off + i].Idx] -= m[off + i].Val;
        }
    }

    /// <summary>Subtraction of a semi-sparse vector.</summary>
    public void operator -=(SSVectorBase<R> vec) => MinusAssign(vec);

    /// <summary>In-place MinusAssign (C++ operator-=).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void MinusAssign(SSVectorBase<R> vec)
    {
        Debug.Assert(Dim == vec.Dim);
        if (vec.IsSetup())
        {
            for (int i = vec.Size - 1; i >= 0; --i)
                _val[vec.Index(i)] -= vec.Value(i);
        }
        else
        {
            for (int i = Dim - 1; i >= 0; --i)
                _val[i] -= vec._val[i];
        }
    }

    /// <summary>Scaling.</summary>
    public void operator *=(R x) => MulAssign(x);

    /// <summary>In-place scaling (C++ operator*=).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void MulAssign(R x)
    {
        int dimen = Dim;
        R[] v = _val;
        for (int i = 0; i < dimen; i++)
            v[i] *= x;
    }

    /// <summary>Division.</summary>
    public void operator /=(R x) => DivAssign(x);

    /// <summary>In-place division (C++ operator/=).</summary>
    public void DivAssign(R x)
    {
        Debug.Assert(x != R.Zero);
        int dimen = Dim;
        R[] v = _val;
        for (int i = 0; i < dimen; i++)
            v[i] /= x;
    }

    /// <summary>Inner product.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static R operator *(VectorBase<R> a, VectorBase<R> vec)
    {
        Debug.Assert(vec.Dim == a.Dim);
        var x = new StableSum<R>();
        int dimen = a.Dim;
        R[] v = a._val, w = vec._val;
        for (int i = 0; i < dimen; i++)
            x.Add(v[i] * w[i]);
        return x.Value;
    }

    /// <summary>Inner product with a sparse vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static R operator *(VectorBase<R> a, SVectorBase<R> vec)
    {
        Debug.Assert(a.Dim >= vec.Dim());
        var x = new StableSum<R>();
        Nonzero<R>[] m = vec._mem;
        int off = vec._off;
        R[] v = a._val;
        for (int i = vec.Size - 1; i >= 0; --i)
            x.Add(v[m[off + i].Idx] * m[off + i].Val);
        return x.Value;
    }

    /// <summary>Inner product with a semi-sparse vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static R operator *(VectorBase<R> a, SSVectorBase<R> vec)
    {
        Debug.Assert(a.Dim == vec.Dim);
        if (vec.IsSetup())
        {
            int[] idx = vec._iset._idx;
            var x = new StableSum<R>();
            R[] v = a._val, w = vec._val;
            for (int i = vec.Size - 1, k = 0; i >= 0; --i, ++k)
                x.Add(v[idx[k]] * w[idx[k]]);
            return x.Value;
        }
        return a * (VectorBase<R>)vec;
    }

    /// <summary>Maximum absolute value, i.e., infinity norm.</summary>
    public R MaxAbs()
    {
        Debug.Assert(Dim > 0);
        R maxi = R.Abs(_val[0]);
        for (int i = 1; i < _dim; i++)
        {
            R a = R.Abs(_val[i]);
            if (maxi < a)
                maxi = a;
        }
        Debug.Assert(maxi >= R.Zero);
        return maxi;
    }

    /// <summary>Minimum absolute value.</summary>
    public R MinAbs()
    {
        Debug.Assert(Dim > 0);
        R mini = R.Abs(_val[0]);
        for (int i = 1; i < _dim; i++)
        {
            R a = R.Abs(_val[i]);
            if (a < mini)
                mini = a;
        }
        Debug.Assert(mini >= R.Zero);
        return mini;
    }

    /// <summary>Floating point approximation of euclidian norm (without any approximation guarantee).</summary>
    public R Length() => Spx.Sqrt(Length2());

    /// <summary>Squared norm.</summary>
    public R Length2() => this * this;

    /// <summary>Addition of scaled vector.</summary>
    public VectorBase<R> MultAdd(R x, VectorBase<R> vec)
    {
        Debug.Assert(vec.Dim == Dim);
        int dimen = Dim;
        R[] v = _val, w = vec._val;
        for (int i = 0; i < dimen; i++)
            v[i] += x * w[i];
        return this;
    }

    /// <summary>Addition of scaled sparse vector.</summary>
    public VectorBase<R> MultAdd(R x, SVectorBase<R> vec)
    {
        Nonzero<R>[] m = vec._mem;
        int off = vec._off;
        R[] v = _val;
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            Debug.Assert(m[off + i].Idx < Dim);
            v[m[off + i].Idx] += x * m[off + i].Val;
        }
        return this;
    }

    /// <summary>Subtraction of scaled sparse vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public VectorBase<R> MultSub(R x, SVectorBase<R> vec)
    {
        Nonzero<R>[] m = vec._mem;
        int off = vec._off;
        R[] v = _val;
        for (int i = vec.Size - 1; i >= 0; --i)
        {
            Debug.Assert(m[off + i].Idx < Dim);
            v[m[off + i].Idx] -= x * m[off + i].Val;
        }
        return this;
    }

    /// <summary>Addition of scaled semi-sparse vector.</summary>
    public VectorBase<R> MultAdd(R x, SSVectorBase<R> vec)
    {
        Debug.Assert(vec.Dim <= Dim);
        R[] v = _val, w = vec._val;
        if (vec.IsSetup())
        {
            int[] idx = vec._iset._idx;
            for (int i = vec.Size - 1; i >= 0; --i)
                v[idx[i]] += x * w[idx[i]];
        }
        else
        {
            Debug.Assert(vec.Dim == Dim);
            for (int i = Dim - 1; i >= 0; --i)
                v[i] += x * w[i];
        }
        return this;
    }

    /// <summary>Capacity of the value storage (C++ memSize()).</summary>
    public int MemSize => _val.Length;

    /// <summary>Resets the dimension to <paramref name="newdim"/>; new entries are zero.</summary>
    public void ReDim(int newdim, bool setZero = true)
    {
        if (newdim > _val.Length)
        {
            // std::vector growth when the capacity is exceeded: max(newdim, 2 * size); growing to exactly newdim
            // would make repeated reDim(num()) calls (e.g. LPColSetBase.Add while reading an LP) quadratic
            var nv = new R[Math.Max(newdim, (int)Math.Min(2L * _dim, Array.MaxLength))];
            Array.Copy(_val, nv, _dim);
            _val = nv;
        }
        else if (newdim > _dim)
        {
            // std::vector::resize value-initializes new elements
            Array.Clear(_val, _dim, newdim - _dim);
        }
        _dim = newdim;
    }

    /// <summary>Resets the memory size (capacity) to <paramref name="newsize"/> (C++ reSize()).</summary>
    public void ReSize(int newsize)
    {
        Debug.Assert(newsize > Dim);
        if (newsize > _val.Length)
        {
            var nv = new R[newsize];
            Array.Copy(_val, nv, _dim);
            _val = nv;
        }
    }

    /// <summary>vec1 - vec2</summary>
    public static VectorBase<R> operator -(VectorBase<R> a, VectorBase<R> vec)
    {
        Debug.Assert(vec.Dim == a.Dim);
        var res = new VectorBase<R>(a.Dim);
        for (int i = 0; i < a.Dim; i++)
            res._val[i] = a._val[i] - vec._val[i];
        return res;
    }

    /// <summary>vec1 + vec2</summary>
    public static VectorBase<R> operator +(VectorBase<R> a, VectorBase<R> v)
    {
        Debug.Assert(v.Dim == a.Dim);
        var res = new VectorBase<R>(a.Dim);
        for (int i = 0; i < a.Dim; i++)
            res._val[i] = a._val[i] + v._val[i];
        return res;
    }

    /// <summary>negation</summary>
    public static VectorBase<R> operator -(VectorBase<R> vec)
    {
        var res = new VectorBase<R>(vec.Dim);
        for (int i = 0; i < vec.Dim; i++)
            res._val[i] = -vec._val[i];
        return res;
    }

    /// <summary>sv - w (dense result)</summary>
    public static VectorBase<R> operator -(SVectorBase<R> v, VectorBase<R> w)
    {
        int d = w.Dim;
        var res = new VectorBase<R>(d);
        for (int i = 0; i < d; ++i)
            res._val[i] = -w._val[i];
        res.PlusAssign(v);
        return res;
    }

    /// <summary>Consistency check.</summary>
    public virtual bool IsConsistent() => true;

    /// <summary>Output "(v0, v1, ...)"</summary>
    public void Print(OStream s)
    {
        int d = Dim - 1;
        int i;
        s.Write('(');
        for (i = 0; i < d; ++i)
            s.Write(_val[i]).Write(", ");
        if (Dim > 0)
            s.Write(_val[i]);
        s.Write(')');
    }

    public override string ToString()
    {
        var sb = new StringBuilder();
        Print(OStream.ForString(sb));
        return sb.ToString();
    }
}
