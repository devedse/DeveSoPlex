// Port of ssvectorbase.h and the SSVectorBase parts of basevectors.h (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace SoPlexSharp;

/// <summary>
/// Semi sparse vector: a dense <see cref="VectorBase{R}"/> whose nonzero indices can additionally be stored in an
/// index set. Only elements with absolute value &gt; epsilon are considered nonzero. The vector is either
/// "setup" (index set valid) or not.
/// </summary>
public class SSVectorBase<R> : VectorBase<R> where R : struct, INumber<R>
{
    /// <summary>index set of nonzeros (C++ base class IdxSet)</summary>
    internal readonly IdxSet _iset;
    /// <summary>Is the SSVectorBase set up?</summary>
    internal bool _setupStatus;
    protected Tolerances? _tolerances;

    /// <summary>Constructs a zero vector of dimension <paramref name="pDim"/>.</summary>
    public SSVectorBase(int pDim, Tolerances? tol = null) : base(pDim)
    {
        int len = pDim < 1 ? 1 : pDim;
        _iset = new IdxSet(len, new int[len]);
        _setupStatus = true;
        _tolerances = tol;
    }

    /// <summary>Copy constructor.</summary>
    public SSVectorBase(SSVectorBase<R> vec) : base(vec)
    {
        _setupStatus = vec._setupStatus;
        int len = vec.Dim < 1 ? 1 : vec.Dim;
        _iset = new IdxSet(len, new int[len]);
        _iset.Assign(vec._iset);
        _tolerances = vec._tolerances;
    }

    /// <summary>Constructs a non-setup copy of a dense vector.</summary>
    public SSVectorBase(VectorBase<R> vec) : base(vec)
    {
        _setupStatus = false;
        int len = vec.Dim < 1 ? 1 : vec.Dim;
        _iset = new IdxSet(len, new int[len]);
    }

    private void SetMaxIdx(int newmax)
    {
        Debug.Assert(newmax != 0);
        Debug.Assert(newmax >= _iset.Size);
        _iset._len = newmax;
        Array.Resize(ref _iset._idx, newmax);
    }

    public virtual void SetTolerances(Tolerances? newTolerances) => _tolerances = newTolerances;

    public Tolerances? GetTolerances() => _tolerances;

    /// <summary>Only used in slufactor.hpp.</summary>
    public R[] GetPtr() => _val;

    /// <summary>Returns setup status.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsSetup() => _setupStatus;

    /// <summary>Returns the non-zero epsilon used.</summary>
    public R GetEpsilon()
    {
        return _tolerances == null ? R.Zero : R.CreateTruncating(_tolerances.Epsilon);
    }

    /// <summary>Makes SSVectorBase not setup.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void UnSetup() => _setupStatus = false;

    /// <summary>Initializes nonzero indices for elements with absolute values above epsilon and sets all other elements to 0.</summary>
    public void Setup()
    {
        if (!IsSetup())
        {
            int d = Dim;
            R eps = GetEpsilon();
            R[] v = _val;
            int[] idx = _iset._idx;
            int num = 0;
            int i = 0;

            if (typeof(R) == typeof(double))
                num = SetupDense(Unsafe.As<double[]>(v), idx, d, Unsafe.As<R, double>(ref eps), ref i);

            for (; i < d; ++i)
            {
                ref R vi = ref Arr.At(v, i);

                if (R.Abs(vi) > eps)
                    Arr.At(idx, num++) = i;
                else
                    vi = R.Zero;
            }

            _iset._num = num;
            _setupStatus = true;
            Debug.Assert(IsConsistent());
        }
    }

    /// <summary>
    /// Vectorized part of <see cref="Setup"/> for doubles: processes whole vectors of entries from index
    /// <paramref name="i"/> on, records the indices with |v[i]| &gt; eps in increasing order and sets the other entries
    /// to +0.0, exactly as the scalar loop (NaN compares false and is zeroed as well); returns the number of indices
    /// recorded and advances <paramref name="i"/> to the first entry left for the scalar loop.
    /// </summary>
    private static int SetupDense(double[] v, int[] idx, int d, double eps, ref int i)
    {
        ref double vr = ref MemoryMarshal.GetArrayDataReference(v);
        ref int ir = ref MemoryMarshal.GetArrayDataReference(idx);
        int num = 0;
        int k = i;
        if (Vector256.IsHardwareAccelerated)
        {
            Vector256<double> veps = Vector256.Create(eps);
            for (; k <= d - Vector256<double>.Count; k += Vector256<double>.Count)
            {
                Vector256<double> x = Vector256.LoadUnsafe(ref vr, (nuint)k);
                Vector256<double> big = Vector256.GreaterThan(Vector256.Abs(x), veps);
                if (Vector256.AndNot(x, big).AsUInt64() != Vector256<ulong>.Zero)
                    Vector256.BitwiseAnd(x, big).StoreUnsafe(ref vr, (nuint)k);
                for (uint mask = big.ExtractMostSignificantBits(); mask != 0; mask &= mask - 1)
                    Unsafe.Add(ref ir, num++) = k + BitOperations.TrailingZeroCount(mask);
            }
        }
        else if (Vector128.IsHardwareAccelerated)
        {
            Vector128<double> veps = Vector128.Create(eps);
            for (; k <= d - Vector128<double>.Count; k += Vector128<double>.Count)
            {
                Vector128<double> x = Vector128.LoadUnsafe(ref vr, (nuint)k);
                Vector128<double> big = Vector128.GreaterThan(Vector128.Abs(x), veps);
                if (Vector128.AndNot(x, big).AsUInt64() != Vector128<ulong>.Zero)
                    Vector128.BitwiseAnd(x, big).StoreUnsafe(ref vr, (nuint)k);
                for (uint mask = big.ExtractMostSignificantBits(); mask != 0; mask &= mask - 1)
                    Unsafe.Add(ref ir, num++) = k + BitOperations.TrailingZeroCount(mask);
            }
        }

        i = k;
        return num;
    }

    /// <summary>Forces setup status (the nonzero indices must have been computed externally).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ForceSetup()
    {
#if DEBUG
        int d = Dim;
        var entry = new bool[d];
        Debug.Assert(_iset._num >= 0 && _iset._num <= d);
        for (int i = 0; i < _iset._num; ++i)
        {
            int ii = _iset._idx[i];
            Debug.Assert(ii >= 0 && ii < d);
            Debug.Assert(_val[ii] != R.Zero);
            Debug.Assert(!entry[ii]);
            entry[ii] = true;
        }
        for (int i = 0; i < d; ++i)
            if (!entry[i])
                Debug.Assert(Spx.IsPlusZero(_val[i]));
#endif
        _setupStatus = true;
    }

    /// <summary>Returns index of the <paramref name="n"/>'th nonzero element.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int Index(int n)
    {
        Debug.Assert(IsSetup());
        Debug.Assert(n >= 0 && n < _iset._num);
        return _iset._idx[n];
    }

    /// <summary>Returns value of the <paramref name="n"/>'th nonzero element.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R Value(int n)
    {
        Debug.Assert(IsSetup());
        Debug.Assert(n >= 0 && n < Size);
        return _val[_iset._idx[n]];
    }

    /// <summary>Finds the position of index <paramref name="i"/> in the IdxSet, or -1.</summary>
    public int Pos(int i)
    {
        Debug.Assert(IsSetup());
        return _iset.Pos(i);
    }

    /// <summary>Returns the number of nonzeros.</summary>
    public int Size
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            Debug.Assert(IsSetup());
            return _iset._num;
        }
    }

    /// <summary>Adds nonzero (<paramref name="i"/>, <paramref name="x"/>) (index must not exist yet).</summary>
    public void Add(int i, R x)
    {
        Debug.Assert(_val[i] == R.Zero);
        Debug.Assert(Pos(i) < 0);
        _iset.AddIdx(i);
        _val[i] = x;
    }

    /// <summary>Sets <paramref name="i"/>'th element to <paramref name="x"/>.</summary>
    public void SetValue(int i, R x)
    {
        Debug.Assert(i >= 0 && i < Dim);

        if (IsSetup())
        {
            int n = Pos(i);

            if (n < 0)
            {
                if (R.Abs(x) > GetEpsilon())
                    _iset.Add(1, [i]);
            }
            else if (x == R.Zero)
                ClearNum(n);
        }

        _val[i] = x;
        Debug.Assert(IsConsistent());
    }

    /// <summary>Scale <paramref name="i"/>'th element by 2^<paramref name="scaleExp"/>.</summary>
    public void ScaleValue(int i, int scaleExp)
    {
        Debug.Assert(i >= 0 && i < Dim);
        _val[i] = Spx.Ldexp(_val[i], scaleExp);
        Debug.Assert(IsConsistent());
    }

    /// <summary>Clears element <paramref name="i"/>.</summary>
    public void ClearIdx(int i)
    {
        if (IsSetup())
        {
            int n = Pos(i);
            if (n >= 0)
                _iset.Remove(n);
        }

        _val[i] = R.Zero;
        Debug.Assert(IsConsistent());
    }

    /// <summary>Sets <paramref name="n"/>'th nonzero element to 0 (index n must exist).</summary>
    public void ClearNum(int n)
    {
        Debug.Assert(IsSetup());
        Debug.Assert(Index(n) >= 0);
        _val[Index(n)] = R.Zero;
        _iset.Remove(n);
        Debug.Assert(IsConsistent());
    }

    /// <summary>Returns <paramref name="i"/>'th value.</summary>
    public new R this[int i]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _val[i];
    }

    /// <summary>Returns array indices (C++ indexMem()).</summary>
    public int[] IndexMem => _iset._idx;

    /// <summary>Returns array values (C++ values()).</summary>
    public R[] ValuesArray => _val;

    /// <summary>Returns indices (C++ indices()).</summary>
    public IdxSet Indices => _iset;

    /// <summary>Returns array indices and unsetups the vector.</summary>
    public int[] AltIndexMem()
    {
        UnSetup();
        return _iset._idx;
    }

    /// <summary>Returns array values and unsetups the vector.</summary>
    public R[] AltValues()
    {
        UnSetup();
        return _val;
    }

    /// <summary>Returns indices and unsetups the vector.</summary>
    public IdxSet AltIndices()
    {
        UnSetup();
        return _iset;
    }

    /// <summary>Number of nonzeros stored (C++ IdxSet::size(), independent of setup status).</summary>
    internal int Num
    {
        get => _iset._num;
        set => _iset._num = value;
    }

    /// <summary>Addition.</summary>
    public new void operator +=(VectorBase<R> vec)
    {
        base.PlusAssign(vec);
        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Addition.</summary>
    public new void operator +=(SVectorBase<R> vec)
    {
        base.PlusAssign(vec);
        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Addition.</summary>
    public new void operator +=(SSVectorBase<R> vec)
    {
        Debug.Assert(vec.IsSetup());
        for (int i = vec.Size - 1; i >= 0; --i)
            _val[vec.Index(i)] += vec.Value(i);

        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Subtraction.</summary>
    public new void operator -=(VectorBase<R> vec)
    {
        base.MinusAssign(vec);
        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Subtraction.</summary>
    public new void operator -=(SVectorBase<R> vec)
    {
        base.MinusAssign(vec);
        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Subtraction.</summary>
    public new void operator -=(SSVectorBase<R> vec)
    {
        if (vec.IsSetup())
        {
            for (int i = vec.Size - 1; i >= 0; --i)
                _val[vec.Index(i)] -= vec.Value(i);
        }
        else
            base.MinusAssign((VectorBase<R>)vec);

        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
    }

    /// <summary>Scaling (vector must be setup).</summary>
    public new void operator *=(R x)
    {
        Debug.Assert(IsSetup());
        Debug.Assert(x != R.Zero);
        for (int i = Size - 1; i >= 0; --i)
            _val[Index(i)] *= x;
        Debug.Assert(IsConsistent());
    }

    /// <summary>Inner product (sets up this vector).</summary>
    public static R operator *(SSVectorBase<R> a, SSVectorBase<R> w)
    {
        a.Setup();
        var x = new StableSum<R>();
        int i = a.Size - 1;
        int j = w.Size - 1;

        // both x and w non-zero vectors?
        if (i >= 0 && j >= 0)
        {
            int vi = a.Index(i);
            int wj = w.Index(j);

            while (i != 0 && j != 0)
            {
                if (vi == wj)
                {
                    x.Add(a._val[vi] * w._val[wj]);
                    vi = a.Index(--i);
                    wj = w.Index(--j);
                }
                else if (vi > wj)
                    vi = a.Index(--i);
                else
                    wj = w.Index(--j);
            }

            // check remaining indices
            while (i != 0 && vi != wj)
                vi = a.Index(--i);

            while (j != 0 && vi != wj)
                wj = w.Index(--j);

            if (vi == wj)
                x.Add(a._val[vi] * w._val[wj]);
        }

        return x.Value;
    }

    /// <summary>Addition of a scaled sparse vector.</summary>
    public SSVectorBase<R> MultAddSV(R xx, SVectorBase<R> vec)
    {
        if (IsSetup())
        {
            R[] v = _val;
            R eps = GetEpsilon();
            bool adjust = false;

            for (int i = vec.Size - 1; i >= 0; --i)
            {
                int j = vec.Index(i);
                R x = v[j] + xx * vec.Value(i);

                if (R.Abs(x) > eps)
                {
                    if (v[j] == R.Zero)
                        _iset.AddIdx(j);
                    v[j] = x;
                }
                else
                {
                    if (v[j] != R.Zero)
                        adjust = true;
                    v[j] = R.Zero;
                }
            }

            if (adjust)
            {
                int[] idx = _iset._idx;
                int iiptr = 0;
                int endptr = _iset._num;
                for (int iptr = 0; iptr < endptr; ++iptr)
                {
                    R x = v[idx[iptr]];
                    if (R.Abs(x) > eps)
                        idx[iiptr++] = idx[iptr];
                }
                _iset._num = iiptr;
            }
        }
        else
            base.MultAdd(xx, vec);

        Debug.Assert(IsConsistent());
        return this;
    }

    /// <summary>Addition of a scaled dense vector.</summary>
    public SSVectorBase<R> MultAddV(R x, VectorBase<R> vec)
    {
        base.MultAdd(x, vec);
        if (IsSetup())
        {
            _setupStatus = false;
            Setup();
        }
        return this;
    }

    /// <summary>Assigns pair wise vector product to SSVectorBase.</summary>
    public SSVectorBase<R> AssignPWproduct4setup(SSVectorBase<R> x, SSVectorBase<R> y)
    {
        Debug.Assert(!ReferenceEquals(this, x) && !ReferenceEquals(this, y));
        Debug.Assert(Dim == x.Dim && x.Dim == y.Dim);
        Debug.Assert(x.IsSetup() && y.IsSetup());

        int n = x.Size - 1;
        int m = y.Size - 1;

        int i = 0;
        int j = 0;

        Clear();
        _setupStatus = false;

        // both x and y non-zero vectors?
        if (m >= 0 && n >= 0)
        {
            int xi = x.Index(i);
            int yj = y.Index(j);

            while (i < n && j < m)
            {
                if (xi == yj)
                {
                    _val[xi] = x._val[xi] * y._val[xi];
                    xi = x.Index(++i);
                    yj = y.Index(++j);
                }
                else if (xi < yj)
                    xi = x.Index(++i);
                else
                    yj = y.Index(++j);
            }

            // check (possible) remaining indices
            while (i < n && xi != yj)
                xi = x.Index(++i);

            while (j < m && xi != yj)
                yj = y.Index(++j);

            if (xi == yj)
                _val[xi] = x._val[xi] * y._val[xi];
        }

        Setup();
        Debug.Assert(IsConsistent());
        return this;
    }

    /// <summary>Assigns x^T * A to SSVectorBase.</summary>
    public SSVectorBase<R> Assign2product(SSVectorBase<R> x, SVSetBase<R> A)
    {
        Debug.Assert(!ReferenceEquals(this, x));
        Debug.Assert(A.Num == Dim);

        Clear();
        R eps = GetEpsilon();

        for (int i = Dim - 1; i >= 0; --i)
        {
            R y = A[i] * (VectorBase<R>)x;

            if (R.Abs(y) > eps)
            {
                _val[i] = y;
                _iset.AddIdx(i);
            }
        }

        Debug.Assert(IsConsistent());
        return this;
    }

    private const double ShortProductFactor = 0.5;

    /// <summary>Assigns SSVectorBase to A * x for a setup x.</summary>
    public SSVectorBase<R> Assign2product4setup(SVSetBase<R> A, SSVectorBase<R> x,
        Timer? timeSparse, Timer? timeFull, ref int nCallsSparse, ref int nCallsFull)
    {
        Debug.Assert(A.Num == x.Dim);
        Debug.Assert(x.IsSetup());
        Clear();

        if (x.Size == 1)
        {
            timeSparse?.Start();
            Assign2product1(A, x);
            _setupStatus = true;
            timeSparse?.Stop();
            ++nCallsSparse;
        }
        else if (IsSetup() && ((double)x.Size * A.MemSize <= ShortProductFactor * Dim * A.Num))
        {
            timeSparse?.Start();
            Assign2productShort(A, x);
            _setupStatus = true;
            timeSparse?.Stop();
            ++nCallsSparse;
        }
        else
        {
            timeFull?.Start();
            Assign2productFull(A, x);
            _setupStatus = false;
            timeFull?.Stop();
            ++nCallsFull;
        }

        Debug.Assert(IsConsistent());
        return this;
    }

    /// <summary>Assigns SSVectorBase to A * x thereby setting up x.</summary>
    public SSVectorBase<R> Assign2productAndSetup(SVSetBase<R> A, SSVectorBase<R> x)
    {
        Debug.Assert(!ReferenceEquals(this, x));
        Debug.Assert(!x.IsSetup());

        if (x.Dim == 0)
        {
            // x == 0 => this := zero vector
            Clear();
            x._iset._num = 0;
        }
        else
        {
            int end = x.Dim;
            int nzcount = 0;
            R eps = GetEpsilon();
            R[] xv = x._val;
            int[] xidx = x._iset._idx;
            R[] v = _val;

            for (int i = 0; i < end; ++i)
            {
                // advance to the next element != 0
                if (xv[i] != R.Zero)
                {
                    // check whether x[i] is significant
                    if (R.Abs(xv[i]) > eps)
                    {
                        R xval = xv[i];
                        SVectorBase<R> Ai = A[i];
                        xidx[nzcount++] = i;
                        Nonzero<R>[] am = Ai._mem;
                        int aoff = Ai._off;

                        for (int j = Ai.Size - 1; j >= 0; --j)
                        {
                            ref Nonzero<R> elt = ref am[aoff + j];
                            v[elt.Idx] += xval * elt.Val;
                        }
                    }
                    else
                        xv[i] = R.Zero;
                }
            }

            x._iset._num = nzcount;
            _setupStatus = false;
        }

        x._setupStatus = true;
        Debug.Assert(IsConsistent());
        return this;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private SSVectorBase<R> Assign2product1(SVSetBase<R> A, SSVectorBase<R> x)
    {
        Debug.Assert(x.IsSetup());
        Debug.Assert(x.Size == 1);

        // get the nonzero value of x and the corresponding vector in A
        int nzidx = x._iset._idx[0];
        R nzval = x._val[nzidx];
        SVectorBase<R> Ai = A[nzidx];

        // compute A_nzidx * nzval
        if (R.Abs(nzval) <= GetEpsilon() || Ai.Size == 0)
            Clear(); // this := zero vector
        else
        {
            int num = Ai.Size;
            _iset._num = num;
            int[] idx = _iset._idx;
            Nonzero<R>[] am = Ai._mem;
            int aoff = Ai._off;

            for (int j = num - 1; j >= 0; --j)
            {
                ref Nonzero<R> Aij = ref am[aoff + j];
                idx[j] = Aij.Idx;
                _val[Aij.Idx] = nzval * Aij.Val;
            }
        }

        Debug.Assert(IsConsistent());
        return this;
    }

    private SSVectorBase<R> Assign2productShort(SVSetBase<R> A, SSVectorBase<R> x)
    {
        Debug.Assert(!ReferenceEquals(this, x));
        Debug.Assert(x.IsSetup());
        Clear();

        if (x.Size == 0) // x can be setup but have size 0 => this := zero vector
            return this;

        R eps = GetEpsilon();
        R[] v = _val;
        int[] idx = _iset._idx;
        int num = _iset._num;
        R[] xv = x._val;
        int[] xidx = x._iset._idx;

        // compute x[0] * A[0]
        int curidx = xidx[0];
        R x0 = xv[curidx];
        SVectorBase<R> A0 = A[curidx];
        int xsize = x.Size;
        int Aisize;

        if (R.Abs(x0) > eps)
        {
            Aisize = A0.Size;
            Nonzero<R>[] am = A0._mem;
            int aoff = A0._off;

            for (int j = 0; j < Aisize; ++j)
            {
                ref Nonzero<R> elt = ref am[aoff + j];
                R product = x0 * elt.Val;

                // store the value in any case
                if (product != R.Zero)
                {
                    Debug.Assert(num < _iset._len);
                    idx[num++] = elt.Idx;
                    v[elt.Idx] = product;
                }
            }
        }

        // add x[i] * A[i] for other i
        for (int i = 1; i < xsize; ++i)
        {
            curidx = xidx[i];
            R xi = xv[curidx];
            SVectorBase<R> Ai = A[curidx];

            // If A[i] is not zero, compute and store the product
            Aisize = Ai.Size;
            Nonzero<R>[] am = Ai._mem;
            int aoff = Ai._off;

            for (int j = 0; j < Aisize; ++j)
            {
                ref Nonzero<R> elt = ref am[aoff + j];
                R oldval = v[elt.Idx];
                R newval = oldval + xi * elt.Val;

                // a non-zero value will be stored in any case
                if (Spx.IsPlusZero(oldval))
                {
                    Debug.Assert(num < _iset._len);
                    idx[num++] = elt.Idx;
                }

                // if the new value is zero, we have to remember that it was not zero before, so we
                // store -0 (negative zero)
                v[elt.Idx] = newval != R.Zero ? newval : Num<R>.NegZero;
            }
        }

        // check whether the values are significant and remove insignificant ones
        int nzCounter = 0;

        for (int i = 0; i < num; ++i)
        {
            curidx = idx[i];

            if (R.Abs(v[curidx]) <= eps)
                v[curidx] = R.Zero;
            else
                idx[nzCounter++] = curidx;
        }

        _iset._num = nzCounter;
        Debug.Assert(IsConsistent());
        return this;
    }

    private SSVectorBase<R> Assign2productFull(SVSetBase<R> A, SSVectorBase<R> x)
    {
        Debug.Assert(!ReferenceEquals(this, x));
        Debug.Assert(x.IsSetup());

        if (x.Size == 0) // x can be setup but have size 0 => this := zero vector
        {
            Clear();
            return this;
        }

        bool aIsZero = true;
        int xsize = x.Size;
        R[] v = _val;
        R[] xv = x._val;
        int[] xidx = x._iset._idx;

        for (int i = 0; i < xsize; ++i)
        {
            int curidx = Arr.At(xidx, i);
            R xi = Arr.At(xv, curidx);
            SVectorBase<R> Ai = A[curidx];
            int Aisize = Ai.Size;
            Nonzero<R>[] am = Ai._mem;
            int aoff = Ai._off;

            if (aIsZero && Aisize > 0)
                aIsZero = false;

            for (int j = 0; j < Aisize; ++j)
            {
                ref Nonzero<R> elt = ref Arr.At(am, aoff + j);
                Arr.At(v, elt.Idx) += xi * elt.Val;
            }
        }

        if (aIsZero)
            Clear(); // case x != 0 but A == 0

        return this;
    }

    /// <summary>Maximum absolute value, i.e., infinity norm.</summary>
    public new R MaxAbs()
    {
        if (IsSetup())
        {
            R maxabs = R.Zero;
            for (int i = 0; i < _iset._num; ++i)
            {
                R x = R.Abs(_val[_iset._idx[i]]);
                if (x > maxabs)
                    maxabs = x;
            }
            return maxabs;
        }
        return base.MaxAbs();
    }

    /// <summary>Squared euclidian norm.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public new R Length2()
    {
        R x = R.Zero;
        if (IsSetup())
        {
            for (int i = 0; i < _iset._num; ++i)
            {
                R v = _val[_iset._idx[i]];
                x += v * v;
            }
        }
        else
            x = base.Length2();
        return x;
    }

    /// <summary>Floating point approximation of euclidian norm (without any approximation guarantee).</summary>
    public new R Length() => Spx.Sqrt(Length2());

    /// <summary>Resets dimension to <paramref name="newdim"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ReDim(int newdim)
    {
        for (int i = _iset.Size - 1; i >= 0; --i)
            if (Index(i) >= newdim)
                _iset.Remove(i);

        base.ReDim(newdim);
        SetMaxIdx(MemSize + 1);
        Debug.Assert(IsConsistent());
    }

    /// <summary>Sets number of nonzeros (thereby unSetup SSVectorBase).</summary>
    public void SetSize(int n)
    {
        Debug.Assert(n >= 0 && n <= _iset.Max);
        UnSetup();
        _iset._num = n;
    }

    /// <summary>Resets memory consumption to <paramref name="newsize"/>.</summary>
    public void ReMem(int newsize)
    {
        base.ReSize(newsize);
        Debug.Assert(IsConsistent());
        SetMaxIdx(MemSize + 1);
    }

    /// <summary>Clears vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public new void Clear()
    {
        if (IsSetup())
        {
            int[] idx = _iset._idx;
            for (int i = 0; i < _iset._num; ++i)
                _val[idx[i]] = R.Zero;
        }
        else
            base.Clear();

        _iset.Clear();
        _setupStatus = true;
        Debug.Assert(IsConsistent());
    }

    /// <summary>consistency check</summary>
    public override bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        int d = Dim;
        if (d > _iset.Max)
            return Spx.MsgInconsistent("SSVectorBase");
        if (d < _iset.Dim())
            return Spx.MsgInconsistent("SSVectorBase");
        if (IsSetup())
        {
            for (int i = 0; i < d; ++i)
            {
                int j = Pos(i);
                if (j < 0 && R.Abs(_val[i]) > R.Zero)
                    return Spx.MsgInconsistent("SSVectorBase");
            }
        }
        return _iset.IsConsistent();
#else
        return true;
#endif
    }

    /// <summary>Assigns only the elements of <paramref name="rhs"/> and sets up both vectors.</summary>
    public void SetupAndAssign(SSVectorBase<R> rhs)
    {
        Clear();
        SetMaxIdx(rhs._iset.Max);
        base.ReDim(rhs.Dim);
        _tolerances = rhs._tolerances;

        if (rhs.IsSetup())
        {
            _iset.Assign(rhs._iset);

            for (int i = Size - 1; i >= 0; --i)
            {
                int j = Index(i);
                _val[j] = rhs._val[j];
            }
        }
        else
        {
            int d = rhs.Dim;
            int num = 0;
            R eps = GetEpsilon();

            for (int i = 0; i < d; ++i)
            {
                if (R.Abs(rhs._val[i]) > eps)
                {
                    rhs._iset._idx[num] = i;
                    _iset._idx[num] = i;
                    _val[i] = rhs._val[i];
                    ++num;
                }
                else
                    rhs._val[i] = R.Zero;
            }

            _iset._num = num;
            rhs._iset._num = num;
            rhs._setupStatus = true;
        }

        _setupStatus = true;
        Debug.Assert(rhs.IsConsistent());
        Debug.Assert(IsConsistent());
    }

    /// <summary>Assigns only the elements of <paramref name="rhs"/> (C++ assign(const SVectorBase&amp;)).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public new SSVectorBase<R> AssignValues<S>(SVectorBase<S> rhs) where S : struct, INumber<S>
    {
        Debug.Assert(rhs.Dim() <= Dim);
        int s = rhs.Size;
        int num = 0;

        if (typeof(R) == typeof(Rational) && typeof(S) == typeof(Rational))
        {
            // Rational specialization: exact zero test
            for (int i = 0; i < s; ++i)
            {
                int k = rhs.Index(i);
                R v = R.CreateTruncating(rhs.Value(i));
                if (v == R.Zero)
                    _val[k] = R.Zero;
                else
                {
                    _val[k] = v;
                    _iset._idx[num++] = k;
                }
            }
        }
        else
        {
            R eps = GetEpsilon();
            for (int i = 0; i < s; ++i)
            {
                int k = rhs.Index(i);
                S v = rhs.Value(i);
                R rv = R.CreateTruncating(v);
                if (R.Abs(rv) <= eps)
                    _val[k] = R.Zero;
                else
                {
                    _val[k] = rv;
                    _iset._idx[num++] = k;
                }
            }
        }

        _iset._num = num;
        _setupStatus = true;
        Debug.Assert(IsConsistent());
        return this;
    }

    /// <summary>Assignment operator.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SSVectorBase<R> Assign(SSVectorBase<R> rhs)
    {
        Debug.Assert(rhs.IsConsistent());

        if (!ReferenceEquals(this, rhs))
        {
            Clear();
            _tolerances = rhs._tolerances;
            SetMaxIdx(rhs._iset.Max);
            base.ReDim(rhs.Dim);

            if (rhs.IsSetup())
            {
                _iset.Assign(rhs._iset);

                for (int i = Size - 1; i >= 0; --i)
                {
                    int j = Index(i);
                    _val[j] = rhs._val[j];
                }
            }
            else
            {
                int d = rhs.Dim;
                int num = 0;
                R eps = GetEpsilon();

                for (int i = 0; i < d; ++i)
                {
                    if (R.Abs(rhs._val[i]) > eps)
                    {
                        _val[i] = rhs._val[i];
                        _iset._idx[num] = i;
                        ++num;
                    }
                }

                _iset._num = num;
            }

            _setupStatus = true;
        }

        Debug.Assert(IsConsistent());
        return this;
    }

    /// <summary>Assignment operator from a sparse vector (clears first).</summary>
    public new SSVectorBase<R> Assign<S>(SVectorBase<S> rhs) where S : struct, INumber<S>
    {
        Clear();
        return AssignValues(rhs);
    }

    /// <summary>Assignment operator from a dense vector (unsetups the vector).</summary>
    public new SSVectorBase<R> Assign(VectorBase<R> rhs)
    {
        UnSetup();
        base.Assign(rhs);
        Debug.Assert(IsConsistent());
        return this;
    }
}
