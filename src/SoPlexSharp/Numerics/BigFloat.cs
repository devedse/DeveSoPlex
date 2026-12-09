// Multiple precision binary floating point number: the C# counterpart of the boosted number type of SoPlex
// (boost::multiprecision::number<mpfr_float_backend<0>, et_off>, i.e. MPFR with a run-time default precision).
// Arithmetic, square root and all conversions are correctly rounded (round to nearest, ties to even) exactly as in
// MPFR, and the precision of results follows boost's default variable precision rules (preserve_related_precision):
//  * the result of an arithmetic operation, abs, sqrt, ldexp and frexp has the precision
//    max(default precision, precisions of the operands),
//  * negation and copies keep the precision of their operand,
//  * values converted from other types (double, integers, Rational) get the default precision.
// The default precision is given in decimal digits like boost's default_precision() and converted to bits with the
// same formula; it is a per-thread setting (each SoPlex solve runs on one thread).
using System.Diagnostics;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>inline mantissa storage of <see cref="BigFloat"/> (little endian 64 bit limbs)</summary>
[InlineArray(BigFloat.InlineLimbs)]
internal struct BigFloatLimbs
{
    private ulong _e0;
}

/// <summary>
/// Multiple precision binary floating point number with per-value precision, correctly rounded like MPFR.
/// A finite nonzero value is <c>(-1)^s * 0.m * 2^exp</c> with a normalized mantissa <c>m</c> of <c>prec</c> bits stored
/// in <c>ceil(prec/64)</c> limbs (the unused low bits are zero). <c>default(BigFloat)</c> is +0.
/// </summary>
[DebuggerDisplay("{ToString(),nq}")]
[SkipLocalsInit]
public readonly struct BigFloat :
    INumber<BigFloat>,
    ISignedNumber<BigFloat>,
    IComparable<BigFloat>,
    IEquatable<BigFloat>
{
    internal const int InlineLimbs = 4;

    /// <summary>largest number of limbs handled by the fast paths of +, -, * and / (fixed size stack buffers);
    /// independent of <see cref="InlineLimbs"/>: 8 limbs cover up to 512 bits (85 and 128 digits)</summary>
    private const int SmallLimbs = 8;
    private const byte KindZero = 0, KindNormal = 1, KindInf = 2, KindNaN = 3, KindMask = 3, NegFlag = 0x80;

    /// <summary>default precision in decimal digits of boost's mpfr_float_backend&lt;0&gt;</summary>
    public const int InitialPrecisionDigits = 50;

    private readonly BigFloatLimbs _inl;
    private readonly ulong[]? _big;
    private readonly int _exp;
    private readonly int _prec;
    private readonly byte _flags;

    // ------------------------------------------------------------------------------------------
    // default precision
    // ------------------------------------------------------------------------------------------

    [ThreadStatic] private static int t_digits;
    [ThreadStatic] private static int t_bits;

    /// <summary>default precision in decimal digits (boost <c>default_precision()</c>) of the current thread</summary>
    public static int DefaultPrecision
    {
        get => t_digits == 0 ? InitialPrecisionDigits : t_digits;
        set
        {
            if (value < 1)
                throw new ArgumentOutOfRangeException(nameof(value));
            t_digits = value;
            t_bits = Digits10ToBits(value);
        }
    }

    /// <summary>default precision in bits of the current thread</summary>
    public static int DefaultBits
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            int b = t_bits;
            return b != 0 ? b : 168;
        }
    }

    /// <summary>boost's conversion of decimal digits to bits (detail::digits10_2_2)</summary>
    public static int Digits10ToBits(int digits10)
    {
        long d = (long)digits10 * 1000;
        return (int)(d / 301 + (d % 301 != 0 ? 2 : 1));
    }

    /// <summary>boost's conversion of bits to decimal digits (detail::digits2_2_10)</summary>
    public static int BitsToDigits10(int bits) => (int)((long)bits * 301 / 1000);

    /// <summary>precision of this value in bits (0 for zeros created without precision)</summary>
    public int PrecisionBits => _prec;

    /// <summary>precision of this value in decimal digits (boost <c>precision()</c>)</summary>
    public int Precision => BitsToDigits10(_prec);

    // ------------------------------------------------------------------------------------------
    // construction
    // ------------------------------------------------------------------------------------------

    private BigFloat(byte kind, bool neg, int prec)
    {
        _inl = default;
        _big = null;
        _exp = 0;
        _prec = prec;
        _flags = (byte)(kind | (neg ? NegFlag : 0));
    }

    /// <summary>finite nonzero value from normalized limbs (length = LimbCount(prec))</summary>
    private BigFloat(ReadOnlySpan<ulong> mant, int exp, int prec, bool neg)
    {
        Debug.Assert(mant.Length == LimbCount(prec));
        Debug.Assert((mant[^1] >> 63) == 1);
        if (mant.Length <= InlineLimbs)
        {
            BigFloatLimbs l = default;
            for (int k = 0; k < mant.Length; k++)
                l[k] = mant[k];
            _inl = l;
            _big = null;
        }
        else
        {
            _inl = default;
            _big = mant.ToArray();
        }

        _exp = exp;
        _prec = prec;
        _flags = (byte)(KindNormal | (neg ? NegFlag : 0));
    }

    private BigFloat(in BigFloat x, bool neg, int prec)
    {
        // same value representation with another sign or a larger precision (exact: limbs are extended with zeros)
        _exp = x._exp;
        _flags = (byte)((x._flags & KindMask) | (neg ? NegFlag : 0));

        if ((x._flags & KindMask) != KindNormal || LimbCount(prec) == LimbCount(x._prec))
        {
            _inl = x._inl;
            _big = x._big;
            _prec = prec;
            return;
        }

        Debug.Assert(prec > x._prec);
        int n = LimbCount(prec);
        ReadOnlySpan<ulong> src = x.Limbs;
        Span<ulong> m = n <= 64 ? stackalloc ulong[n] : new ulong[n];
        m.Clear();
        src.CopyTo(m.Slice(n - src.Length));

        if (n <= InlineLimbs)
        {
            BigFloatLimbs l = default;
            m.CopyTo(l);
            _inl = l;
            _big = null;
        }
        else
        {
            _inl = default;
            _big = m.ToArray();
        }

        _prec = prec;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static int LimbCount(int prec) => (prec + 63) >> 6;

    private int Kind => _flags & KindMask;

    private bool Neg => (_flags & NegFlag) != 0;

    private bool IsNormalValue => (_flags & KindMask) == KindNormal;

    private ReadOnlySpan<ulong> Limbs
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _big ?? MemoryMarshal.CreateReadOnlySpan(ref Unsafe.AsRef(in _inl[0]), LimbCount(_prec));
    }

    private static BigFloat MakeZero(bool neg, int prec) => new(KindZero, neg, prec);

    private static BigFloat MakeInf(bool neg, int prec) => new(KindInf, neg, prec);

    private static BigFloat MakeNaN(int prec) => new(KindNaN, false, prec);

    /// <summary>this value at precision <paramref name="prec"/> (rounded to nearest even if <paramref name="prec"/>
    /// is smaller than the precision of the value)</summary>
    public BigFloat WithPrecision(int prec)
    {
        if (prec < 1)
            throw new ArgumentOutOfRangeException(nameof(prec));
        if (!IsNormalValue)
            return new BigFloat((byte)Kind, Neg, prec);
        if (prec >= _prec)
            return new BigFloat(this, Neg, prec);
        Span<ulong> r = stackalloc ulong[LimbCount(prec)];
        int e = _exp;
        if (RoundInto(Limbs, false, prec, r))
            e++;
        return new BigFloat(r, e, prec, Neg);
    }

    /// <summary>conversion from double at the default precision (exact for precisions of at least 53 bits)</summary>
    public BigFloat(double d) : this(FromDouble(d, DefaultBits))
    {
    }

    private BigFloat(BigFloat other)
    {
        this = other;
    }

    /// <summary>conversion from double at precision <paramref name="prec"/> bits</summary>
    public static BigFloat FromDouble(double d, int prec)
    {
        ulong bits = (ulong)BitConverter.DoubleToInt64Bits(d);
        bool neg = (bits >> 63) != 0;
        int be = (int)((bits >> 52) & 0x7FF);
        ulong frac = bits & 0xFFFFFFFFFFFFFUL;

        if (be == 0x7FF)
            return frac == 0 ? MakeInf(neg, prec) : MakeNaN(prec);
        if (be == 0)
        {
            if (frac == 0)
                return MakeZero(neg, prec);
            // subnormal: value = frac * 2^-1074
            return FromULong(frac, -1074, neg, prec);
        }

        return FromULong(frac | (1UL << 52), be - 1075, neg, prec);
    }

    /// <summary>value m * 2^e2 (m != 0) rounded to prec bits</summary>
    private static BigFloat FromULong(ulong m, int e2, bool neg, int prec)
    {
        Debug.Assert(m != 0);
        int lz = BitOperations.LeadingZeroCount(m);
        ulong norm = m << lz;
        int exp = e2 + 64 - lz;
        int n = LimbCount(prec);
        Span<ulong> r = stackalloc ulong[n];
        ReadOnlySpan<ulong> src = MemoryMarshal.CreateReadOnlySpan(ref norm, 1);
        if (RoundInto(src, false, prec, r))
            exp++;
        return new BigFloat(r, exp, prec, neg);
    }

    /// <summary>conversion from a 64 bit integer at precision <paramref name="prec"/> bits</summary>
    public static BigFloat FromLong(long v, int prec)
    {
        if (v == 0)
            return MakeZero(false, prec);
        bool neg = v < 0;
        ulong m = neg ? (ulong)(-(v + 1)) + 1 : (ulong)v;
        return FromULong(m, 0, neg, prec);
    }

    /// <summary>conversion from an unsigned 64 bit integer at precision <paramref name="prec"/> bits</summary>
    public static BigFloat FromULong(ulong v, int prec) => v == 0 ? MakeZero(false, prec) : FromULong(v, 0, false, prec);

    /// <summary>conversion from a big integer at precision <paramref name="prec"/> bits</summary>
    public static BigFloat FromBigInteger(BigInteger v, int prec)
    {
        if (v.IsZero)
            return MakeZero(false, prec);
        bool neg = v.Sign < 0;
        BigInteger a = BigInteger.Abs(v);
        return FromScaledBigInteger(a, 0, false, neg, prec);
    }

    /// <summary>value a * 2^e2 (a &gt; 0) plus a sticky contribution below its last bit, rounded to prec bits</summary>
    private static BigFloat FromScaledBigInteger(BigInteger a, long e2, bool sticky, bool neg, int prec)
    {
        Debug.Assert(a.Sign > 0);
        long bitLen = (long)a.GetBitLength();
        int nl = (int)((bitLen + 63) >> 6);
        int pad = nl * 64 - (int)bitLen;
        Span<ulong> limbs = nl <= 64 ? stackalloc ulong[nl] : new ulong[nl];
        BigInteger shifted = pad == 0 ? a : a << pad;
        WriteLimbs(shifted, limbs);
        long exp = e2 + bitLen;
        int n = LimbCount(prec);
        Span<ulong> r = n <= 64 ? stackalloc ulong[n] : new ulong[n];
        if (RoundInto(limbs, sticky, prec, r))
            exp++;
        return MakeChecked(r, exp, prec, neg);
    }

    private static BigFloat MakeChecked(ReadOnlySpan<ulong> mant, long exp, int prec, bool neg)
    {
        if (exp > MaxExp)
            return MakeInf(neg, prec);
        if (exp < MinExp)
            return MakeZero(neg, prec);
        return new BigFloat(mant, (int)exp, prec, neg);
    }

    // MPFR's default exponent range is huge; we use the int range with some margin for intermediate computations
    private const int MaxExp = int.MaxValue / 4;
    private const int MinExp = -(int.MaxValue / 4);

    private static void WriteLimbs(BigInteger a, Span<ulong> limbs)
    {
        Debug.Assert(a.Sign >= 0);
        limbs.Clear();
        Span<byte> bytes = MemoryMarshal.AsBytes(limbs);
        if (BitConverter.IsLittleEndian && a.TryWriteBytes(bytes, out _, isUnsigned: true, isBigEndian: false))
            return;

        int byteCount = a.GetByteCount(isUnsigned: true);
        Span<byte> tmp = byteCount <= 1024 ? stackalloc byte[byteCount] : new byte[byteCount];
        a.TryWriteBytes(tmp, out int written, isUnsigned: true, isBigEndian: false);
        limbs.Clear();
        for (int i = 0; i < written; i++)
            limbs[i >> 3] |= (ulong)tmp[i] << ((i & 7) * 8);
    }

    private static BigInteger ReadLimbs(ReadOnlySpan<ulong> limbs)
    {
        if (BitConverter.IsLittleEndian)
            return new BigInteger(MemoryMarshal.AsBytes(limbs), isUnsigned: true, isBigEndian: false);

        Span<byte> bytes = limbs.Length * 8 <= 2048 ? stackalloc byte[limbs.Length * 8] : new byte[limbs.Length * 8];
        for (int i = 0; i < limbs.Length; i++)
            BitConverter.TryWriteBytes(bytes.Slice(i * 8, 8), limbs[i]);
        return new BigInteger(bytes, isUnsigned: true, isBigEndian: false);
    }

    /// <summary>conversion from an exact rational at precision <paramref name="prec"/> bits (correctly rounded, like
    /// mpfr_set_q)</summary>
    public static BigFloat FromRational(Rational q, int prec)
    {
        if (Rational.IsZero(q))
            return MakeZero(false, prec);
        BigInteger num = BigInteger.Abs(q.Numerator);
        BigInteger den = q.Denominator;
        bool neg = q.Sign < 0;

        if (den.IsOne)
            return FromScaledBigInteger(num, 0, false, neg, prec);

        // quotient with at least prec + 2 bits: shift the numerator by k bits
        long k = prec + 2 - ((long)num.GetBitLength() - (long)den.GetBitLength()) + 1;
        BigInteger n2 = k >= 0 ? num << (int)k : num;
        BigInteger d2 = k >= 0 ? den : den << (int)(-k);
        BigInteger quo = BigInteger.DivRem(n2, d2, out BigInteger rem);
        return FromScaledBigInteger(quo, -k, !rem.IsZero, neg, prec);
    }

    /// <summary>value (-1)^neg * m * 2^e2 rounded to prec bits (exact if m has at most prec bits)</summary>
    internal static BigFloat FromMantissa(bool neg, BigInteger m, long e2, int prec)
    {
        if (m.IsZero)
            return MakeZero(neg, prec);
        return FromScaledBigInteger(BigInteger.Abs(m), e2, false, neg, prec);
    }

    /// <summary>finite nonzero value as (-1)^neg * m * 2^e2 with an integer m of exactly PrecisionBits bits (the
    /// representation of mpfr_get_z_2exp)</summary>
    internal void Decompose(out bool neg, out BigInteger m, out long e2)
    {
        Debug.Assert(Kind == KindNormal);
        ReadOnlySpan<ulong> l = Limbs;
        m = ReadLimbs(l) >> (64 * l.Length - _prec);
        e2 = (long)_exp - _prec;
        neg = Neg;
    }

    internal bool IsZeroKind => Kind == KindZero;

    internal bool IsInfKind => Kind == KindInf;

    internal bool HasSignBit => Neg;

    /// <summary>exact conversion to a rational</summary>
    public Rational ToRational()
    {
        switch (Kind)
        {
            case KindZero:
                return Rational.Zero;
            case KindNormal:
                break;
            default:
                throw new OverflowException("BigFloat infinity or NaN cannot be converted to Rational");
        }

        ReadOnlySpan<ulong> m = Limbs;
        BigInteger mi = ReadLimbs(m);
        long e2 = (long)_exp - 64L * m.Length;
        int tz = (int)BigInteger.TrailingZeroCount(mi);
        mi >>= tz;
        e2 += tz;
        if (Neg)
            mi = -mi;
        // mi is odd now, so mi / 2^-e2 is already in canonical form
        return e2 >= 0 ? new Rational(mi << (int)e2) : Rational.FromCanonical(mi, BigInteger.One << (int)(-e2));
    }

    /// <summary>correctly rounded conversion to double (mpfr_get_d with round to nearest)</summary>
    public double ToDouble()
    {
        switch (Kind)
        {
            case KindZero:
                return Neg ? -0.0 : 0.0;
            case KindInf:
                return Neg ? double.NegativeInfinity : double.PositiveInfinity;
            case KindNaN:
                return double.NaN;
        }

        // value = 0.m * 2^exp, i.e. in [2^(exp-1), 2^exp); double normal range: exp-1 in [-1022, 1023]
        int e = _exp;
        if (e > 1024)
            return Neg ? double.NegativeInfinity : double.PositiveInfinity;

        // number of mantissa bits available at this magnitude (fewer for subnormals)
        int bits = 53;
        if (e - 1 < -1022)
            bits = 53 - (-1022 - (e - 1));
        if (bits <= 0)
        {
            // below half the smallest subnormal or around it
            // smallest subnormal 2^-1074; value < 2^(e) with e <= -1074+... decide rounding to 0 or min subnormal
            if (bits == 0)
            {
                // value in [2^-1075, 2^-1074): rounds to 2^-1074 unless exactly 2^-1075 (tie to even -> 0)
                ReadOnlySpan<ulong> m0 = Limbs;
                bool exactHalf = m0[^1] == (1UL << 63);
                for (int i = 0; i < m0.Length - 1 && exactHalf; i++)
                    exactHalf = m0[i] == 0;
                double tiny = exactHalf ? 0.0 : double.Epsilon;
                return Neg ? -tiny : tiny;
            }

            return Neg ? -0.0 : 0.0;
        }

        Span<ulong> r = stackalloc ulong[1];
        bool carry = RoundInto(Limbs, false, bits, r);
        ulong top = r[0] >> (64 - bits);
        if (carry)
        {
            e++;
            top = 1UL << (bits - 1);
            if (e > 1024)
                return Neg ? double.NegativeInfinity : double.PositiveInfinity;
            if (bits < 53 && e - 1 >= -1022)
            {
                // rounded up from the subnormal range to the smallest normal number
                top = 1UL << 52;
                bits = 53;
            }
        }

        double v = Math.ScaleB((double)top, e - bits);
        return Neg ? -v : v;
    }

    // ------------------------------------------------------------------------------------------
    // rounding and limb helpers
    // ------------------------------------------------------------------------------------------

    /// <summary>rounds the normalized mantissa <paramref name="src"/> (MSB of the top limb set) plus a sticky part
    /// below it to <paramref name="prec"/> bits (round to nearest, ties to even) into <paramref name="dst"/> (length
    /// LimbCount(prec)); returns true if rounding carried out of the top bit (exponent must be incremented; the
    /// mantissa is then 0.1000...)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static bool RoundInto(ReadOnlySpan<ulong> src, bool sticky, int prec, Span<ulong> dst)
    {
        int n = dst.Length;
        Debug.Assert(n == LimbCount(prec));
        Debug.Assert((src[^1] >> 63) == 1);
        int shift = 64 * n - prec; // unused low bits of dst[0]

        bool round;
        if (src.Length >= n)
        {
            int lowLimbs = src.Length - n;
            src.Slice(lowLimbs).CopyTo(dst);
            if (shift > 0)
            {
                round = ((dst[0] >> (shift - 1)) & 1) != 0;
                if (!sticky && shift > 1)
                    sticky = (dst[0] & ((1UL << (shift - 1)) - 1)) != 0;
                if (!sticky)
                {
                    for (int i = 0; i < lowLimbs; i++)
                    {
                        if (src[i] != 0)
                        {
                            sticky = true;
                            break;
                        }
                    }
                }

                dst[0] &= ~((1UL << shift) - 1);
            }
            else
            {
                if (lowLimbs > 0)
                {
                    ulong next = src[lowLimbs - 1];
                    round = (next >> 63) != 0;
                    if (!sticky)
                    {
                        sticky = (next & 0x7FFFFFFFFFFFFFFFUL) != 0;
                        for (int i = 0; i < lowLimbs - 1 && !sticky; i++)
                            sticky = src[i] != 0;
                    }
                }
                else
                {
                    round = false;
                }
            }
        }
        else
        {
            // fewer source bits than result limbs: exact unless only the sticky part is present
            dst.Clear();
            src.CopyTo(dst.Slice(n - src.Length));
            round = false;
            Debug.Assert(shift == 0 || (dst[0] & ((1UL << shift) - 1)) == 0);
        }

        if (!round)
            return false;

        bool lsb = ((dst[0] >> shift) & 1) != 0;
        if (!sticky && !lsb)
            return false;

        // add one ulp
        ulong add = 1UL << shift;
        for (int i = 0; i < n; i++)
        {
            ulong old = dst[i];
            dst[i] = old + add;
            if (dst[i] >= old)
                return false;
            add = 1;
        }

        // carry out: mantissa was all ones
        dst.Clear();
        dst[n - 1] = 1UL << 63;
        return true;
    }

    /// <summary>number of leading zero bits of a limb array (little endian)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static int LeadingZeros(ReadOnlySpan<ulong> x)
    {
        for (int i = x.Length - 1; i >= 0; i--)
        {
            if (x[i] != 0)
                return (x.Length - 1 - i) * 64 + BitOperations.LeadingZeroCount(x[i]);
        }

        return x.Length * 64;
    }

    /// <summary>shifts the limb array left by <paramref name="s"/> bits in place (bits shifted out are lost)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void ShiftLeft(Span<ulong> x, int s)
    {
        if (s == 0)
            return;
        int ls = s >> 6, bs = s & 63;
        int n = x.Length;
        if (bs == 0)
        {
            for (int i = n - 1; i >= ls; i--)
                x[i] = x[i - ls];
        }
        else
        {
            for (int i = n - 1; i > ls; i--)
                x[i] = (x[i - ls] << bs) | (x[i - ls - 1] >> (64 - bs));
            x[ls] = x[0] << bs;
        }

        for (int i = 0; i < ls && i < n; i++)
            x[i] = 0;
    }

    /// <summary>ORs <paramref name="src"/> into <paramref name="dst"/> such that bit 0 of src lands at bit
    /// <paramref name="bitPos"/> of dst (may be negative); returns true if nonzero bits fall below bit 0</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static bool PlaceShifted(ReadOnlySpan<ulong> src, Span<ulong> dst, int bitPos)
    {
        bool sticky = false;
        int limbOff = bitPos >> 6;
        int bitOff = bitPos & 63;
        for (int s = 0; s < src.Length; s++)
        {
            ulong v = src[s];
            if (v == 0)
                continue;
            int i = s + limbOff;
            ulong lo = v << bitOff;
            ulong hi = bitOff == 0 ? 0 : v >> (64 - bitOff);
            if (i >= 0)
            {
                Debug.Assert(i < dst.Length);
                dst[i] |= lo;
            }
            else if (lo != 0)
            {
                sticky = true;
            }

            if (hi != 0)
            {
                if (i + 1 >= 0)
                {
                    Debug.Assert(i + 1 < dst.Length);
                    dst[i + 1] |= hi;
                }
                else
                {
                    sticky = true;
                }
            }
        }

        return sticky;
    }

    /// <summary>compares the magnitudes of two finite nonzero values</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static int CompareMagnitude(in BigFloat a, in BigFloat b)
    {
        if (a._exp != b._exp)
            return a._exp > b._exp ? 1 : -1;
        ReadOnlySpan<ulong> x = a.Limbs, y = b.Limbs;
        int nx = x.Length, ny = y.Length;
        int n = Math.Max(nx, ny);
        for (int k = 1; k <= n; k++)
        {
            ulong xv = k <= nx ? x[nx - k] : 0;
            ulong yv = k <= ny ? y[ny - k] : 0;
            if (xv != yv)
                return xv > yv ? 1 : -1;
        }

        return 0;
    }

    // ------------------------------------------------------------------------------------------
    // arithmetic
    // ------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static int ResultPrec(int pa, int pb)
    {
        int p = DefaultBits;
        if (pa > p)
            p = pa;
        if (pb > p)
            p = pb;
        return p;
    }

    private static BigFloat AddSub(in BigFloat a, in BigFloat b, bool negateB) => AddSub(a, b, negateB, ResultPrec(a._prec, b._prec));

    /// <summary>a + b (or a - b) correctly rounded to p bits</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static BigFloat AddSub(in BigFloat a, in BigFloat b, bool negateB, int p)
    {
        bool sa = a.Neg, sb = b.Neg ^ negateB;
        int ka = a.Kind, kb = b.Kind;

        if (ka != KindNormal || kb != KindNormal)
        {
            if (ka == KindNaN || kb == KindNaN)
                return MakeNaN(p);
            if (ka == KindInf)
                return kb == KindInf && sa != sb ? MakeNaN(p) : MakeInf(sa, p);
            if (kb == KindInf)
                return MakeInf(sb, p);
            if (ka == KindZero && kb == KindZero)
                return MakeZero(sa && sb, p); // round to nearest: -0 only if both are -0
            if (ka == KindZero)
                return Rounded(b, sb, p);
            return Rounded(a, sa, p);
        }

        int cmp = CompareMagnitude(a, b);
        if (cmp == 0 && sa != sb)
            return MakeZero(false, p);

        ref readonly BigFloat x = ref a;
        ref readonly BigFloat y = ref b;
        bool sx = sa, sy = sb;
        if (cmp < 0)
        {
            x = ref b;
            y = ref a;
            sx = sb;
            sy = sa;
        }

        long dl = (long)x._exp - y._exp;
        ReadOnlySpan<ulong> X = x.Limbs, Y = y.Limbs;
        int np = LimbCount(p);
        if (X.Length == np && Y.Length == np && np <= InlineLimbs && dl < 64L * (np + 1))
        {
            return np == 3
                ? AddSub3(X[0], X[1], X[2], Y[0], Y[1], Y[2], (int)dl, sx == sy, p, x._exp, sx)
                : AddSubSmall(X, Y, (int)dl, sx == sy, np, p, x._exp, sx);
        }
        int w = Math.Max(Math.Max(X.Length, Y.Length), np) + 2;

        // y is far below the rounding position of x: only its sign matters (as a sticky contribution)
        if (dl > 64L * w + 64)
            return AddTiny(x, sx, sx == sy, p);

        int d = (int)dl;
        Span<ulong> W = w <= 64 ? stackalloc ulong[w] : new ulong[w];
        Span<ulong> T = w <= 64 ? stackalloc ulong[w] : new ulong[w];

        W.Clear();
        T.Clear();

        // x with its top limb at index w-2 (limb w-1 is headroom for a carry), y shifted right by d bits
        X.CopyTo(W.Slice(w - 1 - X.Length));
        bool sticky = PlaceShifted(Y, T, 64 * (w - 1 - Y.Length) - d);

        ref ulong wr = ref MemoryMarshal.GetReference(W);
        ref ulong tr = ref MemoryMarshal.GetReference(T);
        if (sx == sy)
        {
            ulong carry = 0;
            for (int i = 0; i < w; i++)
            {
                ref ulong wi = ref Unsafe.Add(ref wr, i);
                ulong wv = wi;
                ulong s1 = wv + Unsafe.Add(ref tr, i);
                ulong c1 = s1 < wv ? 1UL : 0UL;
                ulong s2 = s1 + carry;
                ulong c2 = s2 < s1 ? 1UL : 0UL;
                wi = s2;
                carry = c1 + c2;
            }
        }
        else
        {
            ulong borrow = 0;
            for (int i = 0; i < w; i++)
            {
                ref ulong wi = ref Unsafe.Add(ref wr, i);
                ulong wv = wi, tv = Unsafe.Add(ref tr, i);
                ulong d1 = wv - tv;
                ulong b1 = wv < tv ? 1UL : 0UL;
                ulong d2 = d1 - borrow;
                ulong b2 = d1 < borrow ? 1UL : 0UL;
                wi = d2;
                borrow = b1 + b2;
            }

            Debug.Assert(borrow == 0);
            if (sticky)
            {
                // the exact difference lies strictly between W - 1 and W (in units of the last bit of W)
                for (int i = 0; i < w; i++)
                {
                    ulong old = W[i];
                    W[i] = old - 1;
                    if (old != 0)
                        break;
                }
            }
        }

        int lz = LeadingZeros(W);
        Debug.Assert(lz < 64 * w);
        ShiftLeft(W, lz);
        long exp = (long)x._exp + 64 - lz;
        Span<ulong> r = np <= 64 ? stackalloc ulong[np] : new ulong[np];
        if (RoundInto(W, sticky, p, r))
            exp++;
        return MakeChecked(r, exp, p, sx);
    }

    /// <summary>
    /// |x| + |y| (<paramref name="add"/>) or |x| - |y| for |x| &gt;= |y| &gt; 0, where x, y and the result have the same
    /// number n &lt;= InlineLimbs of limbs and y is shifted right by d &lt; 64 (n + 1) bits relative to x; correctly
    /// rounded to p bits. Works on n + 1 limbs: one guard limb below the mantissa plus a sticky bit for the bits of
    /// y below it (as the general path).
    /// </summary>
    private static BigFloat AddSubSmall(ReadOnlySpan<ulong> X, ReadOnlySpan<ulong> Y, int d, bool add, int n, int p, long ex, bool neg)
    {
        Span<ulong> buf = stackalloc ulong[InlineLimbs + 1];
        ref ulong s0 = ref MemoryMarshal.GetReference(buf);
        ref ulong xr = ref MemoryMarshal.GetReference(X);
        ref ulong yr = ref MemoryMarshal.GetReference(Y);
        int ls = d >> 6, bs = d & 63;

        // y extended by a zero guard limb: ye(k) = Y[k - 1] for 1 <= k <= n, else 0; aligned limb k of y >> d is
        // (ye(k + ls) >> bs) | (ye(k + ls + 1) << (64 - bs)); everything below limb 0 only matters as sticky bit
        bool sticky = false;
        for (int j = 1; j < ls; j++)
        {
            if (Unsafe.Add(ref yr, j - 1) != 0)
            {
                sticky = true;
                break;
            }
        }

        if (ls >= 1 && bs > 0 && (Unsafe.Add(ref yr, ls - 1) & ((1UL << bs) - 1)) != 0)
            sticky = true;

        ulong carry = 0;
        for (int k = 0; k <= n; k++)
        {
            int j = k + ls; // ye index of the low part
            ulong lo = (uint)(j - 1) < (uint)n ? Unsafe.Add(ref yr, j - 1) : 0;
            ulong t = bs == 0 ? lo : (lo >> bs) | ((uint)j < (uint)n ? Unsafe.Add(ref yr, j) << (64 - bs) : 0);
            ulong w = k == 0 ? 0 : Unsafe.Add(ref xr, k - 1);
            ref ulong sk = ref Unsafe.Add(ref s0, k);
            if (add)
            {
                ulong s1 = w + t;
                ulong c1 = s1 < w ? 1UL : 0UL;
                ulong s2 = s1 + carry;
                carry = c1 + (s2 < s1 ? 1UL : 0UL);
                sk = s2;
            }
            else
            {
                ulong d1 = w - t;
                ulong b1 = w < t ? 1UL : 0UL;
                ulong d2 = d1 - carry;
                carry = b1 + (d1 < carry ? 1UL : 0UL);
                sk = d2;
            }
        }

        long exp = ex;
        if (add)
        {
            if (carry != 0)
            {
                // shift right by one bit; the carry becomes the top bit, the lowest bit joins the sticky bit
                sticky |= (s0 & 1) != 0;
                for (int k = 0; k < n; k++)
                    Unsafe.Add(ref s0, k) = (Unsafe.Add(ref s0, k) >> 1) | (Unsafe.Add(ref s0, k + 1) << 63);
                Unsafe.Add(ref s0, n) = (Unsafe.Add(ref s0, n) >> 1) | (1UL << 63);
                exp++;
            }
        }
        else
        {
            Debug.Assert(carry == 0);
            if (sticky)
            {
                // the exact difference lies strictly between S - 1 and S (in units of the last bit of the guard limb)
                for (int k = 0; k <= n; k++)
                {
                    ref ulong sk = ref Unsafe.Add(ref s0, k);
                    ulong old = sk;
                    sk = old - 1;
                    if (old != 0)
                        break;
                }
            }

            Span<ulong> sv = buf.Slice(0, n + 1);
            int lz = LeadingZeros(sv);
            Debug.Assert(lz < 64 * (n + 1));
            ShiftLeft(sv, lz);
            exp -= lz;
        }

        return RoundGuarded(buf.Slice(0, n + 1), sticky, p, exp, neg);
    }

    /// <summary>
    /// |x| +- |y| for 3 limb mantissas x2:x1:x0 &gt;= y2:y1:y0 (as values, y shifted right by d &lt; 256 bits) rounded to
    /// p bits (129 &lt;= p &lt;= 192): <see cref="AddSubSmall"/> unrolled so that all limbs stay in registers.
    /// </summary>
    private static BigFloat AddSub3(ulong x0, ulong x1, ulong x2, ulong y0, ulong y1, ulong y2, int d, bool add, int p, long exp, bool neg)
    {
        // t3:t2:t1:t0 = (y2:y1:y0:0) >> d aligned with s3:s2:s1:s0 = x2:x1:x0:0 (s0 is the guard limb); bits of y
        // shifted below t0 only matter as sticky bit
        ulong t0 = 0, t1 = y0, t2 = y1, t3 = y2;
        bool sticky = false;
        switch (d >> 6)
        {
            case 1:
                t0 = t1;
                t1 = t2;
                t2 = t3;
                t3 = 0;
                break;
            case 2:
                sticky = t1 != 0;
                t0 = t2;
                t1 = t3;
                t2 = 0;
                t3 = 0;
                break;
            case 3:
                sticky = (t1 | t2) != 0;
                t0 = t3;
                t1 = 0;
                t2 = 0;
                t3 = 0;
                break;
        }

        int bs = d & 63;
        if (bs > 0)
        {
            sticky |= (t0 << (64 - bs)) != 0;
            t0 = (t0 >> bs) | (t1 << (64 - bs));
            t1 = (t1 >> bs) | (t2 << (64 - bs));
            t2 = (t2 >> bs) | (t3 << (64 - bs));
            t3 >>= bs;
        }

        ulong s0, s1, s2, s3, c, u;
        if (add)
        {
            s0 = t0;
            s1 = x0 + t1;
            c = s1 < x0 ? 1UL : 0UL;
            u = x1 + t2;
            s2 = u + c;
            c = (u < x1 ? 1UL : 0UL) + (s2 < u ? 1UL : 0UL);
            u = x2 + t3;
            s3 = u + c;
            c = (u < x2 ? 1UL : 0UL) + (s3 < u ? 1UL : 0UL);
            if (c != 0)
            {
                // shift right by one bit; the carry becomes the top bit, the lowest bit joins the sticky bit
                sticky |= (s0 & 1) != 0;
                s0 = (s0 >> 1) | (s1 << 63);
                s1 = (s1 >> 1) | (s2 << 63);
                s2 = (s2 >> 1) | (s3 << 63);
                s3 = (s3 >> 1) | (1UL << 63);
                exp++;
            }
        }
        else
        {
            s0 = 0 - t0;
            c = t0 != 0 ? 1UL : 0UL;
            u = x0 - t1;
            s1 = u - c;
            c = (x0 < t1 ? 1UL : 0UL) + (u < c ? 1UL : 0UL);
            u = x1 - t2;
            s2 = u - c;
            c = (x1 < t2 ? 1UL : 0UL) + (u < c ? 1UL : 0UL);
            u = x2 - t3;
            s3 = u - c;
            Debug.Assert((x2 < t3 ? 1UL : 0UL) + (u < c ? 1UL : 0UL) == 0);
            if (sticky)
            {
                // the exact difference lies strictly between S - 1 and S (in units of the last bit of the guard limb)
                if (s0-- == 0 && s1-- == 0 && s2-- == 0)
                    s3--;
            }

            // normalize: shift left by the number of leading zeros (cancellation)
            if (s3 == 0)
            {
                if (s2 != 0)
                {
                    s3 = s2; s2 = s1; s1 = s0; s0 = 0; exp -= 64;
                }
                else if (s1 != 0)
                {
                    s3 = s1; s2 = s0; s1 = 0; s0 = 0; exp -= 128;
                }
                else
                {
                    Debug.Assert(s0 != 0);
                    s3 = s0; s2 = 0; s1 = 0; s0 = 0; exp -= 192;
                }
            }

            int lz = BitOperations.LeadingZeroCount(s3);
            if (lz > 0)
            {
                s3 = (s3 << lz) | (s2 >> (64 - lz));
                s2 = (s2 << lz) | (s1 >> (64 - lz));
                s1 = (s1 << lz) | (s0 >> (64 - lz));
                s0 <<= lz;
                exp -= lz;
            }
        }

        return Round3(s1, s2, s3, s0, sticky, p, exp, neg);
    }

    /// <summary>(a2:a1:a0) * (b2:b1:b0) for 3 limb mantissas rounded to p bits (129 &lt;= p &lt;= 192): the common case
    /// of precision boosting (50 and 57 digits), unrolled so that all limbs stay in registers.</summary>
    private static BigFloat Mul3(ulong a0, ulong a1, ulong a2, ulong b0, ulong b1, ulong b2, int p, long exp, bool neg)
    {
        // row a0
        ulong h, l, c, t;
        ulong r0, r1, r2, r3, r4, r5;
        h = Math.BigMul(a0, b0, out r0);
        c = h;
        h = Math.BigMul(a0, b1, out l);
        r1 = l + c;
        c = h + (r1 < l ? 1UL : 0UL);
        h = Math.BigMul(a0, b2, out l);
        r2 = l + c;
        r3 = h + (r2 < l ? 1UL : 0UL);

        // row a1: r1..r4 += a1 * b
        h = Math.BigMul(a1, b0, out l);
        r1 += l;
        c = h + (r1 < l ? 1UL : 0UL);
        h = Math.BigMul(a1, b1, out l);
        t = r2 + l;
        ulong k = t < l ? 1UL : 0UL;
        r2 = t + c;
        k += r2 < t ? 1UL : 0UL;
        c = h + k;
        h = Math.BigMul(a1, b2, out l);
        t = r3 + l;
        k = t < l ? 1UL : 0UL;
        r3 = t + c;
        k += r3 < t ? 1UL : 0UL;
        r4 = h + k;

        // row a2: r2..r5 += a2 * b
        h = Math.BigMul(a2, b0, out l);
        r2 += l;
        c = h + (r2 < l ? 1UL : 0UL);
        h = Math.BigMul(a2, b1, out l);
        t = r3 + l;
        k = t < l ? 1UL : 0UL;
        r3 = t + c;
        k += r3 < t ? 1UL : 0UL;
        c = h + k;
        h = Math.BigMul(a2, b2, out l);
        t = r4 + l;
        k = t < l ? 1UL : 0UL;
        r4 = t + c;
        k += r4 < t ? 1UL : 0UL;
        r5 = h + k;

        // normalize (at most one leading zero bit), then round r5:r4:r3 with guard r2 and sticky r1, r0
        bool sticky;
        if ((r5 >> 63) == 0)
        {
            r5 = (r5 << 1) | (r4 >> 63);
            r4 = (r4 << 1) | (r3 >> 63);
            r3 = (r3 << 1) | (r2 >> 63);
            r2 = (r2 << 1) | (r1 >> 63);
            sticky = ((r1 << 1) | r0) != 0;
            exp--;
        }
        else
        {
            sticky = (r1 | r0) != 0;
        }

        return Round3(r3, r4, r5, r2, sticky, p, exp, neg);
    }

    /// <summary>rounds the normalized mantissa m2:m1:m0 with guard limb g and a sticky bit for the bits below to p bits
    /// (129 &lt;= p &lt;= 192, to nearest even) and makes the result</summary>
    private static BigFloat Round3(ulong m0, ulong m1, ulong m2, ulong g, bool sticky, int p, long exp, bool neg)
    {
        Debug.Assert((m2 >> 63) == 1 && LimbCount(p) == 3);
        int sh = 192 - p; // unused low bits of m0
        bool round;
        if (sh > 0)
        {
            round = ((m0 >> (sh - 1)) & 1) != 0;
            sticky |= (m0 & ((1UL << (sh - 1)) - 1)) != 0 || g != 0;
            m0 &= ~((1UL << sh) - 1);
        }
        else
        {
            round = (g >> 63) != 0;
            sticky |= (g << 1) != 0;
        }

        if (round && (sticky || ((m0 >> sh) & 1) != 0))
        {
            ulong inc = 1UL << sh;
            m0 += inc;
            if (m0 < inc && ++m1 == 0 && ++m2 == 0)
            {
                // mantissa was all ones
                m2 = 1UL << 63;
                exp++;
            }
        }

        if (exp > MaxExp)
            return MakeInf(neg, p);
        if (exp < MinExp)
            return MakeZero(neg, p);
        return new BigFloat(m0, m1, m2, (int)exp, p, neg);
    }

    /// <summary>finite nonzero value with a 3 limb mantissa m2:m1:m0 (normalized, unused low bits zero)</summary>
    private BigFloat(ulong m0, ulong m1, ulong m2, int exp, int prec, bool neg)
    {
        BigFloatLimbs l = default;
        l[0] = m0;
        l[1] = m1;
        l[2] = m2;
        _inl = l;
        _big = null;
        _exp = exp;
        _prec = prec;
        _flags = (byte)(KindNormal | (neg ? NegFlag : 0));
    }

    /// <summary>|a| * |b| for mantissas of n &lt;= SmallLimbs limbs each, rounded to p bits with n limbs.</summary>
    private static BigFloat MulSmall(ReadOnlySpan<ulong> A, ReadOnlySpan<ulong> B, int n, int p, long exp, bool neg)
    {
        Span<ulong> P = stackalloc ulong[2 * SmallLimbs];
        ref ulong pr = ref MemoryMarshal.GetReference(P);
        ref ulong ar = ref MemoryMarshal.GetReference(A);
        ref ulong br = ref MemoryMarshal.GetReference(B);
        {
            ulong a0 = ar;
            ulong carry = 0;
            for (int j = 0; j < n; j++)
            {
                ulong hi = Math.BigMul(a0, Unsafe.Add(ref br, j), out ulong lo);
                ulong s2 = lo + carry;
                Unsafe.Add(ref pr, j) = s2;
                carry = hi + (s2 < lo ? 1UL : 0UL);
            }

            Unsafe.Add(ref pr, n) = carry;
        }

        for (int i = 1; i < n; i++)
        {
            ulong ai = Unsafe.Add(ref ar, i);
            ref ulong row = ref Unsafe.Add(ref pr, i);
            ulong carry = 0;
            for (int j = 0; j < n; j++)
            {
                ulong hi = Math.BigMul(ai, Unsafe.Add(ref br, j), out ulong lo);
                ref ulong pij = ref Unsafe.Add(ref row, j);
                ulong s = pij + lo;
                ulong c = s < lo ? 1UL : 0UL;
                ulong s2 = s + carry;
                c += s2 < s ? 1UL : 0UL;
                pij = s2;
                carry = hi + c;
            }

            Unsafe.Add(ref row, n) = carry;
        }

        // the product of two normalized mantissas has at most one leading zero bit
        int top = 2 * n - 1;
        if ((Unsafe.Add(ref pr, top) >> 63) == 0)
        {
            for (int k = top; k > 0; k--)
                Unsafe.Add(ref pr, k) = (Unsafe.Add(ref pr, k) << 1) | (Unsafe.Add(ref pr, k - 1) >> 63);
            pr <<= 1;
            exp--;
        }

        // round limbs n .. 2n-1 with guard limb n-1; the limbs below only matter as sticky bit
        bool sticky = false;
        for (int k = 0; k < n - 1; k++)
        {
            if (Unsafe.Add(ref pr, k) != 0)
            {
                sticky = true;
                break;
            }
        }

        return RoundGuarded(P.Slice(n - 1, n + 1), sticky, p, exp, neg);
    }

    /// <summary>
    /// rounds the normalized n + 1 limbs <paramref name="s"/> (s[0] is a guard limb below the n mantissa limbs) plus
    /// a sticky bit for the bits below to p bits (n = LimbCount(p)), to nearest even, and makes the result
    /// </summary>
    private static BigFloat RoundGuarded(Span<ulong> s, bool sticky, int p, long exp, bool neg)
    {
        int n = s.Length - 1;
        Debug.Assert(n == LimbCount(p) && (s[n] >> 63) == 1);
        ref ulong s0 = ref MemoryMarshal.GetReference(s);
        ref ulong s1 = ref Unsafe.Add(ref s0, 1);
        int sh = 64 * n - p; // unused low bits of the lowest mantissa limb
        bool round;
        if (sh > 0)
        {
            round = ((s1 >> (sh - 1)) & 1) != 0;
            sticky |= (s1 & ((1UL << (sh - 1)) - 1)) != 0 || s0 != 0;
            s1 &= ~((1UL << sh) - 1);
        }
        else
        {
            round = (s0 >> 63) != 0;
            sticky |= (s0 << 1) != 0;
        }

        if (round && (sticky || ((s1 >> sh) & 1) != 0))
        {
            // add one ulp
            ulong inc = 1UL << sh;
            bool carryOut = true;
            for (int k = 1; k <= n; k++)
            {
                ref ulong sk = ref Unsafe.Add(ref s0, k);
                ulong old = sk;
                sk = old + inc;
                if (sk >= old)
                {
                    carryOut = false;
                    break;
                }

                inc = 1;
            }

            if (carryOut)
            {
                // mantissa was all ones
                for (int k = 1; k < n; k++)
                    Unsafe.Add(ref s0, k) = 0;
                Unsafe.Add(ref s0, n) = 1UL << 63;
                exp++;
            }
        }

        return MakeChecked(s.Slice(1), exp, p, neg);
    }

    /// <summary>x plus (or minus) a nonzero value far below the last bit of x, rounded to p bits</summary>
    private static BigFloat AddTiny(in BigFloat x, bool sx, bool add, int p)
    {
        ReadOnlySpan<ulong> X = x.Limbs;
        int np = LimbCount(p);
        int w = Math.Max(X.Length, np) + 1;
        Span<ulong> W = stackalloc ulong[w];
        W.Clear();
        X.CopyTo(W.Slice(w - X.Length));
        long exp = x._exp;
        if (!add)
        {
            // x - tiny: lies strictly between x - ulp_w and x
            for (int i = 0; i < w; i++)
            {
                ulong old = W[i];
                W[i] = old - 1;
                if (old != 0)
                    break;
            }

            int lz = LeadingZeros(W);
            ShiftLeft(W, lz);
            exp -= lz;
        }

        Span<ulong> r = stackalloc ulong[np];
        if (RoundInto(W, true, p, r))
            exp++;
        return MakeChecked(r, exp, p, sx);
    }

    /// <summary>value <paramref name="x"/> with sign <paramref name="neg"/> at precision p (rounded if p is smaller
    /// than the precision of x)</summary>
    private static BigFloat Rounded(in BigFloat x, bool neg, int p)
    {
        if (x.Kind != KindNormal)
            return new BigFloat((byte)x.Kind, neg, p);
        if (p >= x._prec)
            return new BigFloat(x, neg, p);
        int np = LimbCount(p);
        Span<ulong> r = np <= 64 ? stackalloc ulong[np] : new ulong[np];
        long exp = x._exp;
        if (RoundInto(x.Limbs, false, p, r))
            exp++;
        return MakeChecked(r, exp, p, neg);
    }

    private static BigFloat Mul(in BigFloat a, in BigFloat b) => Mul(a, b, ResultPrec(a._prec, b._prec));

    /// <summary>a * b correctly rounded to p bits</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static BigFloat Mul(in BigFloat a, in BigFloat b, int p)
    {
        bool neg = a.Neg ^ b.Neg;
        int ka = a.Kind, kb = b.Kind;

        if (ka != KindNormal || kb != KindNormal)
        {
            if (ka == KindNaN || kb == KindNaN)
                return MakeNaN(p);
            if (ka == KindInf || kb == KindInf)
                return ka == KindZero || kb == KindZero ? MakeNaN(p) : MakeInf(neg, p);
            return MakeZero(neg, p);
        }

        ReadOnlySpan<ulong> A = a.Limbs, B = b.Limbs;
        int na = A.Length, nb = B.Length;
        if (na == nb && na <= SmallLimbs && LimbCount(p) == na)
        {
            return na == 3
                ? Mul3(A[0], A[1], A[2], B[0], B[1], B[2], p, (long)a._exp + b._exp, neg)
                : MulSmall(A, B, na, p, (long)a._exp + b._exp, neg);
        }
        int nr = na + nb;
        Span<ulong> P = nr <= 2 * InlineLimbs ? stackalloc ulong[2 * InlineLimbs] : nr <= 128 ? stackalloc ulong[nr] : new ulong[nr];
        ref ulong pr = ref MemoryMarshal.GetReference(P);
        ref ulong ar = ref MemoryMarshal.GetReference(A);
        ref ulong br = ref MemoryMarshal.GetReference(B);

        // schoolbook multiplication; the first row initializes P[0 .. nb]
        {
            ulong a0 = ar;
            ulong carry = 0;
            for (int j = 0; j < nb; j++)
            {
                ulong hi = Math.BigMul(a0, Unsafe.Add(ref br, j), out ulong lo);
                ulong s2 = lo + carry;
                Unsafe.Add(ref pr, j) = s2;
                carry = hi + (s2 < lo ? 1UL : 0UL);
            }

            Unsafe.Add(ref pr, nb) = carry;
        }

        for (int i = 1; i < na; i++)
        {
            ulong ai = Unsafe.Add(ref ar, i);
            ref ulong row = ref Unsafe.Add(ref pr, i);
            if (ai == 0)
            {
                Unsafe.Add(ref row, nb) = 0;
                continue;
            }

            ulong carry = 0;
            for (int j = 0; j < nb; j++)
            {
                ulong hi = Math.BigMul(ai, Unsafe.Add(ref br, j), out ulong lo);
                ref ulong pij = ref Unsafe.Add(ref row, j);
                ulong s = pij + lo;
                ulong c = s < lo ? 1UL : 0UL;
                ulong s2 = s + carry;
                c += s2 < s ? 1UL : 0UL;
                pij = s2;
                carry = hi + c;
            }

            Unsafe.Add(ref row, nb) = carry;
        }

        P = P.Slice(0, nr);

        int lz = (P[nr - 1] >> 63) != 0 ? 0 : 1;
        if (lz != 0)
            ShiftLeft(P, 1);
        long exp = (long)a._exp + b._exp - lz;
        int np = LimbCount(p);
        Span<ulong> r = np <= 64 ? stackalloc ulong[np] : new ulong[np];
        if (RoundInto(P, false, p, r))
            exp++;
        return MakeChecked(r, exp, p, neg);
    }

    private static BigFloat Div(in BigFloat a, in BigFloat b) => Div(a, b, ResultPrec(a._prec, b._prec));

    /// <summary>a / b correctly rounded to p bits</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static BigFloat Div(in BigFloat a, in BigFloat b, int p)
    {
        bool neg = a.Neg ^ b.Neg;
        int ka = a.Kind, kb = b.Kind;

        if (ka != KindNormal || kb != KindNormal)
        {
            if (ka == KindNaN || kb == KindNaN)
                return MakeNaN(p);
            if (ka == KindInf)
                return kb == KindInf ? MakeNaN(p) : MakeInf(neg, p);
            if (kb == KindInf)
                return MakeZero(neg, p);
            if (kb == KindZero)
                return ka == KindZero ? MakeNaN(p) : MakeInf(neg, p);
            return MakeZero(neg, p);
        }

        ReadOnlySpan<ulong> A = a.Limbs, B = b.Limbs;
        if (A.Length == B.Length && A.Length <= SmallLimbs && LimbCount(p) == A.Length && p < 64 * A.Length)
            return DivSmall(A, B, A.Length, p, (long)a._exp - b._exp, neg);

        // strip zero low limbs of the divisor (e.g. values converted from doubles)
        int bLow = 0;
        while (B[bLow] == 0)
            bLow++;
        ReadOnlySpan<ulong> Bs = B.Slice(bLow);
        int na = A.Length, nb = Bs.Length;

        // quotient of (A << k) / Bs with at least p + 2 bits
        int k = Math.Max(0, p + 2 - 64 * na + 64 * nb);
        int nu = (64 * na + k + 31) / 32 + 1;          // dividend digits (32 bit)
        int nv = 2 * nb;
        Span<uint> u = nu <= 256 ? stackalloc uint[nu + 1] : new uint[nu + 1];
        Span<uint> v = nv <= 256 ? stackalloc uint[nv] : new uint[nv];
        u.Clear();

        // place A at bit offset k in u
        {
            int limbOff = k >> 5, bitOff = k & 31;
            for (int i = 0; i < na; i++)
            {
                ulong x = A[i];
                for (int h = 0; h < 2; h++)
                {
                    uint dgt = (uint)(x >> (32 * h));
                    if (dgt == 0)
                        continue;
                    int pos = 2 * i + h + limbOff;
                    ulong wide = (ulong)dgt << bitOff;
                    u[pos] |= (uint)wide;
                    u[pos + 1] |= (uint)(wide >> 32);
                }
            }
        }

        for (int i = 0; i < nb; i++)
        {
            v[2 * i] = (uint)Bs[i];
            v[2 * i + 1] = (uint)(Bs[i] >> 32);
        }

        int vlen = nv;
        while (vlen > 1 && v[vlen - 1] == 0)
            vlen--;
        int ulen = nu;
        while (ulen > 1 && u[ulen - 1] == 0)
            ulen--;

        int nq = ulen - vlen + 1;
        Span<uint> q = nq <= 256 ? stackalloc uint[nq + 1] : new uint[nq + 1];
        q.Clear();
        bool remNonZero = DivRemDigits(u.Slice(0, ulen + 1), ulen, v.Slice(0, vlen), q);

        // quotient digits -> limbs
        int nql = (nq + 1) / 2 + 1;
        Span<ulong> Q = nql <= 128 ? stackalloc ulong[nql] : new ulong[nql];
        Q.Clear();
        for (int i = 0; i < nq; i++)
            Q[i >> 1] |= (ulong)q[i] << (32 * (i & 1));

        int lz = LeadingZeros(Q);
        int t = 64 * nql - 1 - lz; // index of the top bit
        ShiftLeft(Q, lz);
        // a/b = (A<<k)/Bs * 2^(ea - 64na - k - (eb - 64*(nb + bLow)) - 64*bLow)
        long exp = (long)a._exp - 64L * na - k - b._exp + 64L * B.Length - 64L * bLow + t + 1;
        int np = LimbCount(p);
        Span<ulong> r = np <= 64 ? stackalloc ulong[np] : new ulong[np];
        if (RoundInto(Q, remNonZero, p, r))
            exp++;
        return MakeChecked(r, exp, p, neg);
    }

    /// <summary>
    /// |a| / |b| for mantissas of n &lt;= SmallLimbs limbs each, rounded to p &lt; 64 n bits with n limbs: Knuth's
    /// algorithm D on 64 bit limbs (128 by 64 bit divisions with UInt128.DivRem). The quotient
    /// Q = floor(a * 2^(64 n) / b) of the integer mantissas has 64 n or 64 n + 1 bits, so the rounding bit lies inside
    /// its lowest mantissa limb; a nonzero remainder is the sticky bit. <paramref name="exp"/> is ea - eb.
    /// </summary>
    private static BigFloat DivSmall(ReadOnlySpan<ulong> A, ReadOnlySpan<ulong> B, int n, int p, long exp, bool neg)
    {
        // divisor without its zero low limbs (values converted from doubles have one significant limb); its top bit
        // is set, so no normalization shift is needed: Q = floor(a * 2^(64 nv) / v) with v = b / 2^(64 (n - nv))
        int bLow = 0;
        while (B[bLow] == 0)
            bLow++;
        int nv = n - bLow;
        ReadOnlySpan<ulong> v = B.Slice(bLow);

        // u = a * 2^(64 nv) with a zero top limb; the quotient has n + 1 limbs, stored at q[1 ..] below a zero guard
        // limb for the rounding
        int m = n + nv;
        Span<ulong> u = stackalloc ulong[2 * SmallLimbs + 1];
        Span<ulong> q = stackalloc ulong[SmallLimbs + 2];
        ref ulong ur = ref MemoryMarshal.GetReference(u);
        ref ulong vr = ref MemoryMarshal.GetReference(v);
        ref ulong qr = ref Unsafe.Add(ref MemoryMarshal.GetReference(q), 1);
        for (int i = 0; i < nv; i++)
            Unsafe.Add(ref ur, i) = 0;
        for (int i = 0; i < n; i++)
            Unsafe.Add(ref ur, nv + i) = A[i];
        Unsafe.Add(ref ur, m) = 0;

        bool sticky;
        if (nv == 1)
        {
            ulong d = vr, r = 0;
            for (int j = m - 1; j >= 0; j--)
            {
                (UInt128 qq, UInt128 rr) = UInt128.DivRem(new UInt128(r, Unsafe.Add(ref ur, j)), d);
                Unsafe.Add(ref qr, j) = (ulong)qq;
                r = (ulong)rr;
            }

            sticky = r != 0;
        }
        else
        {
            ulong vTop = Unsafe.Add(ref vr, nv - 1), vNext = Unsafe.Add(ref vr, nv - 2);
            for (int j = m - nv; j >= 0; j--)
            {
                // estimate the quotient limb from the top two limbs (it is at most 2 too large after the test)
                ulong uTop = Unsafe.Add(ref ur, j + nv), uNext = Unsafe.Add(ref ur, j + nv - 1);
                ulong qhat, rhat;
                bool rhatBig;
                if (uTop >= vTop)
                {
                    Debug.Assert(uTop == vTop);
                    qhat = ulong.MaxValue;
                    rhat = uNext + vTop;
                    rhatBig = rhat < vTop; // rhat >= 2^64: the test below cannot succeed
                }
                else
                {
                    (UInt128 qq, UInt128 rr) = UInt128.DivRem(new UInt128(uTop, uNext), vTop);
                    qhat = (ulong)qq;
                    rhat = (ulong)rr;
                    rhatBig = false;
                }

                ulong u2 = Unsafe.Add(ref ur, j + nv - 2);
                while (!rhatBig)
                {
                    ulong ph = Math.BigMul(qhat, vNext, out ulong pl);
                    if (ph < rhat || (ph == rhat && pl <= u2))
                        break;
                    qhat--;
                    ulong old = rhat;
                    rhat += vTop;
                    rhatBig = rhat < old;
                }

                // multiply and subtract
                ulong carry = 0, borrow = 0;
                for (int i = 0; i < nv; i++)
                {
                    ulong ph = Math.BigMul(qhat, Unsafe.Add(ref vr, i), out ulong pl);
                    pl += carry;
                    carry = ph + (pl < carry ? 1UL : 0UL);
                    ref ulong ui = ref Unsafe.Add(ref ur, i + j);
                    ulong t = ui - pl;
                    ulong b1 = ui < pl ? 1UL : 0UL;
                    ulong t2 = t - borrow;
                    borrow = b1 + (t < borrow ? 1UL : 0UL);
                    ui = t2;
                }

                ref ulong utop = ref Unsafe.Add(ref ur, j + nv);
                ulong tt = utop - carry;
                ulong bb = utop < carry ? 1UL : 0UL;
                ulong tt2 = tt - borrow;
                bb += tt < borrow ? 1UL : 0UL;
                utop = tt2;

                if (bb != 0)
                {
                    // qhat was one too large: add back
                    qhat--;
                    ulong c = 0;
                    for (int i = 0; i < nv; i++)
                    {
                        ref ulong ui = ref Unsafe.Add(ref ur, i + j);
                        ulong vi = Unsafe.Add(ref vr, i);
                        ulong s1 = ui + vi;
                        ulong c1 = s1 < vi ? 1UL : 0UL;
                        ulong s2 = s1 + c;
                        c = c1 + (s2 < s1 ? 1UL : 0UL);
                        ui = s2;
                    }

                    utop += c;
                }

                Unsafe.Add(ref qr, j) = qhat;
            }

            sticky = false;
            for (int i = 0; i < nv; i++)
            {
                if (Unsafe.Add(ref ur, i) != 0)
                {
                    sticky = true;
                    break;
                }
            }
        }

        // Q = q[0 .. n] has 64 n + 1 bits if its top limb is 1: shift it right by one bit (the lowest bit joins the
        // sticky bit); the mantissa is then q[0 .. n-1] with the zero guard limb below
        if (Unsafe.Add(ref qr, n) != 0)
        {
            Debug.Assert(Unsafe.Add(ref qr, n) == 1);
            sticky |= (qr & 1) != 0;
            for (int k = 0; k < n; k++)
                Unsafe.Add(ref qr, k) = (Unsafe.Add(ref qr, k) >> 1) | (Unsafe.Add(ref qr, k + 1) << 63);
            exp++;
        }

        q[0] = 0;
        return RoundGuarded(q.Slice(0, n + 1), sticky, p, exp, neg);
    }

    /// <summary>Knuth algorithm D on 32 bit digits: q = u / v; returns true if the remainder is nonzero.
    /// <paramref name="u"/> has <paramref name="m"/> significant digits plus one spare (overwritten),
    /// v[^1] != 0.</summary>
    private static bool DivRemDigits(Span<uint> u, int m, ReadOnlySpan<uint> v, Span<uint> q)
    {
        int n = v.Length;
        if (m < n)
            return true; // dividend < divisor cannot happen here (quotient has >= p+2 bits)

        if (n == 1)
        {
            ulong rem = 0;
            uint dv = v[0];
            for (int j = m - 1; j >= 0; j--)
            {
                ulong cur = (rem << 32) | u[j];
                q[j] = (uint)(cur / dv);
                rem = cur % dv;
            }

            return rem != 0;
        }

        // normalize
        int s = BitOperations.LeadingZeroCount(v[n - 1]);
        Span<uint> vn = n <= 256 ? stackalloc uint[n] : new uint[n];
        for (int i = n - 1; i > 0; i--)
            vn[i] = s == 0 ? v[i] : (v[i] << s) | (uint)((ulong)v[i - 1] >> (32 - s));
        vn[0] = v[0] << s;

        Span<uint> un = u; // length m + 1
        un[m] = s == 0 ? 0 : (uint)((ulong)u[m - 1] >> (32 - s));
        for (int i = m - 1; i > 0; i--)
            un[i] = s == 0 ? u[i] : (u[i] << s) | (uint)((ulong)u[i - 1] >> (32 - s));
        un[0] = u[0] << s;

        const ulong B = 1UL << 32;
        ulong vTop = vn[n - 1], vNext = vn[n - 2];
        for (int j = m - n; j >= 0; j--)
        {
            ulong num = ((ulong)un[j + n] << 32) | un[j + n - 1];
            ulong qhat = num / vTop;
            ulong rhat = num - qhat * vTop;
            while (qhat >= B || qhat * vNext > ((rhat << 32) | un[j + n - 2]))
            {
                qhat--;
                rhat += vTop;
                if (rhat >= B)
                    break;
            }

            // multiply and subtract
            long borrow = 0;
            ulong carry = 0;
            for (int i = 0; i < n; i++)
            {
                ulong prod = qhat * vn[i] + carry;
                carry = prod >> 32;
                long t = (long)un[i + j] - borrow - (long)(uint)prod;
                un[i + j] = (uint)t;
                borrow = t < 0 ? 1 : 0;
            }

            long tt = (long)un[j + n] - borrow - (long)carry;
            un[j + n] = (uint)tt;

            if (tt < 0)
            {
                // add back
                qhat--;
                ulong c = 0;
                for (int i = 0; i < n; i++)
                {
                    ulong sum = (ulong)un[i + j] + vn[i] + c;
                    un[i + j] = (uint)sum;
                    c = sum >> 32;
                }

                un[j + n] = (uint)((ulong)un[j + n] + c);
            }

            q[j] = (uint)qhat;
        }

        for (int i = 0; i < n; i++)
        {
            if (un[i] != 0)
                return true;
        }

        return false;
    }

    /// <summary>correctly rounded square root (mpfr_sqrt)</summary>
    public static BigFloat Sqrt(BigFloat x) => Sqrt(x, ResultPrec(x._prec, 0));

    /// <summary>square root correctly rounded to p bits</summary>
    internal static BigFloat Sqrt(in BigFloat x, int p)
    {
        switch (x.Kind)
        {
            case KindNaN:
                return MakeNaN(p);
            case KindZero:
                return MakeZero(x.Neg, p);
            case KindInf:
                return x.Neg ? MakeNaN(p) : MakeInf(false, p);
        }

        if (x.Neg)
            return MakeNaN(p);

        // x = M * 2^E with integer M; make E even and M large enough for p + 2 result bits
        ReadOnlySpan<ulong> m = x.Limbs;
        BigInteger M = ReadLimbs(m);
        long E = (long)x._exp - 64L * m.Length;
        long mBits = 64L * m.Length;
        long shift = Math.Max(0, 2L * (p + 2) - mBits + 2);
        if (((E - shift) & 1) != 0)
            shift++;
        M <<= (int)shift;
        E -= shift;
        BigInteger S = ISqrt(M);
        bool sticky = S * S != M;
        return FromScaledBigInteger(S, E / 2, sticky, false, p);
    }

    private static BigInteger ISqrt(BigInteger n)
    {
        if (n.IsZero)
            return n;
        long bits = (long)n.GetBitLength();
        BigInteger x = BigInteger.One << (int)((bits + 1) / 2);
        while (true)
        {
            BigInteger y = (x + n / x) >> 1;
            if (y >= x)
                return x;
            x = y;
        }
    }

    /// <summary>C <c>ldexp</c>: x * 2^e (exact)</summary>
    public static BigFloat Ldexp(BigFloat x, int e)
    {
        int p = ResultPrec(x._prec, 0);
        if (x.Kind != KindNormal)
            return new BigFloat((byte)x.Kind, x.Neg, p);
        long ne = (long)x._exp + e;
        BigFloat t = new(x, x.Neg, p);
        if (ne > MaxExp)
            return MakeInf(x.Neg, p);
        if (ne < MinExp)
            return MakeZero(x.Neg, p);
        return t.WithExponent((int)ne);
    }

    private BigFloat WithExponent(int e)
    {
        BigFloat r = this;
        Unsafe.AsRef(in r._exp) = e;
        return r;
    }

    /// <summary>C <c>frexp</c>: mantissa in [0.5, 1) and binary exponent</summary>
    public static BigFloat Frexp(BigFloat x, out int exp)
    {
        int p = ResultPrec(x._prec, 0);
        if (x.Kind != KindNormal)
        {
            exp = 0;
            return new BigFloat((byte)x.Kind, x.Neg, p);
        }

        exp = x._exp;
        return new BigFloat(x, x.Neg, p).WithExponent(0);
    }

    /// <summary>10^e correctly rounded to the default precision (boost <c>pow(BP(10), e)</c>)</summary>
    public static BigFloat Pow10(int e)
    {
        int p = DefaultBits;
        if (e >= 0)
            return FromBigInteger(BigInteger.Pow(10, e), p);
        return FromRational(new Rational(BigInteger.One, BigInteger.Pow(10, -e)), p);
    }

    // ------------------------------------------------------------------------------------------
    // operators
    // ------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static BigFloat operator +(BigFloat a, BigFloat b) => AddSub(a, b, false);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static BigFloat operator -(BigFloat a, BigFloat b) => AddSub(a, b, true);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static BigFloat operator *(BigFloat a, BigFloat b) => Mul(a, b);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static BigFloat operator /(BigFloat a, BigFloat b) => Div(a, b);

    public static BigFloat operator %(BigFloat a, BigFloat b)
    {
        // fmod semantics: a - trunc(a/b)*b (not used by SoPlex)
        Rational qa = a.ToRational(), qb = b.ToRational(), qq = qa / qb;
        Rational t = new(BigInteger.Divide(qq.Numerator, qq.Denominator));
        return FromRational(qa - t * qb, ResultPrec(a._prec, b._prec));
    }

    /// <summary>negation keeps the precision of the operand</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static BigFloat operator -(BigFloat a) => a.Kind == KindNaN ? a : new BigFloat(a, !a.Neg, a._prec);

    public static BigFloat operator +(BigFloat a) => a;

    public static BigFloat operator ++(BigFloat a) => a + One;

    public static BigFloat operator --(BigFloat a) => a - One;

    public static bool operator ==(BigFloat a, BigFloat b) => Compare(a, b) == 0;

    public static bool operator !=(BigFloat a, BigFloat b) => Compare(a, b) != 0 || IsNaN(a) || IsNaN(b);

    public static bool operator <(BigFloat a, BigFloat b) => Compare(a, b) == -1;

    public static bool operator >(BigFloat a, BigFloat b) => Compare(a, b) == 1;

    public static bool operator <=(BigFloat a, BigFloat b)
    {
        int c = Compare(a, b);
        return c == -1 || c == 0;
    }

    public static bool operator >=(BigFloat a, BigFloat b)
    {
        int c = Compare(a, b);
        return c == 1 || c == 0;
    }

    /// <summary>-1, 0, 1, or 2 if unordered (NaN)</summary>
    private static int Compare(in BigFloat a, in BigFloat b)
    {
        int ka = a.Kind, kb = b.Kind;
        if (ka == KindNaN || kb == KindNaN)
            return 2;
        int sa = ka == KindZero ? 0 : a.Neg ? -1 : 1;
        int sb = kb == KindZero ? 0 : b.Neg ? -1 : 1;
        if (sa != sb)
            return sa < sb ? -1 : 1;
        if (sa == 0)
            return 0;
        int mag;
        if (ka == KindInf || kb == KindInf)
            mag = ka == kb ? 0 : ka == KindInf ? 1 : -1;
        else
            mag = CompareMagnitude(a, b);
        return sa > 0 ? mag : -mag;
    }

    public static implicit operator BigFloat(double d) => new(d);

    public static implicit operator BigFloat(int i) => FromLong(i, DefaultBits);

    public static implicit operator BigFloat(long i) => FromLong(i, DefaultBits);

    public static explicit operator BigFloat(Rational q) => FromRational(q, DefaultBits);

    public static explicit operator double(BigFloat x) => x.ToDouble();

    public static explicit operator Rational(BigFloat x) => x.ToRational();

    // ------------------------------------------------------------------------------------------
    // object members, formatting
    // ------------------------------------------------------------------------------------------

    public bool Equals(BigFloat other) => Compare(this, other) == 0 || (IsNaN(this) && IsNaN(other));

    public override bool Equals([NotNullWhen(true)] object? obj) => obj is BigFloat b && Equals(b);

    public override int GetHashCode()
    {
        if (Kind != KindNormal)
            return Kind == KindZero ? 0 : HashCode.Combine(Kind, Neg);
        return HashCode.Combine(_exp, Neg, Limbs[^1]);
    }

    public int CompareTo(BigFloat other)
    {
        int c = Compare(this, other);
        if (c != 2)
            return c;
        return IsNaN(this) ? (IsNaN(other) ? 0 : -1) : 1;
    }

    public int CompareTo(object? obj)
    {
        if (obj is null)
            return 1;
        if (obj is BigFloat b)
            return CompareTo(b);
        throw new ArgumentException("Object must be of type BigFloat", nameof(obj));
    }

    /// <summary>correctly rounded decimal digits (ties to even) of |x|: <paramref name="sig"/> significant digits and
    /// the decimal exponent of the first digit (x ~ d.ddd * 10^exp10); x must be finite and nonzero</summary>
    public static string DecimalDigits(BigFloat x, int sig, out int exp10)
    {
        Debug.Assert(x.Kind == KindNormal && sig >= 1);
        ReadOnlySpan<ulong> m = x.Limbs;
        BigInteger M = ReadLimbs(m);
        long E = (long)x._exp - 64L * m.Length;
        int tz = (int)BigInteger.TrailingZeroCount(M);
        M >>= tz;
        E += tz;

        // estimate of floor(log10 |x|): |x| in [2^(exp-1), 2^exp)
        int est = (int)Math.Floor((x._exp - 1) * 0.30102999566398119521);
        BigInteger pow10sig = BigInteger.Pow(10, sig);
        BigInteger pow10sigm1 = BigInteger.Pow(10, sig - 1);
        for (int attempt = 0; attempt < 4; attempt++)
        {
            int s = sig - 1 - est; // scale by 10^s
            BigInteger num = M, den = BigInteger.One;
            if (E >= 0)
                num <<= (int)E;
            else
                den <<= (int)(-E);
            if (s >= 0)
                num *= BigInteger.Pow(10, s);
            else
                den *= BigInteger.Pow(10, -s);
            BigInteger q = BigInteger.DivRem(num, den, out BigInteger r);
            if (q >= pow10sig)
            {
                est++;
                continue;
            }

            if (q < pow10sigm1)
            {
                est--;
                continue;
            }

            int c = (r << 1).CompareTo(den);
            if (c > 0 || (c == 0 && !q.IsEven))
                q += 1;
            if (q == pow10sig)
            {
                q /= 10;
                est++;
            }

            exp10 = est;
            return q.ToString(CultureInfo.InvariantCulture);
        }

        throw new InvalidOperationException("decimal conversion did not converge");
    }

    /// <summary>scientific notation with <paramref name="digitsAfterPoint"/> digits after the decimal point, like
    /// printf("%.*e") (two digit exponent at least)</summary>
    public string ToScientific(int digitsAfterPoint)
    {
        var sb = new StringBuilder();
        if (Kind == KindNaN)
            return "nan";
        if (Neg)
            sb.Append('-');
        if (Kind == KindInf)
            return sb.Append("inf").ToString();
        int exp10 = 0;
        string ds;
        if (Kind == KindZero)
            ds = new string('0', digitsAfterPoint + 1);
        else
            ds = DecimalDigits(this, digitsAfterPoint + 1, out exp10);
        sb.Append(ds[0]);
        if (digitsAfterPoint > 0)
            sb.Append('.').Append(ds, 1, digitsAfterPoint);
        sb.Append('e').Append(exp10 < 0 ? '-' : '+');
        int ae = Math.Abs(exp10);
        if (ae < 10)
            sb.Append('0');
        sb.Append(ae.ToString(CultureInfo.InvariantCulture));
        return sb.ToString();
    }

    /// <summary>output as boost's operator&lt;&lt; for mpfr numbers (mpfr_float_backend::str and
    /// detail::format_float_string): <paramref name="digits"/> is the stream precision</summary>
    public string BoostStr(int digits, bool scientific, bool isFixed, bool showpoint, bool showpos)
    {
        if (Kind == KindInf)
            return Neg ? "-inf" : showpos ? "+inf" : "inf";
        if (Kind == KindNaN)
            return "nan";

        int orgDigits = digits;
        if (scientific && digits != 0)
            digits++;

        string str;
        long e;
        bool isZero = Kind == KindZero;
        if (isZero)
        {
            e = 0;
            str = Neg ? "-0" : "0";
        }
        else if (isFixed)
        {
            // number of digits: requested digits after the point plus the integer digits
            DecimalDigits(this, digits == 0 ? MpfrGetStrDigits() : digits, out int e0);
            int total = digits + e0 + 1;
            if (total == 0)
            {
                // all digits, then possibly round up to "1" (boost's special case)
                string all = DecimalDigits(this, Math.Max(1, MpfrGetStrDigits()), out int ea);
                e = ea;
                bool roundUp = all[0] > '5' || (all[0] == '5' && all.AsSpan(1).IndexOfAnyExcept('0') >= 0);
                if (roundUp)
                {
                    e++;
                    str = "1";
                }
                else
                {
                    str = "0";
                }
            }
            else if (total > 0)
            {
                string ds = DecimalDigits(this, total, out int e1);
                if (e0 > e1)
                {
                    total -= e0 - e1;
                    ds = DecimalDigits(this, total, out e1);
                }

                e = e1;
                str = ds;
            }
            else
            {
                DecimalDigits(this, 1, out int e2);
                e = e2;
                str = "0";
            }

            if (Neg)
                str = "-" + str;
            digits = total;
        }
        else
        {
            int n = digits == 0 ? MpfrGetStrDigits() : digits;
            str = DecimalDigits(this, n, out int e3);
            e = e3;
            if (Neg)
                str = "-" + str;
        }

        return FormatFloatString(str, e, orgDigits, scientific, isFixed, showpoint, showpos, isZero);
    }

    /// <summary>number of digits mpfr_get_str chooses for n = 0 (mpfr_get_str_ndigits: 1 + ceil(prec * log10(2)))</summary>
    private int MpfrGetStrDigits() => 1 + (int)Math.Ceiling(_prec * 0.30102999566398119521);

    /// <summary>boost::multiprecision::detail::format_float_string</summary>
    private static string FormatFloatString(string str, long myExp, long digits, bool scientific, bool isFixed, bool showpoint, bool showpos, bool iszero)
    {
        var s = new StringBuilder(str);
        bool neg = s.Length > 0 && s[0] == '-';
        if (neg)
            s.Remove(0, 1);

        if (digits == 0 && !isFixed)
            digits = Math.Max(s.Length, 16);

        bool allZero = true;
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] != '0')
            {
                allZero = false;
                break;
            }
        }

        if (iszero || s.Length == 0 || allZero)
        {
            s.Clear().Append('0');
            if (scientific || isFixed)
            {
                if (showpoint || digits > 0)
                {
                    s.Append('.');
                    if (digits > 0)
                        s.Append('0', (int)digits);
                }

                if (scientific)
                    s.Append("e+00");
            }
            else if (showpoint)
            {
                s.Append('.');
                if (digits > 1)
                    s.Append('0', (int)(digits - 1));
            }

            if (neg)
                s.Insert(0, '-');
            else if (showpos)
                s.Insert(0, '+');
            return s.ToString();
        }

        if (!isFixed && !scientific && !showpoint)
        {
            int end = s.Length;
            while (end > 0 && s[end - 1] == '0')
                end--;
            s.Length = end;
            if (s.Length == 0)
                s.Append('0');
        }
        else if (!isFixed || myExp >= 0)
        {
            long chars = digits - s.Length;
            if (scientific)
                chars++;
            if (chars > 0)
                s.Append('0', (int)chars);
        }

        if (isFixed || (!scientific && myExp >= -4 && myExp < digits))
        {
            if (1 + myExp > s.Length)
            {
                s.Append('0', (int)(1 + myExp - s.Length));
                if (showpoint || (isFixed && digits > 0))
                    s.Append('.');
            }
            else if (myExp + 1 < s.Length)
            {
                if (myExp < 0)
                {
                    s.Insert(0, "0", (int)(-1 - myExp));
                    s.Insert(0, "0.");
                }
                else
                {
                    s.Insert((int)(myExp + 1), '.');
                }
            }
            else if (showpoint || (isFixed && digits > 0))
            {
                s.Append('.');
            }

            if (isFixed)
            {
                string cur = s.ToString();
                int pos = cur.IndexOf('.');
                if (pos >= 0)
                {
                    long l = digits - (cur.Length - (pos + 1));
                    if (l > 0)
                        s.Append('0', (int)l);
                }
            }
        }
        else
        {
            if (showpoint || s.Length > 1)
                s.Insert(1, '.');
            s.Append('e');
            string e = Math.Abs(myExp).ToString(CultureInfo.InvariantCulture);
            if (e.Length < 2)
                e = new string('0', 2 - e.Length) + e;
            s.Append(myExp < 0 ? '-' : '+').Append(e);
        }

        if (neg)
            s.Insert(0, '-');
        else if (showpos)
            s.Insert(0, '+');
        return s.ToString();
    }

    /// <summary>decimal representation with enough digits to identify the value (17 significant digits for display)</summary>
    public override string ToString() => ToString("G17", CultureInfo.InvariantCulture);

    public string ToString(string? format, IFormatProvider? formatProvider)
    {
        if (Kind == KindNaN)
            return "nan";
        if (Kind == KindInf)
            return Neg ? "-inf" : "inf";
        int sig = 17;
        if (!string.IsNullOrEmpty(format) && (format[0] == 'G' || format[0] == 'g') && format.Length > 1)
            sig = int.Parse(format.AsSpan(1), CultureInfo.InvariantCulture);
        if (!string.IsNullOrEmpty(format) && (format[0] == 'E' || format[0] == 'e'))
        {
            int d = format.Length > 1 ? int.Parse(format.AsSpan(1), CultureInfo.InvariantCulture) : 6;
            return ToScientific(d);
        }

        if (Kind == KindZero)
            return Neg ? "-0" : "0";
        string ds = DecimalDigits(this, sig, out int e10).TrimEnd('0');
        if (ds.Length == 0)
            ds = "0";
        var sb = new StringBuilder();
        if (Neg)
            sb.Append('-');
        if (e10 < -5 || e10 >= sig)
        {
            sb.Append(ds[0]);
            if (ds.Length > 1)
                sb.Append('.').Append(ds, 1, ds.Length - 1);
            sb.Append('e').Append(e10 < 0 ? '-' : '+').Append(Math.Abs(e10).ToString("00", CultureInfo.InvariantCulture));
        }
        else if (e10 < 0)
        {
            sb.Append("0.").Append('0', -e10 - 1).Append(ds);
        }
        else if (ds.Length <= e10 + 1)
        {
            sb.Append(ds).Append('0', e10 + 1 - ds.Length);
        }
        else
        {
            sb.Append(ds, 0, e10 + 1).Append('.').Append(ds, e10 + 1, ds.Length - e10 - 1);
        }

        return sb.ToString();
    }

    public bool TryFormat(Span<char> destination, out int charsWritten, ReadOnlySpan<char> format, IFormatProvider? provider)
    {
        string s = ToString(format.Length == 0 ? null : format.ToString(), provider);
        if (s.Length > destination.Length)
        {
            charsWritten = 0;
            return false;
        }

        s.AsSpan().CopyTo(destination);
        charsWritten = s.Length;
        return true;
    }

    // ------------------------------------------------------------------------------------------
    // INumberBase implementation
    // ------------------------------------------------------------------------------------------

    /// <summary>zero without precision (combined with the default precision in every operation)</summary>
    public static BigFloat Zero => default;

    /// <summary>one at the default precision</summary>
    public static BigFloat One => FromLong(1, DefaultBits);

    public static BigFloat NegativeOne => FromLong(-1, DefaultBits);

    public static int Radix => 2;

    public static BigFloat AdditiveIdentity => Zero;

    public static BigFloat MultiplicativeIdentity => One;

    /// <summary>|value| at precision max(default, precision of value)</summary>
    public static BigFloat Abs(BigFloat value)
    {
        int p = ResultPrec(value._prec, 0);
        return value.Kind == KindNaN ? MakeNaN(p) : new BigFloat(value, false, p);
    }

    public static bool IsCanonical(BigFloat value) => true;

    public static bool IsComplexNumber(BigFloat value) => false;

    public static bool IsEvenInteger(BigFloat value) => IsInteger(value) && value.ToRational().Numerator.IsEven;

    public static bool IsFinite(BigFloat value) => value.Kind <= KindNormal;

    public static bool IsImaginaryNumber(BigFloat value) => false;

    public static bool IsInfinity(BigFloat value) => value.Kind == KindInf;

    public static bool IsInteger(BigFloat value) => value.Kind == KindZero || (value.Kind == KindNormal && Rational.IsInteger(value.ToRational()));

    public static bool IsNaN(BigFloat value) => value.Kind == KindNaN;

    public static bool IsNegative(BigFloat value) => value.Neg && value.Kind != KindNaN;

    public static bool IsNegativeInfinity(BigFloat value) => value.Kind == KindInf && value.Neg;

    public static bool IsNormal(BigFloat value) => value.Kind == KindNormal;

    public static bool IsOddInteger(BigFloat value) => IsInteger(value) && !value.ToRational().Numerator.IsEven;

    public static bool IsPositive(BigFloat value) => !value.Neg && value.Kind != KindNaN;

    public static bool IsPositiveInfinity(BigFloat value) => value.Kind == KindInf && !value.Neg;

    public static bool IsRealNumber(BigFloat value) => value.Kind != KindNaN;

    public static bool IsSubnormal(BigFloat value) => false;

    public static bool IsZero(BigFloat value) => value.Kind == KindZero;

    public static BigFloat MaxMagnitude(BigFloat x, BigFloat y) => Abs(x) >= Abs(y) ? x : y;

    public static BigFloat MaxMagnitudeNumber(BigFloat x, BigFloat y) => IsNaN(x) ? y : IsNaN(y) ? x : MaxMagnitude(x, y);

    public static BigFloat MinMagnitude(BigFloat x, BigFloat y) => Abs(x) <= Abs(y) ? x : y;

    public static BigFloat MinMagnitudeNumber(BigFloat x, BigFloat y) => IsNaN(x) ? y : IsNaN(y) ? x : MinMagnitude(x, y);

    public static BigFloat Parse(string s, IFormatProvider? provider) => Parse(s.AsSpan(), NumberStyles.Float, provider);

    public static BigFloat Parse(ReadOnlySpan<char> s, IFormatProvider? provider) => Parse(s, NumberStyles.Float, provider);

    public static BigFloat Parse(string s, NumberStyles style, IFormatProvider? provider) => Parse(s.AsSpan(), style, provider);

    public static BigFloat Parse(ReadOnlySpan<char> s, NumberStyles style, IFormatProvider? provider)
    {
        if (!TryParse(s, style, provider, out BigFloat r))
            throw new FormatException("invalid number: " + s.ToString());
        return r;
    }

    public static bool TryParse([NotNullWhen(true)] string? s, IFormatProvider? provider, out BigFloat result)
        => TryParse(s.AsSpan(), NumberStyles.Float, provider, out result);

    public static bool TryParse(ReadOnlySpan<char> s, IFormatProvider? provider, out BigFloat result)
        => TryParse(s, NumberStyles.Float, provider, out result);

    public static bool TryParse([NotNullWhen(true)] string? s, NumberStyles style, IFormatProvider? provider, out BigFloat result)
        => TryParse(s.AsSpan(), style, provider, out result);

    /// <summary>parses a decimal number exactly and rounds it correctly to the default precision</summary>
    public static bool TryParse(ReadOnlySpan<char> s, NumberStyles style, IFormatProvider? provider, out BigFloat result)
    {
        s = s.Trim();
        string t = s.ToString().ToLowerInvariant();
        if (t is "inf" or "+inf" or "infinity" or "+infinity")
        {
            result = MakeInf(false, DefaultBits);
            return true;
        }

        if (t is "-inf" or "-infinity")
        {
            result = MakeInf(true, DefaultBits);
            return true;
        }

        if (t is "nan" or "+nan" or "-nan")
        {
            result = MakeNaN(DefaultBits);
            return true;
        }

        try
        {
            result = FromRational(Rational.FromString(t), DefaultBits);
            return true;
        }
        catch (Exception e) when (e is FormatException or OverflowException or ArgumentException)
        {
            result = default;
            return false;
        }
    }

    public static bool TryConvertFromChecked<TOther>(TOther value, out BigFloat result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    public static bool TryConvertFromSaturating<TOther>(TOther value, out BigFloat result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    public static bool TryConvertFromTruncating<TOther>(TOther value, out BigFloat result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static bool TryConvertFrom<TOther>(TOther value, out BigFloat result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(double))
        {
            result = FromDouble(Unsafe.As<TOther, double>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(int))
        {
            result = FromLong(Unsafe.As<TOther, int>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(long))
        {
            result = FromLong(Unsafe.As<TOther, long>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(BigFloat))
        {
            result = Unsafe.As<TOther, BigFloat>(ref value);
            return true;
        }

        return TryConvertFromSlow(value, out result);
    }

    private static bool TryConvertFromSlow<TOther>(TOther value, out BigFloat result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(Rational))
        {
            result = FromRational(Unsafe.As<TOther, Rational>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(float))
        {
            result = FromDouble(Unsafe.As<TOther, float>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(uint))
        {
            result = FromLong(Unsafe.As<TOther, uint>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(ulong))
        {
            result = FromULong(Unsafe.As<TOther, ulong>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(short))
        {
            result = FromLong(Unsafe.As<TOther, short>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(byte))
        {
            result = FromLong(Unsafe.As<TOther, byte>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(BigInteger))
        {
            result = FromBigInteger(Unsafe.As<TOther, BigInteger>(ref value), DefaultBits);
            return true;
        }

        if (typeof(TOther) == typeof(decimal))
        {
            result = FromRational(Rational.FromString(Unsafe.As<TOther, decimal>(ref value).ToString(CultureInfo.InvariantCulture)), DefaultBits);
            return true;
        }

        result = default;
        return false;
    }

    public static bool TryConvertToChecked<TOther>(BigFloat value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    public static bool TryConvertToSaturating<TOther>(BigFloat value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    public static bool TryConvertToTruncating<TOther>(BigFloat value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static bool TryConvertTo<TOther>(BigFloat value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(double))
        {
            double d = value.ToDouble();
            result = Unsafe.As<double, TOther>(ref d);
            return true;
        }

        if (typeof(TOther) == typeof(BigFloat))
        {
            result = Unsafe.As<BigFloat, TOther>(ref value);
            return true;
        }

        return TryConvertToSlow(value, out result);
    }

    private static bool TryConvertToSlow<TOther>(BigFloat value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(Rational))
        {
            Rational q = value.ToRational();
            result = Unsafe.As<Rational, TOther>(ref q);
            return true;
        }

        if (typeof(TOther) == typeof(float))
        {
            float f = (float)value.ToDouble();
            result = Unsafe.As<float, TOther>(ref f);
            return true;
        }

        if (value.Kind is KindNaN or KindInf)
        {
            result = default;
            return false;
        }

        Rational vq = value.ToRational();
        BigInteger trunc = BigInteger.Divide(vq.Numerator, vq.Denominator);
        if (typeof(TOther) == typeof(BigInteger))
        {
            result = Unsafe.As<BigInteger, TOther>(ref trunc);
            return true;
        }

        if (typeof(TOther) == typeof(int))
        {
            int i = (int)BigInteger.Clamp(trunc, int.MinValue, int.MaxValue);
            result = Unsafe.As<int, TOther>(ref i);
            return true;
        }

        if (typeof(TOther) == typeof(long))
        {
            long l = (long)BigInteger.Clamp(trunc, long.MinValue, long.MaxValue);
            result = Unsafe.As<long, TOther>(ref l);
            return true;
        }

        if (typeof(TOther) == typeof(decimal))
        {
            decimal m = (decimal)value.ToDouble();
            result = Unsafe.As<decimal, TOther>(ref m);
            return true;
        }

        result = default;
        return false;
    }
}
