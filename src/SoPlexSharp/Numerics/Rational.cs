// Port of rational.h (SoPlex 9.0.0): Rational number type. C++ SoPlex uses boost::multiprecision over GMP's
// mpq_t; this is an exact arbitrary precision rational over System.Numerics.BigInteger.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Exact rational number num/den in canonical form (den &gt; 0, gcd(num, den) = 1).
/// <c>default(Rational)</c> is zero.
/// </summary>
public readonly struct Rational :
    INumber<Rational>,
    ISignedNumber<Rational>,
    IComparable<Rational>,
    IEquatable<Rational>
{
    private readonly BigInteger _num;
    private readonly BigInteger _den; // zero only for default(Rational) == 0/1

    private Rational(BigInteger num, BigInteger den, bool canonical)
    {
        Debug.Assert(canonical);
        _num = num;
        _den = den;
    }

    /// <summary>fraction that is known to be in canonical form (den &gt; 0, gcd(num, den) = 1)</summary>
    internal static Rational FromCanonical(BigInteger num, BigInteger den) => num.IsZero ? default : new Rational(num, den, true);

    /// <summary>constructor from Integer fraction pair (canonicalizes).</summary>
    public Rational(BigInteger num, BigInteger den)
    {
        if (den.IsZero)
            throw new DivideByZeroException("Rational with zero denominator");
        if (den.Sign < 0)
        {
            num = -num;
            den = -den;
        }
        if (num.IsZero)
        {
            _num = BigInteger.Zero;
            _den = BigInteger.One;
            return;
        }
        if (den.IsPowerOfTwo)
        {
            int e = (int)den.GetBitLength() - 1;
            int z = Math.Min(e, (int)BigInteger.TrailingZeroCount(num));
            if (z > 0)
            {
                num >>= z;
                den >>= z;
            }
        }
        else
        {
            BigInteger g = BigInteger.GreatestCommonDivisor(num, den);
            if (!g.IsOne)
            {
                num /= g;
                den /= g;
            }
        }
        _num = num;
        _den = den;
    }

    /// <summary>constructor from integer.</summary>
    public Rational(BigInteger value)
    {
        _num = value;
        _den = BigInteger.One;
    }

    /// <summary>constructor from long.</summary>
    public Rational(long value)
    {
        _num = value;
        _den = BigInteger.One;
    }

    /// <summary>exact constructor from double (like mpq_set_d).</summary>
    public Rational(double d)
    {
        if (double.IsNaN(d) || double.IsInfinity(d))
            throw new OverflowException("cannot convert non-finite double to Rational");
        if (d == 0.0)
        {
            _num = BigInteger.Zero;
            _den = BigInteger.One;
            return;
        }
        long bits = BitConverter.DoubleToInt64Bits(d);
        bool neg = bits < 0;
        int exp = (int)((bits >> 52) & 0x7FF);
        long mant = bits & 0xFFFFFFFFFFFFFL;
        if (exp == 0)
            exp = 1;
        else
            mant |= 1L << 52;
        exp -= 1075;
        // remove trailing zero bits of the mantissa
        int tz = BitOperations.TrailingZeroCount(mant);
        mant >>= tz;
        exp += tz;
        BigInteger n = neg ? -new BigInteger(mant) : new BigInteger(mant);
        if (exp >= 0)
        {
            _num = n << exp;
            _den = BigInteger.One;
        }
        else
        {
            _num = n;
            _den = BigInteger.One << -exp;
        }
    }

    /// <summary>numerator</summary>
    public BigInteger Numerator => _num;

    /// <summary>denominator (always positive)</summary>
    public BigInteger Denominator
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _den.IsZero ? BigInteger.One : _den;
    }

    private bool IsIntegral => _den.IsZero || _den.IsOne;

    public static Rational Zero => default;
    public static Rational One { get; } = new(BigInteger.One, BigInteger.One, true);
    public static Rational NegativeOne { get; } = new(BigInteger.MinusOne, BigInteger.One, true);
    public static int Radix => 10;
    public static Rational AdditiveIdentity => default;
    public static Rational MultiplicativeIdentity => One;

    /// <summary>Sign of the number (-1, 0, 1).</summary>
    public int Sign => _num.Sign;

    // ------------------------------------------------------------------------------------------
    // Arithmetic (algorithms as in GMP's mpq_add/mpq_mul to keep numbers small)
    //
    // Dyadic fast paths: when both denominators are powers of two (the common case in iterative refinement, where
    // the LP data and all corrections are exact doubles times powers of two), the gcd computations reduce to counting
    // trailing zero bits and the divisions to shifts. GMP gets this cheaply from mpz_gcd removing common factors of
    // two first; BigInteger.GreatestCommonDivisor runs the full Lehmer algorithm. The canonical form of a rational is
    // unique, so the results are identical to the general path.
    // ------------------------------------------------------------------------------------------

    /// <summary>k if the (positive) denominator d is 2^k (including 1 = 2^0), otherwise -1.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static int Log2OfPowerOfTwo(in BigInteger d) => d.IsPowerOfTwo ? (int)d.GetBitLength() - 1 : -1;

    /// <summary>num / 2^e in canonical form (num != 0, e &gt;= 0).</summary>
    private static Rational FromDyadic(BigInteger num, int e)
    {
        Debug.Assert(!num.IsZero && e >= 0);
        if (e == 0)
            return new Rational(num, BigInteger.One, true);
        int z = Math.Min(e, (int)BigInteger.TrailingZeroCount(num));
        if (z > 0)
        {
            num >>= z;
            e -= z;
        }
        return new Rational(num, e == 0 ? BigInteger.One : BigInteger.One << e, true);
    }

    public static Rational operator +(Rational a, Rational b)
    {
        if (a._num.IsZero)
            return b;
        if (b._num.IsZero)
            return a;
        BigInteger ad = a.Denominator, bd = b.Denominator;
        if (ad.IsOne && bd.IsOne)
            return new Rational(a._num + b._num, BigInteger.One, true);

        int p = Log2OfPowerOfTwo(ad);
        if (p >= 0)
        {
            int q = Log2OfPowerOfTwo(bd);
            if (q >= 0)
            {
                BigInteger num = p >= q ? a._num + (b._num << (p - q)) : (a._num << (q - p)) + b._num;
                return num.IsZero ? default : FromDyadic(num, Math.Max(p, q));
            }
        }

        BigInteger g = BigInteger.GreatestCommonDivisor(ad, bd);
        if (g.IsOne)
        {
            BigInteger num = a._num * bd + b._num * ad;
            if (num.IsZero)
                return default;
            return new Rational(num, ad * bd, true);
        }
        else
        {
            BigInteger adg = ad / g;
            BigInteger t = a._num * (bd / g) + b._num * adg;
            if (t.IsZero)
                return default;
            BigInteger g2 = BigInteger.GreatestCommonDivisor(t, g);
            if (g2.IsOne)
                return new Rational(t, adg * bd, true);
            return new Rational(t / g2, adg * (bd / g2), true);
        }
    }

    public static Rational operator -(Rational a, Rational b) => a + (-b);

    public static Rational operator *(Rational a, Rational b)
    {
        if (a._num.IsZero || b._num.IsZero)
            return default;
        BigInteger ad = a.Denominator, bd = b.Denominator;
        if (ad.IsOne && bd.IsOne)
            return new Rational(a._num * b._num, BigInteger.One, true);

        int p = Log2OfPowerOfTwo(ad);
        if (p >= 0)
        {
            int q = Log2OfPowerOfTwo(bd);
            if (q >= 0)
                return FromDyadic(a._num * b._num, p + q);
        }

        BigInteger g1 = bd.IsOne ? BigInteger.One : BigInteger.GreatestCommonDivisor(a._num, bd);
        BigInteger g2 = ad.IsOne ? BigInteger.One : BigInteger.GreatestCommonDivisor(b._num, ad);
        BigInteger an = g1.IsOne ? a._num : a._num / g1;
        BigInteger bdd = g1.IsOne ? bd : bd / g1;
        BigInteger bn = g2.IsOne ? b._num : b._num / g2;
        BigInteger add = g2.IsOne ? ad : ad / g2;
        return new Rational(an * bn, add * bdd, true);
    }

    public static Rational operator /(Rational a, Rational b)
    {
        if (b._num.IsZero)
            throw new DivideByZeroException();
        if (a._num.IsZero)
            return default;
        // a / b = a * (bden / bnum)
        BigInteger bnum = b._num, bden = b.Denominator;
        if (bnum.Sign < 0)
        {
            bnum = -bnum;
            bden = -bden;
        }
        return a * new Rational(bden, bnum, true);
    }

    public static Rational operator %(Rational a, Rational b)
    {
        // a - trunc(a/b) * b
        Rational q = a / b;
        BigInteger t = BigInteger.Divide(q._num, q.Denominator);
        return a - new Rational(t) * b;
    }

    public static Rational operator -(Rational a) => new(-a._num, a.Denominator, true);
    public static Rational operator +(Rational a) => a;
    public static Rational operator ++(Rational a) => a + One;
    public static Rational operator --(Rational a) => a - One;

    // mixed operations with double (as in boost: exact conversion of the double)
    public static Rational operator +(Rational a, double b) => a + new Rational(b);
    public static Rational operator -(Rational a, double b) => a - new Rational(b);
    public static Rational operator *(Rational a, double b) => a * new Rational(b);
    public static Rational operator /(Rational a, double b) => a / new Rational(b);
    public static Rational operator +(double a, Rational b) => new Rational(a) + b;
    public static Rational operator -(double a, Rational b) => new Rational(a) - b;
    public static Rational operator *(double a, Rational b) => new Rational(a) * b;
    public static Rational operator /(double a, Rational b) => new Rational(a) / b;

    // ------------------------------------------------------------------------------------------
    // Comparison
    // ------------------------------------------------------------------------------------------

    public int CompareTo(Rational other)
    {
        int sa = _num.Sign, sb = other._num.Sign;
        if (sa != sb)
            return sa.CompareTo(sb);
        if (sa == 0)
            return 0;
        BigInteger ad = Denominator, bd = other.Denominator;
        if (ad == bd)
            return _num.CompareTo(other._num);
        int p = Log2OfPowerOfTwo(ad);
        if (p >= 0)
        {
            int q = Log2OfPowerOfTwo(bd);
            if (q >= 0)
                return p > q ? _num.CompareTo(other._num << (p - q)) : (_num << (q - p)).CompareTo(other._num);
        }
        return (_num * bd).CompareTo(other._num * ad);
    }

    public int CompareTo(object? obj) => obj switch
    {
        null => 1,
        Rational r => CompareTo(r),
        _ => throw new ArgumentException("Object must be of type Rational", nameof(obj)),
    };

    /// <summary>exact comparison with a double.</summary>
    public int CompareTo(double d)
    {
        if (double.IsPositiveInfinity(d))
            return -1;
        if (double.IsNegativeInfinity(d))
            return 1;
        if (double.IsNaN(d))
            return 1;
        return CompareTo(new Rational(d));
    }

    public bool Equals(Rational other) => _num == other._num && (_num.IsZero || Denominator == other.Denominator);
    public override bool Equals([NotNullWhen(true)] object? obj) => obj is Rational r && Equals(r);
    public override int GetHashCode() => _num.IsZero ? 0 : HashCode.Combine(_num, Denominator);

    public static bool operator ==(Rational a, Rational b) => a.Equals(b);
    public static bool operator !=(Rational a, Rational b) => !a.Equals(b);
    public static bool operator <(Rational a, Rational b) => a.CompareTo(b) < 0;
    public static bool operator >(Rational a, Rational b) => a.CompareTo(b) > 0;
    public static bool operator <=(Rational a, Rational b) => a.CompareTo(b) <= 0;
    public static bool operator >=(Rational a, Rational b) => a.CompareTo(b) >= 0;

    public static bool operator ==(Rational a, double b) => a.CompareTo(b) == 0;
    public static bool operator !=(Rational a, double b) => a.CompareTo(b) != 0;
    public static bool operator <(Rational a, double b) => a.CompareTo(b) < 0;
    public static bool operator >(Rational a, double b) => a.CompareTo(b) > 0;
    public static bool operator <=(Rational a, double b) => a.CompareTo(b) <= 0;
    public static bool operator >=(Rational a, double b) => a.CompareTo(b) >= 0;
    public static bool operator ==(double a, Rational b) => b.CompareTo(a) == 0;
    public static bool operator !=(double a, Rational b) => b.CompareTo(a) != 0;
    public static bool operator <(double a, Rational b) => b.CompareTo(a) > 0;
    public static bool operator >(double a, Rational b) => b.CompareTo(a) < 0;
    public static bool operator <=(double a, Rational b) => b.CompareTo(a) >= 0;
    public static bool operator >=(double a, Rational b) => b.CompareTo(a) <= 0;

    // ------------------------------------------------------------------------------------------
    // Conversions
    // ------------------------------------------------------------------------------------------

    public static implicit operator Rational(int value) => new(value);
    public static implicit operator Rational(long value) => new(value);
    public static implicit operator Rational(BigInteger value) => new(value);
    public static implicit operator Rational(double value) => new(value);

    /// <summary>correctly rounded (round to nearest, ties to even) conversion to double.</summary>
    public static explicit operator double(Rational r) => r.ToDouble();

    public static explicit operator float(Rational r) => (float)r.ToDouble();

    /// <summary>correctly rounded (round to nearest even) conversion to double, as boost::multiprecision.</summary>
    public double ToDouble()
    {
        if (_num.IsZero)
            return 0.0;
        BigInteger den = Denominator;
        bool neg = _num.Sign < 0;
        BigInteger n = BigInteger.Abs(_num);

        const long Limit = 1L << 53;
        if (n < Limit && den < Limit)
        {
            double q = (double)(long)n / (double)(long)den; // exact operands -> correctly rounded quotient
            return neg ? -q : q;
        }

        long bn = (long)n.GetBitLength();
        long bd = (long)den.GetBitLength();
        long e = bn - bd; // n/d in [2^(e-1), 2^(e+1))
        long s = 55 - e;  // scale so that the quotient has 55..56 bits
        BigInteger num2 = n, den2 = den;
        if (s > 0)
            num2 <<= (int)s;
        else if (s < 0)
            den2 <<= (int)(-s);
        BigInteger q2 = BigInteger.DivRem(num2, den2, out BigInteger rem);
        bool sticky = !rem.IsZero;
        int qbits = (int)q2.GetBitLength();
        long msbExp = qbits - 1 - s; // value in [2^msbExp, 2^(msbExp+1))
        if (msbExp > 1024)
            return neg ? double.NegativeInfinity : double.PositiveInfinity;
        int keep = 53;
        if (msbExp < -1022)
            keep = (int)(53 - (-1022 - msbExp));
        if (keep < 0)
            return neg ? -0.0 : 0.0;
        int drop = qbits - keep;
        BigInteger mant = q2 >> drop;
        BigInteger lowMask = (BigInteger.One << drop) - 1;
        BigInteger low = q2 & lowMask;
        BigInteger half = drop > 0 ? BigInteger.One << (drop - 1) : BigInteger.Zero;
        bool roundUp = false;
        if (drop > 0)
        {
            int c = low.CompareTo(half);
            if (c > 0 || (c == 0 && (sticky || !mant.IsEven)))
                roundUp = true;
        }
        if (roundUp)
            mant += 1;
        double result = Math.ScaleB((double)(long)mant, (int)(drop - s));
        return neg ? -result : result;
    }

    // ------------------------------------------------------------------------------------------
    // SoPlex helper functions (rational.h)
    // ------------------------------------------------------------------------------------------

    /// <summary>checks if d is exactly equal to the Rational and if not, if it is one of the two adjacent doubles</summary>
    public static bool IsAdjacentTo(Rational r, double d)
    {
        double x = (double)r;
        double a;
        double b;
        Rational tmp = x;

        // the rational value is representable in double precision
        if (tmp == r)
            return true;
        // the rounded value is smaller than the rational value
        else if (tmp < r)
        {
            a = x;
            b = Spx.NextAfter(a, 1e100);
        }
        // the rounded value is larger than the rational value
        else
        {
            b = x;
            a = Spx.NextAfter(b, -1e100);
        }

        return a == d || b == d;
    }

    /// <summary>returns 1/r</summary>
    public static Rational Invert(Rational r) => new(r.Denominator, r._num);

    /// <summary>round up to next power of two</summary>
    public static Rational PowRound(Rational r)
    {
        BigInteger roundval = BigInteger.Divide(r._num, r.Denominator);
        long binlog = roundval.IsZero ? 1 : Msb(roundval) + 1;
        return new Rational(BigInteger.Pow(2, (int)binlog));
    }

    /// <summary>most significant bit position of |x| (x != 0), as boost msb()</summary>
    public static long Msb(BigInteger x) => (long)BigInteger.Abs(x).GetBitLength() - 1;

    /// <summary>returns the order of magnitude of the given rational</summary>
    public static int OrderOfMagnitude(Rational r)
    {
        if (r._num.IsZero)
            return 0;
        // (double) of a huge integer is infinity: the C++ casts then yield INT_MIN (x86 cvttsd2si) and the difference
        // wraps around, which is reproduced here
        double ln = Math.Log10((double)r._num);
        double ld = Math.Log10((double)r.Denominator);
        if (Spx.CvtInt(ln) == ld)
            return 0;
        return unchecked(Spx.CvtInt(ln) - Spx.CvtInt(ld));
    }

    /// <summary>Size in specified base (bit size for base 2), as mpz_sizeinbase on numerator and denominator.</summary>
    public static int SizeInBase(Rational r, int @base = 2)
    {
        if (r._num.IsZero)
            return 3;
        return (int)(MpzSizeInBase(r.Denominator, @base) + MpzSizeInBase(r._num, @base));
    }

    /// <summary>mpz_sizeinbase: exact for powers of two, may be one too big otherwise (as GMP).</summary>
    public static long MpzSizeInBase(BigInteger x, int @base)
    {
        if (x.IsZero)
            return 1;
        long bits = (long)BigInteger.Abs(x).GetBitLength();
        if ((@base & (@base - 1)) == 0)
        {
            int lb = BitOperations.Log2((uint)@base);
            return (bits + lb - 1) / lb;
        }
        // GMP estimate: bits * log_base(2), rounded up (may overestimate by one)
        return (long)Math.Ceiling(bits * (Math.Log(2) / Math.Log(@base)) + 1e-12);
    }

    /// <summary>Total size of rational vector.</summary>
    public static int TotalSizeRational(ReadOnlySpan<Rational> vector, int length, int @base)
    {
        int size = 0;
        for (int i = 0; i < length; i++)
            size += SizeInBase(vector[i], @base);
        return size;
    }

    /// <summary>Size of least common multiple of denominators in rational vector.</summary>
    public static int DlcmSizeRational(ReadOnlySpan<Rational> vector, int length, int @base)
    {
        BigInteger lcm = BigInteger.One;
        for (int i = 0; i < length; i++)
            lcm = Lcm(lcm, vector[i].Denominator);
        return SizeInBase(new Rational(lcm), @base) + 1;
    }

    /// <summary>Size of largest denominator in rational vector.</summary>
    public static int DmaxSizeRational(ReadOnlySpan<Rational> vector, int length, int @base)
    {
        int dmax = 0;
        for (int i = 0; i < length; i++)
        {
            int dsize = SizeInBase(new Rational(vector[i].Denominator), @base) + 1;
            if (dsize > dmax)
                dmax = dsize;
        }
        return dmax;
    }

    public static BigInteger Gcd(BigInteger a, BigInteger b) => BigInteger.GreatestCommonDivisor(a, b);

    public static BigInteger Lcm(BigInteger a, BigInteger b)
    {
        if (a.IsZero || b.IsZero)
            return BigInteger.Zero;
        return BigInteger.Abs(a / BigInteger.GreatestCommonDivisor(a, b) * b);
    }

    /// <summary>floor of the rational</summary>
    public static Rational Floor(Rational r)
    {
        if (r.IsIntegral)
            return r;
        BigInteger q = BigInteger.DivRem(r._num, r.Denominator, out BigInteger rem);
        if (rem.Sign < 0)
            q -= 1;
        return new Rational(q);
    }

    /// <summary>ceiling of the rational</summary>
    public static Rational Ceil(Rational r)
    {
        if (r.IsIntegral)
            return r;
        BigInteger q = BigInteger.DivRem(r._num, r.Denominator, out BigInteger rem);
        if (rem.Sign > 0)
            q += 1;
        return new Rational(q);
    }

    /// <summary>
    /// parses a rational from a string: "inf"/"-inf", "num/den", integers, or decimal numbers with optional
    /// exponent (ratFromString in rational.h).
    /// </summary>
    public static Rational FromString(string desc)
    {
        string s = desc.ToLowerInvariant();

        if (s == "inf" || s == "+inf")
            return new Rational(1e100);
        if (s == "-inf")
            return new Rational(-1e100);

        // case 1: string is given in nom/den format
        if (s.IndexOfAny(['.', 'e']) < 0)
            return ParseFraction(s[0] == '+' ? s[1..] : s);

        // case 2: string is given as base-10 decimal number
        int mult = 0;
        int eidx = s.IndexOf('e');
        if (eidx >= 0)
        {
            mult = int.Parse(s.AsSpan(eidx + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
            s = s[..eidx];
        }

        BigInteger den = BigInteger.One;
        int pos = s.IndexOf('.');
        if (pos >= 0)
        {
            int exp = s.Length - 1 - pos;
            den = BigInteger.Pow(10, exp);
            s = s.Remove(pos, 1);
        }

        bool neg = false;
        if (s.Length > 0 && (s[0] == '-' || s[0] == '+'))
        {
            neg = s[0] == '-';
            s = s[1..];
        }
        BigInteger num = s.Length == 0 ? BigInteger.Zero : BigInteger.Parse(s, NumberStyles.None, CultureInfo.InvariantCulture);
        if (neg)
            num = -num;

        Rational res = new(num, den);
        if (mult != 0 && !res.IsZeroValue)
        {
            if (mult < 0)
                res /= new Rational(BigInteger.Pow(10, -mult));
            else
                res *= new Rational(BigInteger.Pow(10, mult));
        }
        return res;
    }

    private static Rational ParseFraction(string s)
    {
        int slash = s.IndexOf('/');
        if (slash < 0)
            return new Rational(BigInteger.Parse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture));
        BigInteger n = BigInteger.Parse(s.AsSpan(0, slash), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        BigInteger d = BigInteger.Parse(s.AsSpan(slash + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        return new Rational(n, d);
    }

    private bool IsZeroValue => _num.IsZero;

    /// <summary>string representation "num/den" (or "num" for integers), as boost's operator&lt;&lt;.</summary>
    public override string ToString()
    {
        if (IsIntegral)
            return _num.ToString(CultureInfo.InvariantCulture);
        return _num.ToString(CultureInfo.InvariantCulture) + "/" + Denominator.ToString(CultureInfo.InvariantCulture);
    }

    /// <summary>C++ <c>str()</c></summary>
    public string Str() => ToString();

    public string ToString(string? format, IFormatProvider? formatProvider) => ToString();

    public bool TryFormat(Span<char> destination, out int charsWritten, ReadOnlySpan<char> format, IFormatProvider? provider)
    {
        string s = ToString();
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

    public static Rational Abs(Rational value) => value._num.Sign < 0 ? -value : value;
    public static bool IsCanonical(Rational value) => true;
    public static bool IsComplexNumber(Rational value) => false;
    public static bool IsEvenInteger(Rational value) => value.IsIntegral && value._num.IsEven;
    public static bool IsFinite(Rational value) => true;
    public static bool IsImaginaryNumber(Rational value) => false;
    public static bool IsInfinity(Rational value) => false;
    public static bool IsInteger(Rational value) => value.IsIntegral;
    public static bool IsNaN(Rational value) => false;
    public static bool IsNegative(Rational value) => value._num.Sign < 0;
    public static bool IsNegativeInfinity(Rational value) => false;
    public static bool IsNormal(Rational value) => !value._num.IsZero;
    public static bool IsOddInteger(Rational value) => value.IsIntegral && !value._num.IsEven;
    public static bool IsPositive(Rational value) => value._num.Sign >= 0;
    public static bool IsPositiveInfinity(Rational value) => false;
    public static bool IsRealNumber(Rational value) => true;
    public static bool IsSubnormal(Rational value) => false;
    public static bool IsZero(Rational value) => value._num.IsZero;
    public static Rational MaxMagnitude(Rational x, Rational y) => Abs(x) >= Abs(y) ? x : y;
    public static Rational MaxMagnitudeNumber(Rational x, Rational y) => MaxMagnitude(x, y);
    public static Rational MinMagnitude(Rational x, Rational y) => Abs(x) <= Abs(y) ? x : y;
    public static Rational MinMagnitudeNumber(Rational x, Rational y) => MinMagnitude(x, y);

    public static Rational Parse(string s, IFormatProvider? provider) => FromString(s.Trim());
    public static Rational Parse(ReadOnlySpan<char> s, IFormatProvider? provider) => FromString(s.Trim().ToString());
    public static Rational Parse(string s, NumberStyles style, IFormatProvider? provider) => FromString(s.Trim());
    public static Rational Parse(ReadOnlySpan<char> s, NumberStyles style, IFormatProvider? provider) => FromString(s.Trim().ToString());

    public static bool TryParse([NotNullWhen(true)] string? s, IFormatProvider? provider, out Rational result)
        => TryParse(s.AsSpan(), NumberStyles.Any, provider, out result);

    public static bool TryParse(ReadOnlySpan<char> s, IFormatProvider? provider, out Rational result)
        => TryParse(s, NumberStyles.Any, provider, out result);

    public static bool TryParse([NotNullWhen(true)] string? s, NumberStyles style, IFormatProvider? provider, out Rational result)
        => TryParse(s.AsSpan(), style, provider, out result);

    public static bool TryParse(ReadOnlySpan<char> s, NumberStyles style, IFormatProvider? provider, out Rational result)
    {
        try
        {
            result = FromString(s.Trim().ToString());
            return true;
        }
        catch (FormatException)
        {
            result = default;
            return false;
        }
        catch (OverflowException)
        {
            result = default;
            return false;
        }
    }

    public static bool TryConvertFromChecked<TOther>(TOther value, out Rational result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    public static bool TryConvertFromSaturating<TOther>(TOther value, out Rational result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    public static bool TryConvertFromTruncating<TOther>(TOther value, out Rational result) where TOther : INumberBase<TOther>
        => TryConvertFrom(value, out result);

    private static bool TryConvertFrom<TOther>(TOther value, out Rational result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(double))
        {
            result = new Rational((double)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(float))
        {
            result = new Rational((float)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(int))
        {
            result = new Rational((int)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(long))
        {
            result = new Rational((long)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(uint))
        {
            result = new Rational((uint)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(ulong))
        {
            result = new Rational(new BigInteger((ulong)(object)value));
            return true;
        }
        if (typeof(TOther) == typeof(short))
        {
            result = new Rational((short)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(byte))
        {
            result = new Rational((byte)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(BigInteger))
        {
            result = new Rational((BigInteger)(object)value);
            return true;
        }
        if (typeof(TOther) == typeof(decimal))
        {
            decimal d = (decimal)(object)value;
            int[] bits = decimal.GetBits(d);
            int scale = (bits[3] >> 16) & 0xFF;
            BigInteger mant = new BigInteger((uint)bits[0]) | (new BigInteger((uint)bits[1]) << 32) | (new BigInteger((uint)bits[2]) << 64);
            if (bits[3] < 0)
                mant = -mant;
            result = new Rational(mant, BigInteger.Pow(10, scale));
            return true;
        }
        if (typeof(TOther) == typeof(Rational))
        {
            result = (Rational)(object)value;
            return true;
        }
        result = default;
        return false;
    }

    public static bool TryConvertToChecked<TOther>(Rational value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    public static bool TryConvertToSaturating<TOther>(Rational value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    public static bool TryConvertToTruncating<TOther>(Rational value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
        => TryConvertTo(value, out result);

    private static bool TryConvertTo<TOther>(Rational value, [MaybeNullWhen(false)] out TOther result) where TOther : INumberBase<TOther>
    {
        if (typeof(TOther) == typeof(double))
        {
            result = (TOther)(object)value.ToDouble();
            return true;
        }
        if (typeof(TOther) == typeof(float))
        {
            result = (TOther)(object)(float)value.ToDouble();
            return true;
        }
        if (typeof(TOther) == typeof(Rational))
        {
            result = (TOther)(object)value;
            return true;
        }
        BigInteger trunc = BigInteger.Divide(value._num, value.Denominator);
        if (typeof(TOther) == typeof(BigInteger))
        {
            result = (TOther)(object)trunc;
            return true;
        }
        if (typeof(TOther) == typeof(int))
        {
            result = (TOther)(object)(int)trunc;
            return true;
        }
        if (typeof(TOther) == typeof(long))
        {
            result = (TOther)(object)(long)trunc;
            return true;
        }
        if (typeof(TOther) == typeof(decimal))
        {
            result = (TOther)(object)(decimal)value.ToDouble();
            return true;
        }
        result = default;
        return false;
    }
}
