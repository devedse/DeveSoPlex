// Port of spxdefines.h / spxdefines.hpp / spxdefines.cpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 Zuse Institute Berlin (ZIB), Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>General constants and numerical helper functions of SoPlex (spxdefines.h).</summary>
public static class Spx
{
    public const int Version = 900;
    public const int ApiVersion = 22;

    /// <summary>identifier of the source this port is based on (C++ getGitHash())</summary>
    public const string GitHash = "SoPlexSharp";
    public const string CopyrightText = "Copyright (c) 1996-2026 Zuse Institute Berlin (ZIB)";

    /// <summary>default allowed bound violation</summary>
    public const double DefaultBndViol = 1e-6;
    /// <summary>default allowed additive zero: 1.0 + EPS_ZERO == 1.0</summary>
    public const double DefaultEpsZero = 1e-16;
    /// <summary>epsilon for factorization</summary>
    public const double DefaultEpsFactor = 1e-20;
    /// <summary>epsilon for factorization update</summary>
    public const double DefaultEpsUpdate = 1e-16;
    /// <summary>epsilon for pivot zero tolerance in factorization</summary>
    public const double DefaultEpsPivor = 1e-10;
    /// <summary>default value of infinity</summary>
    public const double DefaultInfinity = 1e100;
    /// <summary>The global SoPlex infinity value (C++ <c>static const Real infinity</c>).</summary>
    public const double Infinity = DefaultInfinity;

    /// <summary>C/C++ conversion of a double to int as compiled for x86-64 (cvttsd2si): truncation, and INT_MIN for
    /// NaN and values out of range (.NET saturates instead)</summary>
    public static int CvtInt(double d) => d is >= -2147483648.0 and < 2147483648.0 ? (int)d : int.MinValue;

    /// <summary>true if precision boosting with multiprecision floats is available (C++ SOPLEX_HAS_MPFR; here the
    /// multiprecision type is <see cref="BigFloat"/>, which reproduces MPFR).</summary>
    public const bool HasMpfr = true;
    /// <summary>maximum string length in SoPlex</summary>
    public const int MaxStrLen = 1024;

    // ---------------------------------------------------------------------------------------------
    // Generic comparisons (spxdefines.hpp). All operate on a single numeric type; callers convert
    // tolerances with Num<R>.From(...) when mixing types (exactly as the C++ implicit conversions do).
    // ---------------------------------------------------------------------------------------------

    /// <summary>returns true iff |a-b| &lt;= eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EQ<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => R.Abs(a - b) <= eps;

    /// <summary>returns true iff |a-b| &gt; eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool NE<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => R.Abs(a - b) > eps;

    /// <summary>returns true iff b-a &gt; eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool LT<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => (a - b) < -eps;

    /// <summary>returns true iff a-b &lt;= eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool LE<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => (a - b) <= eps;

    /// <summary>returns true iff a-b &gt; eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GT<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => (a - b) > eps;

    /// <summary>returns true iff b-a &lt;= eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GE<R>(R a, R b, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => (a - b) >= -eps;

    /// <summary>returns true iff |a| &lt;= eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZero<R>(R a, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => R.Abs(a) <= eps;

    /// <summary>returns true iff |a| &gt; eps</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNotZero<R>(R a, R eps) where R : INumberBase<R>, IComparisonOperators<R, R, bool>
        => R.Abs(a) > eps;

    /// <summary>returns true iff |relDiff(a,b)| &lt;= eps</summary>
    public static bool EQrel<R>(R a, R b, R eps) where R : INumber<R> => R.Abs(RelDiff(a, b)) <= eps;

    /// <summary>returns true iff |relDiff(a,b)| &gt; eps</summary>
    public static bool NErel<R>(R a, R b, R eps) where R : INumber<R> => R.Abs(RelDiff(a, b)) > eps;

    /// <summary>returns true iff relDiff(b,a) &gt; eps</summary>
    public static bool LTrel<R>(R a, R b, R eps) where R : INumber<R> => RelDiff(a, b) < -eps;

    /// <summary>returns true iff relDiff(a,b) &lt;= eps</summary>
    public static bool LErel<R>(R a, R b, R eps) where R : INumber<R> => RelDiff(a, b) <= eps;

    /// <summary>returns true iff relDiff(a,b) &gt; eps</summary>
    public static bool GTrel<R>(R a, R b, R eps) where R : INumber<R> => RelDiff(a, b) > eps;

    /// <summary>returns true iff relDiff(b,a) &lt;= eps</summary>
    public static bool GErel<R>(R a, R b, R eps) where R : INumber<R> => RelDiff(a, b) >= -eps;

    /// <summary>returns max(|a|,|b|)</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R MaxAbs<R>(R a, R b) where R : INumber<R>
    {
        R absa = R.Abs(a);
        R absb = R.Abs(b);
        return absa > absb ? absa : absb;
    }

    /// <summary>returns (a-b) / max(|a|,|b|,1.0)</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R RelDiff<R>(R a, R b) where R : INumber<R>
    {
        R m = MaxAbs(a, b);
        return (a - b) / (m > R.One ? m : R.One);
    }

    /// <summary><c>SOPLEX_MAX(x,y)</c>: <c>x &gt; y ? x : y</c> (note: differs from Math.Max for NaN).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R Max<R>(R x, R y) where R : IComparisonOperators<R, R, bool> => x > y ? x : y;

    /// <summary><c>SOPLEX_MIN(x,y)</c>: <c>x &lt; y ? x : y</c>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R Min<R>(R x, R y) where R : IComparisonOperators<R, R, bool> => x < y ? x : y;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int Max(int x, int y) => x > y ? x : y;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int Min(int x, int y) => x < y ? x : y;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double Max(double x, double y) => x > y ? x : y;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double Min(double x, double y) => x < y ? x : y;

    /// <summary>detects whether value is positive zero</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsPlusZero<R>(R x) where R : INumberBase<R> => R.IsZero(x) && !R.IsNegative(x);

    /// <summary>returns the next representable value after x in the direction of y (C nextafter).</summary>
    public static double NextAfter(double x, double y)
    {
        if (double.IsNaN(x) || double.IsNaN(y))
            return x + y;
        if (x == y)
            return y;
        return x < y ? Math.BitIncrement(x) : Math.BitDecrement(x);
    }

    /// <summary>C <c>ldexp</c> for any supported floating point type (asserts for Rational, as in C++).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R Ldexp<R>(R x, int exp) where R : INumberBase<R>
    {
        if (typeof(R) == typeof(double))
        {
            double d = Math.ScaleB(Unsafe.As<R, double>(ref x), exp);
            return Unsafe.As<double, R>(ref d);
        }
        if (typeof(R) == typeof(float))
        {
            float f = MathF.ScaleB(Unsafe.As<R, float>(ref x), exp);
            return Unsafe.As<float, R>(ref f);
        }
        if (typeof(R) == typeof(BigFloat))
        {
            BigFloat b = BigFloat.Ldexp(Unsafe.As<R, BigFloat>(ref x), exp);
            return Unsafe.As<BigFloat, R>(ref b);
        }

        Debug.Fail("ldexp not supported for this number type");
        return R.Zero;
    }

    /// <summary>C <c>frexp</c> for double: returns mantissa in [0.5,1) and binary exponent.</summary>
    public static double Frexp(double x, out int exp)
    {
        if (x == 0.0 || double.IsNaN(x) || double.IsInfinity(x))
        {
            exp = 0;
            return x;
        }
        int e = Math.ILogB(x) + 1;
        exp = e;
        return Math.ScaleB(x, -e);
    }

    /// <summary>C <c>frexp</c> for any supported floating point type.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R Frexp<R>(R x, out int exp) where R : INumberBase<R>
    {
        if (typeof(R) == typeof(double))
        {
            double d = Frexp(Unsafe.As<R, double>(ref x), out exp);
            return Unsafe.As<double, R>(ref d);
        }
        if (typeof(R) == typeof(float))
        {
            double d = Frexp((double)Unsafe.As<R, float>(ref x), out exp);
            float f = (float)d;
            return Unsafe.As<float, R>(ref f);
        }
        if (typeof(R) == typeof(BigFloat))
        {
            BigFloat b = BigFloat.Frexp(Unsafe.As<R, BigFloat>(ref x), out exp);
            return Unsafe.As<BigFloat, R>(ref b);
        }

        Debug.Fail("frexp not supported for this number type");
        exp = 0;
        return R.Zero;
    }

    /// <summary>Square root of a generic floating point number.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R Sqrt<R>(R x) where R : INumberBase<R>
    {
        if (typeof(R) == typeof(double))
        {
            double d = Math.Sqrt(Unsafe.As<R, double>(ref x));
            return Unsafe.As<double, R>(ref d);
        }
        if (typeof(R) == typeof(float))
        {
            float f = MathF.Sqrt(Unsafe.As<R, float>(ref x));
            return Unsafe.As<float, R>(ref f);
        }
        if (typeof(R) == typeof(BigFloat))
        {
            BigFloat b = BigFloat.Sqrt(Unsafe.As<R, BigFloat>(ref x));
            return Unsafe.As<BigFloat, R>(ref b);
        }

        return R.CreateTruncating(Math.Sqrt(double.CreateTruncating(x)));
    }

    /// <summary><c>EQ(int,int)</c></summary>
    public static bool EQ(int a, int b) => a == b;

    /// <summary>Reports an inconsistency (SPX_MSG_INCONSISTENT); always returns false.</summary>
    public static bool MsgInconsistent(string name,
        [CallerFilePath] string file = "", [CallerLineNumber] int line = 0)
    {
        Console.Error.WriteLine($"{file}({line}) Inconsistency detected in {name}");
        return false;
    }
}

/// <summary>Cached constants and conversions for a numeric type <typeparamref name="R"/>.</summary>
public static class Num<R> where R : INumberBase<R>
{
    public static readonly R Zero = R.Zero;
    public static readonly R One = R.One;
    private static readonly R s_inf = R.CreateTruncating(Spx.Infinity);
    private static readonly R s_minf = R.CreateTruncating(-Spx.Infinity);

    /// <summary>the global infinity value converted to <typeparamref name="R"/>.</summary>
    public static R Infinity
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            if (typeof(R) == typeof(double))
            {
                double d = Spx.Infinity;
                return Unsafe.As<double, R>(ref d);
            }

            return s_inf;
        }
    }

    /// <summary>the negative global infinity value converted to <typeparamref name="R"/>.</summary>
    public static R MinusInfinity
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            if (typeof(R) == typeof(double))
            {
                double d = -Spx.Infinity;
                return Unsafe.As<double, R>(ref d);
            }

            return s_minf;
        }
    }

    public static readonly R NegZero = -R.Zero;
    public static readonly R MinusOne = -R.One;
    public static readonly R Half = R.CreateTruncating(0.5);

    /// <summary>Convert a double (tolerance, literal) to <typeparamref name="R"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R From(double d) => R.CreateTruncating(d);

    /// <summary>Convert an int to <typeparamref name="R"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static R From(int i) => R.CreateTruncating(i);

    /// <summary>Convert <typeparamref name="R"/> to double (correctly rounded for Rational).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double ToDouble(R x) => double.CreateTruncating(x);

    /// <summary>true iff <typeparamref name="R"/> is a binary floating point type.</summary>
    public static readonly bool IsFloatingPoint = typeof(R) == typeof(double) || typeof(R) == typeof(float) || typeof(R) == typeof(BigFloat);
}

/// <summary>Tolerances used throughout SoPlex (class Tolerances in spxdefines.h).</summary>
public sealed class Tolerances
{
    private double _epsilon = Spx.DefaultEpsZero;
    private double _epsilonMultiplier = 1.0;

    /// <summary>global zero epsilon</summary>
    public double Epsilon
    {
        get => _epsilon;
        set
        {
            _epsilon = value;
            _epsilonMultiplier = Math.Sqrt(_epsilon / Spx.DefaultEpsZero);
        }
    }

    /// <summary>zero epsilon used in factorization</summary>
    public double EpsilonFactorization { get; set; } = Spx.DefaultEpsFactor;

    /// <summary>zero epsilon used in factorization update</summary>
    public double EpsilonUpdate { get; set; } = Spx.DefaultEpsUpdate;

    /// <summary>zero epsilon used in pivot</summary>
    public double EpsilonPivot { get; set; } = Spx.DefaultEpsPivor;

    /// <summary>global feasibility tolerance</summary>
    public double Feastol { get; set; } = Spx.DefaultBndViol;

    /// <summary>global optimality tolerance</summary>
    public double Opttol { get; set; } = Spx.DefaultBndViol;

    /// <summary>floating point feasibility tolerance used within the solver</summary>
    public double FloatingPointFeastol { get; set; } = Spx.DefaultBndViol;

    /// <summary>floating point optimality tolerance used within the solver</summary>
    public double FloatingPointOpttol { get; set; } = Spx.DefaultBndViol;

    /// <summary>scale a value such that it remains unchanged at default epsilon, but is scaled with smaller epsilon values</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ScaleAccordingToEpsilon(double a) => _epsilonMultiplier == 1.0 ? a : a * _epsilonMultiplier;
}
