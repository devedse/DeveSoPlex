// BigFloat must reproduce MPFR (the number type of C++ SoPlex's precision boosting) bit for bit. The vectors in
// bigfloat-vectors.txt were generated with MPFR by tools/MpfrVectors; set BIGFLOAT_VECTORS to check another file.
using System.Globalization;
using System.Numerics;
using SoPlexSharp;

namespace SoPlexSharp.Tests;

public class BigFloatTests
{
    private static string VectorFile =>
        Environment.GetEnvironmentVariable("BIGFLOAT_VECTORS") is { Length: > 0 } f ? f : Path.Combine(AppContext.BaseDirectory, "bigfloat-vectors.txt");

    private static BigFloat ParseValue(string[] t, int i, out int prec)
    {
        bool neg = t[i] == "1";
        prec = int.Parse(t[i + 3], CultureInfo.InvariantCulture);
        if (t[i + 1] == "0")
            return neg ? -BigFloat.Zero.WithPrecision(prec) : BigFloat.Zero.WithPrecision(prec);
        if (t[i + 1] == "inf")
        {
            BigFloat inf = BigFloat.Div(BigFloat.FromLong(1, prec), BigFloat.Zero.WithPrecision(prec), prec);
            return neg ? -inf : inf;
        }

        BigInteger m = BigInteger.Parse("0" + t[i + 1], NumberStyles.HexNumber, CultureInfo.InvariantCulture);
        long e = long.Parse(t[i + 2], CultureInfo.InvariantCulture);
        return BigFloat.FromMantissa(neg, m, e, prec);
    }

    private static string Describe(BigFloat x)
    {
        if (x.IsZeroKind)
            return (x.HasSignBit ? "1" : "0") + " 0 0 " + x.PrecisionBits;
        if (x.IsInfKind)
            return (x.HasSignBit ? "1" : "0") + " inf 0 " + x.PrecisionBits;
        if (BigFloat.IsNaN(x))
            return "0 nan 0 " + x.PrecisionBits;
        x.Decompose(out bool neg, out BigInteger m, out long e);
        return (neg ? "1 " : "0 ") + m.ToString("x", CultureInfo.InvariantCulture).TrimStart('0') + " " + e + " " + x.PrecisionBits;
    }

    private static double ParseHexDouble(string s)
    {
        if (s is "inf" or "-inf")
            return s[0] == '-' ? double.NegativeInfinity : double.PositiveInfinity;
        bool neg = s.StartsWith('-');
        if (neg)
            s = s[1..];
        int p = s.IndexOf('p');
        string mant = s[2..p];
        int exp = int.Parse(s[(p + 1)..], CultureInfo.InvariantCulture);
        int dot = mant.IndexOf('.');
        string digits = dot < 0 ? mant : mant.Remove(dot, 1);
        int fracDigits = dot < 0 ? 0 : mant.Length - dot - 1;
        BigInteger m = BigInteger.Parse("0" + digits, NumberStyles.HexNumber, CultureInfo.InvariantCulture);
        double v = (double)m * Math.Pow(2, exp - 4 * fracDigits); // exact: m has at most 53 significant bits
        if (v == 0 && m != 0)
            v = Math.ScaleB((double)m, exp - 4 * fracDigits);
        return neg ? -v : v;
    }

    [Fact]
    public void MatchesMpfrVectors()
    {
        int checkedCount = 0;
        var failures = new List<string>();
        foreach (string line in File.ReadLines(VectorFile))
        {
            if (line.Length == 0)
                continue;
            string[] t = line.Split(' ');
            string got, expected;
            switch (t[0])
            {
                case "add":
                case "sub":
                case "mul":
                case "div":
                case "sqrt":
                {
                    BigFloat a = ParseValue(t, 1, out _);
                    BigFloat b = ParseValue(t, 5, out _);
                    ParseValue(t, 9, out int pr);
                    BigFloat r = t[0] switch
                    {
                        "add" => BigFloat.AddSub(a, b, false, pr),
                        "sub" => BigFloat.AddSub(a, b, true, pr),
                        "mul" => BigFloat.Mul(a, b, pr),
                        "div" => BigFloat.Div(a, b, pr),
                        _ => BigFloat.Sqrt(a, pr),
                    };
                    got = Describe(r);
                    expected = string.Join(' ', t, 9, 4);
                    break;
                }

                case "setq":
                {
                    var q = new Rational(BigInteger.Parse("0" + t[1].TrimStart('-'), NumberStyles.HexNumber, CultureInfo.InvariantCulture) * (t[1].StartsWith('-') ? -1 : 1),
                        BigInteger.Parse("0" + t[2], NumberStyles.HexNumber, CultureInfo.InvariantCulture));
                    ParseValue(t, 3, out int pr);
                    got = Describe(BigFloat.FromRational(q, pr));
                    expected = string.Join(' ', t, 3, 4);
                    break;
                }

                case "getd":
                {
                    BigFloat a = ParseValue(t, 1, out _);
                    double d = a.ToDouble();
                    double e = ParseHexDouble(t[5]);
                    got = BitConverter.DoubleToInt64Bits(d).ToString("x", CultureInfo.InvariantCulture);
                    expected = BitConverter.DoubleToInt64Bits(e).ToString("x", CultureInfo.InvariantCulture);
                    break;
                }

                default:
                    throw new InvalidDataException("unknown vector: " + line);
            }

            checkedCount++;
            if (got != expected && failures.Count < 20)
                failures.Add(line + "\n    got: " + got);
        }

        Assert.True(checkedCount > 0);
        Assert.True(failures.Count == 0, $"{failures.Count} mismatches (first ones):\n" + string.Join("\n", failures));
    }

    [Fact]
    public void FollowsBoostPrecisionRules()
    {
        int old = BigFloat.DefaultPrecision;
        try
        {
            BigFloat.DefaultPrecision = 50;
            Assert.Equal(168, BigFloat.DefaultBits);
            BigFloat lo = new(1.0);
            BigFloat third = lo / 3;
            Assert.Equal(168, third.PrecisionBits);

            BigFloat.DefaultPrecision = 57;
            Assert.Equal(191, BigFloat.DefaultBits);
            Assert.Equal(191, (lo + lo).PrecisionBits);     // arithmetic: max(default, operands)
            Assert.Equal(168, (-lo).PrecisionBits);         // negation keeps the precision
            Assert.Equal(191, BigFloat.Abs(lo).PrecisionBits);
            Assert.Equal(191, BigFloat.Sqrt(lo).PrecisionBits);
            Assert.Equal(191, new BigFloat(2.0).PrecisionBits);

            BigFloat.DefaultPrecision = 30;
            Assert.Equal(101, BigFloat.DefaultBits);
            Assert.Equal(168, (third + third).PrecisionBits); // higher operand precision wins
        }
        finally
        {
            BigFloat.DefaultPrecision = old;
        }
    }

    [Theory]
    [InlineData(1.0, 8, "1.00000000e+00")]
    [InlineData(-1.41455884123, 8, "-1.41455884e+00")]
    [InlineData(5.85963223e15, 8, "5.85963223e+15")]
    [InlineData(0.0, 2, "0.00e+00")]
    [InlineData(0.125, 1, "1.2e-01")]   // tie: round half to even
    [InlineData(0.375, 1, "3.8e-01")]
    public void FormatsScientificLikePrintf(double v, int digits, string expected)
    {
        Assert.Equal(expected, new BigFloat(v).ToScientific(digits));
    }

    [Fact]
    public void ConvertsExactlyToRational()
    {
        BigFloat.DefaultPrecision = 50;
        BigFloat x = new BigFloat(1.0) / 3;
        Rational q = x.ToRational();
        Assert.Equal(x, BigFloat.FromRational(q, x.PrecisionBits));
        Assert.True(q.Denominator.IsPowerOfTwo);
    }
}
