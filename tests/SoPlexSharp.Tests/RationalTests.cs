using System.Numerics;

namespace SoPlexSharp.Tests;

public class RationalTests
{
    [Fact]
    public void ArithmeticIsExactAndCanonical()
    {
        Rational a = new(1, 3);
        Rational b = new(1, 6);

        Assert.Equal(new Rational(1, 2), a + b);
        Assert.Equal(new Rational(1, 6), a - b);
        Assert.Equal(new Rational(1, 18), a * b);
        Assert.Equal(new Rational(2), a / b);
        Assert.Equal("1/2", (a + b).Str());
        Assert.Equal("-5", new Rational(-10, 2).Str());
        Assert.Equal(0, new Rational(0, 7).Sign);
        Assert.Equal(new Rational(-2, 3), new Rational(2, -3));
    }

    [Fact]
    public void DoubleConversionIsExact()
    {
        Rational r = new(0.1);
        Assert.Equal(new BigInteger(3602879701896397), r.Numerator);
        Assert.Equal(BigInteger.Pow(2, 55), r.Denominator);
        Assert.Equal(0.1, (double)r);
        Assert.Equal(1.0 / 3.0, (double)new Rational(1, 3));
    }

    [Theory]
    [InlineData("1/3", 1, 3)]
    [InlineData("0.25", 1, 4)]
    [InlineData("-1.5e1", -15, 1)]
    [InlineData("7", 7, 1)]
    public void ParsesStrings(string s, long num, long den) => Assert.Equal(new Rational(num, den), Rational.FromString(s));

    [Fact]
    public void ComparesWithDoubles()
    {
        Rational third = new(1, 3);
        Assert.True(third < 0.34);
        Assert.True(third > 0.33);
        Assert.True(Rational.IsAdjacentTo(third, 1.0 / 3.0));
        Assert.False(Rational.IsAdjacentTo(third, 0.3333));
    }

    [Fact]
    public void PowRoundAndInvert()
    {
        Assert.Equal(new Rational(3, 2), Rational.Invert(new Rational(2, 3)));
        Rational p = Rational.PowRound(new Rational(5));
        Assert.True(p.Denominator.IsOne && p.Numerator.IsPowerOfTwo);
    }

    [Fact]
    public void ReconstructsSimpleFractions()
    {
        // approximations of 1/3 and 2/7 with large denominators
        var v = new VectorBase<Rational>(2);
        v[0] = new Rational(333333333333L, 1000000000000L);
        v[1] = new Rational(285714285714L, 1000000000000L);

        Assert.True(RatRecon.ReconstructVector(v, new Rational(1000000)));
        Assert.Equal(new Rational(1, 3), v[0]);
        Assert.Equal(new Rational(2, 7), v[1]);
    }

    /// <summary>
    /// The power-of-two denominator fast paths (and the general path) must give exactly the canonical result computed
    /// with plain cross multiplication and a gcd, for dyadic, integer and general operands, including cancellation.
    /// </summary>
    [Fact]
    public void ArithmeticMatchesReferenceForDyadicAndGeneralOperands()
    {
        var rng = new System.Random(4242);
        BigInteger RandInt(int bits)
        {
            var bytes = new byte[bits / 8 + 2];
            rng.NextBytes(bytes);
            bytes[^1] = 0;
            BigInteger v = new BigInteger(bytes) >> (bytes.Length * 8 - 8 - bits);
            return v.IsZero ? BigInteger.One : v;
        }
        (BigInteger Num, BigInteger Den) Canon(BigInteger n, BigInteger d)
        {
            if (d.Sign < 0)
            {
                n = -n;
                d = -d;
            }
            if (n.IsZero)
                return (BigInteger.Zero, BigInteger.One);
            BigInteger g = BigInteger.GreatestCommonDivisor(n, d);
            return (n / g, d / g);
        }
        (BigInteger Num, BigInteger Den) RandOperand()
        {
            int kind = rng.Next(6);
            BigInteger n = RandInt(1 + rng.Next(kind < 3 ? 120 : 400));
            if (kind == 0)
                n <<= rng.Next(80); // integer with many trailing zero bits
            if (rng.Next(2) == 0)
                n = -n;
            BigInteger d = kind switch
            {
                0 or 1 => BigInteger.One,
                2 or 3 => BigInteger.One << rng.Next(1, 600),
                4 => (BigInteger.One << rng.Next(1, 100)) * RandInt(1 + rng.Next(60)), // power of two times odd part
                _ => RandInt(1 + rng.Next(200)),
            };
            return Canon(n, d);
        }
        void Check((BigInteger Num, BigInteger Den) expected, Rational actual, string what)
        {
            Assert.True(expected.Num == actual.Numerator && expected.Den == actual.Denominator,
                $"{what}: expected {expected.Num}/{expected.Den}, got {actual.Numerator}/{actual.Denominator}");
        }

        for (int i = 0; i < 20000; i++)
        {
            var (an, ad) = RandOperand();
            var (bn, bd) = RandOperand();
            if (i % 7 == 0)
                (bn, bd) = Canon(-an * bd + bn, ad * bd); // b = -a + small: cancellation in a + b
            Rational a = new(an, ad), b = new(bn, bd);
            Check((an, ad), a, "constructor a");
            Check((bn, bd), b, "constructor b");
            Check(Canon(an * bd + bn * ad, ad * bd), a + b, "a + b");
            Check(Canon(an * bd - bn * ad, ad * bd), a - b, "a - b");
            Check(Canon(an * bn, ad * bd), a * b, "a * b");
            if (!bn.IsZero)
                Check(Canon(an * bd, ad * bn), a / b, "a / b");
            Assert.Equal((an * bd).CompareTo(bn * ad), Math.Sign(a.CompareTo(b)));
            Assert.Equal(0, a.CompareTo(new Rational(an << 3, ad << 3)));
        }
    }
}
