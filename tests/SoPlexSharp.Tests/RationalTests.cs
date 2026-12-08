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
}
