namespace SoPlexSharp.Tests;

public class FactorizationTests
{
    /// <summary>random sparse, diagonally dominant test matrix given by its columns</summary>
    private static double[,] RandomMatrix(int n, int seed)
    {
        var rnd = new System.Random(seed);
        var a = new double[n, n];

        for (int j = 0; j < n; j++)
        {
            a[j, j] = 10 + rnd.Next(10);

            for (int k = 0; k < 3; k++)
                a[rnd.Next(n), j] += rnd.Next(-5, 6);

            if (a[j, j] == 0)
                a[j, j] = 1;
        }

        return a;
    }

    private static SVectorBase<R>[] Columns<R>(double[,] a) where R : struct, System.Numerics.INumber<R>
    {
        int n = a.GetLength(0);
        var cols = new SVectorBase<R>[n];

        for (int j = 0; j < n; j++)
        {
            var col = new DSVectorBase<R>(n);

            for (int i = 0; i < n; i++)
            {
                if (a[i, j] != 0)
                    col.Add(i, R.CreateTruncating(a[i, j]));
            }

            cols[j] = col;
        }

        return cols;
    }

    [Theory]
    [InlineData(5, 1)]
    [InlineData(40, 2)]
    [InlineData(120, 3)]
    public void RealLuSolvesSystem(int n, int seed)
    {
        double[,] a = RandomMatrix(n, seed);
        var lu = new SLUFactor<double>();
        lu.SetTolerances(new Tolerances());

        Assert.Equal(SLinSolverStatus.OK, lu.Load(Columns<double>(a), n));

        var b = new VectorBase<double>(n);
        for (int i = 0; i < n; i++)
            b[i] = i + 1;

        var x = new VectorBase<double>(n);
        lu.SolveRight(x, b);

        for (int i = 0; i < n; i++)
        {
            double s = 0;
            for (int j = 0; j < n; j++)
                s += a[i, j] * x[j];

            Assert.Equal(b[i], s, 1e-9);
        }
    }

    [Theory]
    [InlineData(5, 4)]
    [InlineData(30, 5)]
    public void RationalLuSolvesSystemExactly(int n, int seed)
    {
        double[,] a = RandomMatrix(n, seed);
        var lu = new SLUFactorRational();

        Assert.Equal(SLinSolverStatus.OK, lu.Load(Columns<Rational>(a), n));

        var b = new VectorBase<Rational>(n);
        for (int i = 0; i < n; i++)
            b[i] = new Rational(i + 1, 3);

        var x = new VectorBase<Rational>(n);
        lu.SolveRight(x, b);

        for (int i = 0; i < n; i++)
        {
            Rational s = Rational.Zero;
            for (int j = 0; j < n; j++)
                s += new Rational(a[i, j]) * x[j];

            Assert.Equal(b[i], s);
        }

        // left solve: y^T A = b^T
        var y = new VectorBase<Rational>(n);
        lu.SolveLeft(y, b);

        for (int j = 0; j < n; j++)
        {
            Rational s = Rational.Zero;
            for (int i = 0; i < n; i++)
                s += new Rational(a[i, j]) * y[i];

            Assert.Equal(b[j], s);
        }
    }
}
