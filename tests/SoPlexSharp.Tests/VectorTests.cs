namespace SoPlexSharp.Tests;

public class VectorTests
{
    /// <summary>
    /// The vectorized part of SSVectorBase&lt;double&gt;.Setup must record exactly the indices the scalar loop records
    /// (|v[i]| &gt; eps, increasing) and leave exactly the same values (+0.0 for everything else, also for -0.0 and NaN).
    /// </summary>
    [Fact]
    public void SetupMatchesScalarReference()
    {
        var rng = new System.Random(99);
        double[] specials = [0.0, -0.0, double.NaN, double.PositiveInfinity, double.NegativeInfinity, 1e-16, -1e-16,
            Math.BitIncrement(1e-16), -Math.BitIncrement(1e-16), Math.BitDecrement(1e-16), double.Epsilon, 1.0, -3.5];
        foreach (double eps in new[] { 1e-16, 0.0 })
        {
            for (int trial = 0; trial < 3000; trial++)
            {
                int dim = rng.Next(0, 40);
                var tol = new Tolerances { Epsilon = eps };
                var vec = new SSVectorBase<double>(Math.Max(dim, 1), eps > 0 ? tol : null);
                double[] v = vec.ValuesArray;
                int density = rng.Next(1, 5); // from very sparse to dense
                for (int i = 0; i < dim; i++)
                {
                    int r = rng.Next(10);
                    v[i] = r < 10 - 2 * density ? 0.0 : r % 2 == 0 ? specials[rng.Next(specials.Length)] : rng.NextDouble() - 0.5;
                }

                double[] expected = (double[])v.Clone();
                var expectedIdx = new List<int>();
                for (int i = 0; i < expected.Length; i++)
                {
                    if (Math.Abs(expected[i]) > eps)
                        expectedIdx.Add(i);
                    else
                        expected[i] = 0.0;
                }

                vec.UnSetup();
                vec.Setup();

                Assert.Equal(expectedIdx.Count, vec.Size);
                for (int n = 0; n < vec.Size; n++)
                    Assert.Equal(expectedIdx[n], vec.Index(n));
                for (int i = 0; i < expected.Length; i++)
                    Assert.Equal(BitConverter.DoubleToInt64Bits(expected[i]), BitConverter.DoubleToInt64Bits(v[i]));
            }
        }
    }
}
