// Port of ratrecon.h / ratrecon.hpp (SoPlex 9.0.0): rational reconstruction of solution vectors.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Rational reconstruction via continued fractions (ratrecon.hpp).</summary>
public static class RatRecon
{
    /// <summary>integer square root (floor), as boost::multiprecision sqrt on mpz integers</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static BigInteger ISqrt(BigInteger n)
    {
        Debug.Assert(n.Sign >= 0);

        if (n < 2)
            return n;

        // initial guess from the bit length, then Newton iterations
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

    /// <summary>this reconstruct method returns the closest rational within the bound and does not need a
    /// denominator bound; returns false if the common denominator exceeds the bound</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static bool Reconstruct(VectorBase<Rational> resvec, BigInteger[] xnum, BigInteger denom, int dim,
        Rational denomBoundSquared, DIdxSet? indexSet = null)
    {
        bool rval = true;
        int done;

        Debug.Assert(denom > 0);
        Debug.Assert(denomBoundSquared > 0);

        BigInteger temp;
        BigInteger td;
        BigInteger tn;
        BigInteger dbound;
        BigInteger gcd = BigInteger.One;

        // this is the working bound on the denominator size
        dbound = denomBoundSquared.Numerator / denomBoundSquared.Denominator;
        dbound = ISqrt(dbound);

        if (dbound < 16777216)
            dbound = 16777216;

        BigInteger a0;
        BigInteger ai;
        var p = new BigInteger[3];
        var q = new BigInteger[3];

        for (int c = 0; (indexSet == null && c < dim) || (indexSet != null && c < indexSet.Size); c++)
        {
            int j = indexSet == null ? c : indexSet.Index(c);

            Debug.Assert(j >= 0);
            Debug.Assert(j < dim);

            if (!xnum[j].IsZero)
            {
                // setup n and d for computing a_i the cont. frac. rep
                tn = xnum[j];
                td = denom;

                // divide tn and td by gcd
                temp = BigInteger.GreatestCommonDivisor(tn, td);
                tn /= temp;
                td /= temp;

                if (td <= dbound)
                {
                    resvec[j] = new Rational(tn, td);
                }
                else
                {
                    a0 = BigInteger.DivRem(tn, td, out temp);
                    tn = td;
                    td = temp;
                    ai = BigInteger.DivRem(tn, td, out temp);
                    tn = td;
                    td = temp;

                    p[1] = a0;
                    p[2] = 1;
                    p[2] += a0 * ai;

                    q[1] = 1;
                    q[2] = ai;

                    done = 0;

                    // if q is already big, skip loop
                    if (q[2] > dbound)
                        done = 1;

                    while (done == 0 && !td.IsZero)
                    {
                        // compute next a_i
                        ai = BigInteger.DivRem(tn, td, out temp);
                        tn = td;
                        td = temp;

                        // update p and q
                        q[0] = q[1];
                        q[1] = q[2];
                        p[0] = p[1];
                        p[1] = p[2];

                        p[2] = p[0];
                        p[2] += p[1] * ai;
                        q[2] = q[0];
                        q[2] += q[1] * ai;

                        if (q[2] > dbound)
                            done = 1;
                    }

                    Debug.Assert(!q[1].IsZero);

                    // Assign the values
                    if (q[1] >= 0)
                        resvec[j] = new Rational(p[1], q[1]);
                    else
                        resvec[j] = new Rational(-p[1], -q[1]);

                    temp = BigInteger.GreatestCommonDivisor(gcd, resvec[j].Denominator);
                    gcd *= temp;

                    if (gcd > dbound)
                    {
                        rval = false;
                        break;
                    }
                }
            }
        }

        return rval;
    }

    /// <summary>reconstruct a rational vector</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static bool ReconstructVector(VectorBase<Rational> input, Rational denomBoundSquared, DIdxSet? indexSet = null)
    {
        int dim = input.Dim;
        var xnum = new BigInteger[dim]; // numerator of input vector
        BigInteger denom = BigInteger.One; // common denominator of input vector

        // find common denominator
        if (indexSet == null)
        {
            for (int i = 0; i < dim; i++)
                denom = Lcm(denom, input[i].Denominator);

            for (int i = 0; i < dim; i++)
            {
                xnum[i] = denom * input[i].Numerator;
                xnum[i] = xnum[i] / input[i].Denominator;
            }
        }
        else
        {
            for (int i = 0; i < indexSet.Size; i++)
            {
                Debug.Assert(indexSet.Index(i) >= 0);
                Debug.Assert(indexSet.Index(i) < input.Dim);
                denom = Lcm(denom, input[indexSet.Index(i)].Denominator);
            }

            for (int i = 0; i < indexSet.Size; i++)
            {
                int k = indexSet.Index(i);
                Debug.Assert(k >= 0);
                Debug.Assert(k < input.Dim);
                xnum[k] = denom * input[k].Numerator;
                xnum[k] = xnum[k] / input[k].Denominator;
            }
        }

        // reconstruct
        return Reconstruct(input, xnum, denom, dim, denomBoundSquared, indexSet);
    }

    /// <summary>reconstruct a rational solution (disabled in SoPlex 9.0: always returns true)</summary>
    public static bool ReconstructSol(SolBase<Rational> solution) => true;

    /// <summary>least common multiple, as mpz_lcm (non-negative, lcm(0, x) = 0)</summary>
    private static BigInteger Lcm(BigInteger a, BigInteger b)
    {
        if (a.IsZero || b.IsZero)
            return BigInteger.Zero;

        return BigInteger.Abs(a / BigInteger.GreatestCommonDivisor(a, b) * b);
    }
}
