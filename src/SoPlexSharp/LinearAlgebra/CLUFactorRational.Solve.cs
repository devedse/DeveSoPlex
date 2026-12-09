// Port of clufactor_rational.hpp (SoPlex 9.0.0), part 2: triangular solves with the exact LU factorization.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
//
// Pointer arithmetic of the C++ code (*idx++, *val++) is replaced by explicit positions into the index/value arrays.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class CLUFactorRational
{
    // -------------------------------------------------------------------------------------------
    // Solving with U from the right
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SolveUright(Rational[] wrk, Rational[] vec)
    {
        for (int i = _thedim - 1; i >= 0; i--)
        {
            int r = _rowOrig[i];
            int c = _colOrig[i];
            Rational x = wrk[c] = _diag[r] * vec[r];

            vec[r] = Rational.Zero;

            if (x.Sign != 0)
            {
                if (TimeLimitReached())
                    return;

                for (int j = _uColStart[c]; j < _uColStart[c] + _uColLen[c]; j++)
                    vec[_uColIdx[j]] -= x * _uColVal[j];
            }
        }
    }

    private int SolveUrightEps(Rational[] vec, int[] nonz, Rational[] rhs)
    {
        int i, j, r, c, n;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        Rational x;

        n = 0;

        for (i = _thedim - 1; i >= 0; --i)
        {
            r = rorig[i];
            x = _diag[r] * rhs[r];

            if (x.Sign != 0)
            {
                c = corig[i];
                vec[c] = x;
                nonz[n++] = c;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    rhs[cidx[p]] -= x * cval[p];
                    p++;
                }
            }
        }

        return n;
    }

    private void SolveUright2(Rational[] pWork1, Rational[] vec1, Rational[] pWork2, Rational[] vec2)
    {
        int i, j, r, c;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        Rational x1, x2;

        for (i = _thedim - 1; i >= 0; --i)
        {
            r = rorig[i];
            c = corig[i];
            pWork1[c] = x1 = _diag[r] * vec1[r];
            pWork2[c] = x2 = _diag[r] * vec2[r];
            vec1[r] = vec2[r] = Rational.Zero;

            if (x1.Sign != 0 && x2.Sign != 0)
            {
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec1[cidx[p]] -= x1 * cval[p];
                    vec2[cidx[p]] -= x2 * cval[p];
                    p++;
                }
            }
            else if (x1.Sign != 0)
            {
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec1[cidx[p]] -= x1 * cval[p];
                    p++;
                }
            }
            else if (x2.Sign != 0)
            {
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec2[cidx[p]] -= x2 * cval[p];
                    p++;
                }
            }
        }
    }

    private int SolveUright2eps(Rational[] pWork1, Rational[] vec1, Rational[] pWork2, Rational[] vec2, int[] nonz)
    {
        int i, j, r, c, n;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        bool notzero1, notzero2;
        Rational x1, x2;
        int nz = 0;

        n = 0;

        for (i = _thedim - 1; i >= 0; --i)
        {
            c = corig[i];
            r = rorig[i];
            pWork1[c] = x1 = _diag[r] * vec1[r];
            pWork2[c] = x2 = _diag[r] * vec2[r];
            vec1[r] = vec2[r] = Rational.Zero;
            notzero1 = x1.Sign != 0;
            notzero2 = x2.Sign != 0;

            if (notzero1 && notzero2)
            {
                nonz[nz++] = c;
                n++;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec1[cidx[p]] -= x1 * cval[p];
                    vec2[cidx[p]] -= x2 * cval[p];
                    p++;
                }
            }
            else if (notzero1)
            {
                pWork2[c] = Rational.Zero;
                nonz[nz++] = c;
                n++;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec1[cidx[p]] -= x1 * cval[p];
                    p++;
                }
            }
            else if (notzero2)
            {
                pWork1[c] = Rational.Zero;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec2[cidx[p]] -= x2 * cval[p];
                    p++;
                }
            }
            else
            {
                pWork1[c] = Rational.Zero;
                pWork2[c] = Rational.Zero;
            }
        }

        return n;
    }

    // -------------------------------------------------------------------------------------------
    // Solving with L from the right
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected void SolveLright(Rational[] vec)
    {
        int i, j, k;
        int end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            if ((x = vec[lrow[i]]).Sign != 0)
            {
                if (TimeLimitReached())
                    return;

                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec[lidx[p]] -= x * lval[p];
                    p++;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                x = Rational.Zero;
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    x += vec[lidx[p]] * lval[p];
                    p++;
                }

                vec[lrow[i]] -= x;
            }
        }
    }

    private void SolveLright2(Rational[] vec1, Rational[] vec2)
    {
        int i, j, k;
        int end;
        Rational x1, x2;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            x1 = vec1[lrow[i]];
            x2 = vec2[lrow[i]];

            if (x1.Sign != 0 && x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    vec2[lidx[p]] -= x2 * lval[p];
                    p++;
                }
            }
            else if (x1.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    p++;
                }
            }
            else if (x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec2[lidx[p]] -= x2 * lval[p];
                    p++;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                x1 = Rational.Zero;
                x2 = Rational.Zero;
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    x1 += vec1[lidx[p]] * lval[p];
                    x2 += vec2[lidx[p]] * lval[p];
                    p++;
                }

                vec1[lrow[i]] -= x1;
                vec2[lrow[i]] -= x2;
            }
        }
    }

    private void SolveUpdateRight(Rational[] vec)
    {
        int i, j, k;
        int end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            if ((x = vec[lrow[i]]).Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec[lidx[p]] -= x * lval[p];
                    p++;
                }
            }
        }
    }

    private void SolveUpdateRight2(Rational[] vec1, Rational[] vec2)
    {
        int i, j, k;
        int end;
        Rational x1, x2;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            x1 = vec1[lrow[i]];
            x2 = vec2[lrow[i]];

            if (x1.Sign != 0 && x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    vec2[lidx[p]] -= x2 * lval[p];
                    p++;
                }
            }
            else if (x1.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    p++;
                }
            }
            else if (x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec2[lidx[p]] -= x2 * lval[p];
                    p++;
                }
            }
        }
    }

    protected int SolveRight4update(Rational[] vec, int[] nonz, Rational[] rhs, Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        SolveLright(rhs);

        if (forest != null)
        {
            int n = 0;

            for (int i = 0; i < _thedim; i++)
            {
                forestIdx![n] = i;
                forest[i] = rhs[i];
                n += rhs[i].Sign != 0 ? 1 : 0;
            }

            forestNum = n;
        }

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUright(vec, rhs);
            SolveUpdateRight(vec);
            return 0;
        }

        return SolveUrightEps(vec, nonz, rhs);
    }

    protected void SolveRight(Rational[] vec, Rational[] rhs)
    {
        SolveLright(rhs);
        SolveUright(vec, rhs);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            SolveUpdateRight(vec);
    }

    protected int SolveRight2update(Rational[] vec1, Rational[] vec2, Rational[] rhs1, Rational[] rhs2, int[] nonz,
        Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        SolveLright2(rhs1, rhs2);

        if (forest != null)
        {
            int n = 0;

            for (int i = 0; i < _thedim; i++)
            {
                forestIdx![n] = i;
                forest[i] = rhs1[i];
                n += rhs1[i].Sign != 0 ? 1 : 0;
            }

            forestNum = n;
        }

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUright2(vec1, rhs1, vec2, rhs2);
            SolveUpdateRight2(vec1, vec2);
            return 0;
        }

        return SolveUright2eps(vec1, rhs1, vec2, rhs2, nonz);
    }

    protected void SolveRight2(Rational[] vec1, Rational[] vec2, Rational[] rhs1, Rational[] rhs2)
    {
        SolveLright2(rhs1, rhs2);

        if (_lUpdateType != 0) // Forest-Tomlin Updates
            SolveUright2(vec1, rhs1, vec2, rhs2);
        else
        {
            SolveUright2(vec1, rhs1, vec2, rhs2);
            SolveUpdateRight2(vec1, vec2);
        }
    }

    // -------------------------------------------------------------------------------------------
    // Solving with U from the left
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SolveUleft(Rational[] pWork, Rational[] vec)
    {
        for (int i = 0; i < _thedim; ++i)
        {
            int c = _colOrig[i];
            int r = _rowOrig[i];

            Debug.Assert(c >= 0); // Inna/Tobi: otherwise, vec[c] would be strange...
            Debug.Assert(r >= 0); // Inna/Tobi: otherwise, diag[r] would be strange...

            Rational x = vec[c];

            vec[c] = Rational.Zero;

            if (x.Sign != 0)
            {
                if (TimeLimitReached())
                    return;

                x *= _diag[r];
                pWork[r] = x;

                int end = _uRowStart[r] + _uRowLen[r];

                for (int m = _uRowStart[r]; m < end; m++)
                    vec[_uRowIdx[m]] -= x * _uRowVal[m];
            }
        }
    }

    private void SolveUleft2(Rational[] pWork1, Rational[] vec1, Rational[] pWork2, Rational[] vec2)
    {
        Rational x1, x2;
        int i, k, r, c;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] ridx = _uRowIdx;
        Rational[] rval = _uRowVal;
        int[] rlen = _uRowLen;
        int[] rbeg = _uRowStart;

        for (i = 0; i < _thedim; ++i)
        {
            c = corig[i];
            r = rorig[i];
            x1 = vec1[c];
            x2 = vec2[c];

            if (x1.Sign != 0 && x2.Sign != 0)
            {
                x1 *= _diag[r];
                x2 *= _diag[r];
                pWork1[r] = x1;
                pWork2[r] = x2;
                k = rbeg[r];
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    vec1[ridx[p]] -= x1 * rval[p];
                    vec2[ridx[p]] -= x2 * rval[p];
                    p++;
                }
            }
            else if (x1.Sign != 0)
            {
                x1 *= _diag[r];
                pWork1[r] = x1;
                k = rbeg[r];
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    vec1[ridx[p]] -= x1 * rval[p];
                    p++;
                }
            }
            else if (x2.Sign != 0)
            {
                x2 *= _diag[r];
                pWork2[r] = x2;
                k = rbeg[r];
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    vec2[ridx[p]] -= x2 * rval[p];
                    p++;
                }
            }
        }
    }

    // -------------------------------------------------------------------------------------------
    // Solving with L from the left
    // -------------------------------------------------------------------------------------------

    private int SolveLleft2forest(Rational[] vec1, int[]? nonz, Rational[] vec2)
    {
        int i, j, k;
        int end;
        Rational x1, x2;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            j = lrow[i];
            x1 = vec1[j];
            x2 = vec2[j];

            if (x1.Sign != 0)
            {
                if (x2.Sign != 0)
                {
                    k = lbeg[i];
                    int p = k;

                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        vec1[lidx[p]] -= x1 * lval[p];
                        vec2[lidx[p]] -= x2 * lval[p];
                        p++;
                    }
                }
                else
                {
                    k = lbeg[i];
                    int p = k;

                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        vec1[lidx[p]] -= x1 * lval[p];
                        p++;
                    }
                }
            }
            else if (x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec2[lidx[p]] -= x2 * lval[p];
                    p++;
                }
            }
        }

        return 0;
    }

    private void SolveLleft2(Rational[] vec1, int[]? nonz, Rational[] vec2)
    {
        int i, j, k, r;
        bool x1not0, x2not0;
        Rational x1, x2;
        int[] ridx = _lRidx;
        Rational[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;

        // SOPLEX_WITH_L_ROWS
        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x1 = vec1[r];
            x2 = vec2[r];
            x1not0 = x1.Sign != 0;
            x2not0 = x2.Sign != 0;

            if (x1not0 && x2not0)
            {
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_rowPerm[ridx[p]] < i);
                    vec1[ridx[p]] -= x1 * rval[p];
                    vec2[ridx[p]] -= x2 * rval[p];
                    p++;
                }
            }
            else if (x1not0)
            {
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_rowPerm[ridx[p]] < i);
                    vec1[ridx[p]] -= x1 * rval[p];
                    p++;
                }
            }
            else if (x2not0)
            {
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_rowPerm[ridx[p]] < i);
                    vec2[ridx[p]] -= x2 * rval[p];
                    p++;
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int SolveLleftForest(Rational[] vec, int[]? nonz)
    {
        int i, j, k, end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            if ((x = vec[lrow[i]]).Sign != 0)
            {
                if (TimeLimitReached())
                    return 0;

                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec[lidx[p]] -= x * lval[p];
                    p++;
                }
            }
        }

        return 0;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SolveLleft(Rational[] vec)
    {
        // SOPLEX_WITH_L_ROWS
        for (int i = _thedim - 1; i >= 0; --i)
        {
            int r = _lRorig[i];
            Rational x = vec[r];

            if (x.Sign != 0)
            {
                if (TimeLimitReached())
                    return;

                for (int k = _lRbeg[r]; k < _lRbeg[r + 1]; k++)
                {
                    int j = _lRidx[k];
                    Debug.Assert(_lRperm[j] < i);
                    vec[j] -= x * _lRval[k];
                }
            }
        }
    }

    private int SolveLleftEps(Rational[] vec, int[] nonz)
    {
        int i, j, k, n;
        int r;
        Rational x;
        int[] ridx = _lRidx;
        Rational[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;
        int nz = 0;

        n = 0;

        // SOPLEX_WITH_L_ROWS
        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x = vec[r];

            if (x.Sign != 0)
            {
                nonz[nz++] = r;
                n++;
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_rowPerm[ridx[p]] < i);
                    vec[ridx[p]] -= x * rval[p];
                    p++;
                }
            }
            else
                vec[r] = Rational.Zero;
        }

        return n;
    }

    private void SolveUpdateLeft(Rational[] vec)
    {
        int i, j, k, end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // Forest-Tomlin Updates

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            int p = k;
            x = Rational.Zero;

            for (j = lbeg[i + 1]; j > k; --j)
            {
                x += vec[lidx[p]] * lval[p];
                p++;
            }

            vec[lrow[i]] -= x;
        }
    }

    private void SolveUpdateLeft2(Rational[] vec1, Rational[] vec2)
    {
        int i, j, k, end;
        Rational x1, x2;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // Forest-Tomlin Updates

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            int p = k;
            x1 = Rational.Zero;
            x2 = Rational.Zero;

            for (j = lbeg[i + 1]; j > k; --j)
            {
                x1 += vec1[lidx[p]] * lval[p];
                x2 += vec2[lidx[p]] * lval[p];
                p++;
            }

            vec1[lrow[i]] -= x1;
            vec2[lrow[i]] -= x2;
        }
    }

    private int SolveUpdateLeft(Rational[] vec, int[] nonz, int n)
    {
        int i, j, k, end;
        Rational x, y;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates!

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            Debug.Assert(k >= 0 && k < _lVal.Length);
            int p = k;
            x = Rational.Zero;

            for (j = lbeg[i + 1]; j > k; --j)
            {
                Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                x += vec[lidx[p]] * lval[p];
                p++;
            }

            k = lrow[i];
            y = vec[k];

            if (y.Sign == 0)
            {
                y = -x;

                if (y.Sign != 0)
                {
                    nonz[n++] = k;
                    vec[k] = y;
                }
            }
            else
            {
                y -= x;
                vec[k] = y;
            }
        }

        return n;
    }

    protected void SolveLeft(Rational[] vec, Rational[] rhs)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUpdateLeft(rhs);
            SolveUleft(vec, rhs);
            SolveLleft(vec);
        }
        else
        {
            SolveUleft(vec, rhs);
            SolveLleftForest(vec, null);
            SolveLleft(vec);
        }
    }

    protected int SolveLeftEps(Rational[] vec, Rational[] rhs, int[] nonz)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUpdateLeft(rhs);
            SolveUleft(vec, rhs);
            return SolveLleftEps(vec, nonz);
        }

        SolveUleft(vec, rhs);
        SolveLleftForest(vec, nonz);
        return SolveLleftEps(vec, nonz);
    }

    protected int SolveLeft2(Rational[] vec1, int[]? nonz, Rational[] vec2, Rational[] rhs1, Rational[] rhs2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUpdateLeft2(rhs1, rhs2);
            SolveUleft2(vec1, rhs1, vec2, rhs2);
            SolveLleft2(vec1, nonz, vec2);
            return 0;
        }

        SolveUleft2(vec1, rhs1, vec2, rhs2);
        SolveLleft2forest(vec1, nonz, vec2);
        SolveLleft2(vec1, nonz, vec2);
        return 0;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int SolveUleft(Rational[] vec, int[] vecidx, Rational[] rhs, int[] rhsidx, int rhsn)
    {
        Rational x, y;
        int i, j, k, n, r, c;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] cperm = _colPerm;

        // move rhsidx to a heap
        for (i = 0; i < rhsn;)
            EnQueueMin(rhsidx, ref i, cperm[rhsidx[i]]);

        int[] ridx = _uRowIdx;
        Rational[] rval = _uRowVal;
        int[] rlen = _uRowLen;
        int[] rbeg = _uRowStart;

        n = 0;

        while (rhsn > 0)
        {
            i = DeQueueMin(rhsidx, ref rhsn);
            Debug.Assert(i >= 0 && i < _thedim);
            c = corig[i];
            Debug.Assert(c >= 0 && c < _thedim);
            x = rhs[c];
            rhs[c] = Rational.Zero;

            if (x.Sign != 0)
            {
                r = rorig[i];
                Debug.Assert(r >= 0 && r < _thedim);
                vecidx[n++] = r;
                x *= _diag[r];
                vec[r] = x;
                k = rbeg[r];
                Debug.Assert(k >= 0 && k < _uRowVal.Length);
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    j = ridx[p];
                    Debug.Assert(j >= 0 && j < _thedim);
                    y = rhs[j];

                    if (y.Sign == 0)
                    {
                        y = -x * rval[p++];

                        if (y.Sign != 0)
                        {
                            rhs[j] = y;
                            EnQueueMin(rhsidx, ref rhsn, cperm[j]);
                        }
                    }
                    else
                    {
                        y -= x * rval[p++];
                        rhs[j] = y;
                    }
                }
            }
        }

        return n;
    }

    private void SolveUleftNoNZ(Rational[] vec, Rational[] rhs, int[] rhsidx, int rhsn)
    {
        Rational x, y;
        int i, j, k, r, c;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] cperm = _colPerm;

        // move rhsidx to a heap
        for (i = 0; i < rhsn;)
            EnQueueMin(rhsidx, ref i, cperm[rhsidx[i]]);

        int[] ridx = _uRowIdx;
        Rational[] rval = _uRowVal;
        int[] rlen = _uRowLen;
        int[] rbeg = _uRowStart;

        while (rhsn > 0)
        {
            i = DeQueueMin(rhsidx, ref rhsn);
            Debug.Assert(i >= 0 && i < _thedim);
            c = corig[i];
            Debug.Assert(c >= 0 && c < _thedim);
            x = rhs[c];
            rhs[c] = Rational.Zero;

            if (x.Sign != 0)
            {
                r = rorig[i];
                Debug.Assert(r >= 0 && r < _thedim);
                x *= _diag[r];
                vec[r] = x;
                k = rbeg[r];
                Debug.Assert(k >= 0 && k < _uRowVal.Length);
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    j = ridx[p];
                    Debug.Assert(j >= 0 && j < _thedim);
                    y = rhs[j];

                    if (y.Sign == 0)
                    {
                        y = -x * rval[p++];

                        if (y.Sign != 0)
                        {
                            rhs[j] = y;
                            EnQueueMin(rhsidx, ref rhsn, cperm[j]);
                        }
                    }
                    else
                    {
                        y -= x * rval[p++];
                        rhs[j] = y;
                    }
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int SolveLleftForest(Rational[] vec, int[] nonz, int n)
    {
        int i, j, k, end;
        Rational x, y;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            Debug.Assert(i >= 0 && i < _lVal.Length);

            if ((x = vec[lrow[i]]).Sign != 0)
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lVal.Length);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    int m = lidx[p];
                    Debug.Assert(m >= 0 && m < _thedim);
                    y = vec[m];

                    if (y.Sign == 0)
                    {
                        y = -x * lval[p++];

                        if (y.Sign != 0)
                        {
                            vec[m] = y;
                            nonz[n++] = m;
                        }
                    }
                    else
                    {
                        // sic: the C++ code does not store the updated value here
                        y -= x * lval[p++];
                    }
                }
            }
        }

        return n;
    }

    private void SolveLleftForestNoNZ(Rational[] vec)
    {
        int i, j, k, end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            if ((x = vec[lrow[i]]).Sign != 0)
            {
                Debug.Assert(i >= 0 && i < _lVal.Length);
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lVal.Length);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    vec[lidx[p]] -= x * lval[p];
                    p++;
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int SolveLleft(Rational[] vec, int[] nonz, int rn)
    {
        int i, j, k, n;
        int r;
        Rational x, y;
        int[] ridx = _lRidx;
        Rational[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;
        int[] rperm = _lRperm;

        n = 0;

        // SOPLEX_WITH_L_ROWS: move rhsidx to a heap
        for (i = 0; i < rn;)
            EnQueueMax(nonz, ref i, rperm[nonz[i]]);

        int last = _thedim;

        while (rn > 0)
        {
            i = DeQueueMax(nonz, ref rn);
            r = rorig[i];
            x = vec[r];

            if (x.Sign != 0)
            {
                nonz[--last] = r;
                n++;
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_lRperm[ridx[p]] < i);
                    int m = ridx[p];
                    y = vec[m];

                    if (y.Sign == 0)
                    {
                        y = -x * rval[p++];

                        if (y.Sign != 0)
                        {
                            vec[m] = y;
                            EnQueueMax(nonz, ref rn, rperm[m]);
                        }
                    }
                    else
                    {
                        y -= x * rval[p++];
                        vec[m] = y;
                    }
                }
            }
            else
                vec[r] = Rational.Zero;
        }

        for (i = 0; i < n; ++i)
            nonz[i] = nonz[last++];

        return n;
    }

    private void SolveLleftNoNZ(Rational[] vec)
    {
        int i, j, k;
        int r;
        Rational x;
        int[] ridx = _lRidx;
        Rational[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;

        // SOPLEX_WITH_L_ROWS
        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x = vec[r];

            if (x.Sign != 0)
            {
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
                    Debug.Assert(_lRperm[ridx[p]] < i);
                    vec[ridx[p]] -= x * rval[p];
                    p++;
                }
            }
        }
    }

    // -------------------------------------------------------------------------------------------
    // Sparse solves (vSolve*)
    // -------------------------------------------------------------------------------------------

    private int VSolveLright(Rational[] vec, int[] ridx, int rn)
    {
        int i, j, k, n;
        int end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            x = vec[lrow[i]];

            if (x.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    ridx[rn] = n = lidx[p];
                    rn += vec[n].Sign == 0 ? 1 : 0;
                    vec[n] -= x * lval[p++];
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                x = Rational.Zero;
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    x += vec[lidx[p]] * lval[p];
                    p++;
                }

                ridx[rn] = j = lrow[i];
                rn += vec[j].Sign == 0 ? 1 : 0;
                vec[j] -= x;
            }
        }

        return rn;
    }

    private void VSolveLright2(Rational[] vec, int[] ridx, ref int rnptr, Rational[] vec2, int[] ridx2, ref int rn2ptr)
    {
        int i, j, k, n;
        int end;
        Rational x, y, x2, y2;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;
        int rn = rnptr;
        int rn2 = rn2ptr;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            j = lrow[i];
            x2 = vec2[j];
            x = vec[j];

            if (x.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                if (x2.Sign != 0)
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx[rn] = ridx2[rn2] = n = lidx[p];
                        y = vec[n];
                        y2 = vec2[n];
                        rn += y.Sign == 0 ? 1 : 0;
                        rn2 += y2.Sign == 0 ? 1 : 0;
                        y -= x * lval[p];
                        y2 -= x2 * lval[p++];
                        vec[n] = y;
                        vec2[n] = y2;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx[rn] = n = lidx[p];
                        y = vec[n];
                        rn += y.Sign == 0 ? 1 : 0;
                        y -= x * lval[p++];
                        vec[n] = y;
                    }
                }
            }
            else if (x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    ridx2[rn2] = n = lidx[p];
                    y2 = vec2[n];
                    rn2 += y2.Sign == 0 ? 1 : 0;
                    y2 -= x2 * lval[p++];
                    vec2[n] = y2;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                x = x2 = Rational.Zero;
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    x += vec[lidx[p]] * lval[p];
                    x2 += vec2[lidx[p]] * lval[p];
                    p++;
                }

                ridx[rn] = ridx2[rn2] = j = lrow[i];
                rn += vec[j].Sign == 0 ? 1 : 0;
                rn2 += vec2[j].Sign == 0 ? 1 : 0;
                vec[j] -= x;
                vec2[j] -= x2;
            }
        }

        rnptr = rn;
        rn2ptr = rn2;
    }

    private void VSolveLright3(Rational[] vec, int[] ridx, ref int rnptr, Rational[] vec2, int[] ridx2, ref int rn2ptr,
        Rational[] vec3, int[] ridx3, ref int rn3ptr)
    {
        int i, j, k, n;
        int end;
        Rational x, y, x2, y2, x3, y3;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;
        int rn = rnptr;
        int rn2 = rn2ptr;
        int rn3 = rn3ptr;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            j = lrow[i];
            x3 = vec3[j];
            x2 = vec2[j];
            x = vec[j];

            if (x.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                if (x2.Sign != 0)
                {
                    if (x3.Sign != 0)
                    {
                        for (j = lbeg[i + 1]; j > k; --j)
                        {
                            Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                            ridx[rn] = ridx2[rn2] = ridx3[rn3] = n = lidx[p];
                            y = vec[n];
                            y2 = vec2[n];
                            y3 = vec3[n];
                            rn += y.Sign == 0 ? 1 : 0;
                            rn2 += y2.Sign == 0 ? 1 : 0;
                            rn3 += y3.Sign == 0 ? 1 : 0;
                            y -= x * lval[p];
                            y2 -= x2 * lval[p];
                            y3 -= x3 * lval[p++];
                            vec[n] = y;
                            vec2[n] = y2;
                            vec3[n] = y3;
                        }
                    }
                    else
                    {
                        for (j = lbeg[i + 1]; j > k; --j)
                        {
                            Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                            ridx[rn] = ridx2[rn2] = n = lidx[p];
                            y = vec[n];
                            y2 = vec2[n];
                            rn += y.Sign == 0 ? 1 : 0;
                            rn2 += y2.Sign == 0 ? 1 : 0;
                            y -= x * lval[p];
                            y2 -= x2 * lval[p++];
                            vec[n] = y;
                            vec2[n] = y2;
                        }
                    }
                }
                else if (x3.Sign != 0)
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx[rn] = ridx3[rn3] = n = lidx[p];
                        y = vec[n];
                        y3 = vec3[n];
                        rn += y.Sign == 0 ? 1 : 0;
                        rn3 += y3.Sign == 0 ? 1 : 0;
                        y -= x * lval[p];
                        y3 -= x3 * lval[p++];
                        vec[n] = y;
                        vec3[n] = y3;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx[rn] = n = lidx[p];
                        y = vec[n];
                        rn += y.Sign == 0 ? 1 : 0;
                        y -= x * lval[p++];
                        vec[n] = y;
                    }
                }
            }
            else if (x2.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                if (x3.Sign != 0)
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx2[rn2] = ridx3[rn3] = n = lidx[p];
                        y2 = vec2[n];
                        y3 = vec3[n];
                        rn2 += y2.Sign == 0 ? 1 : 0;
                        rn3 += y3.Sign == 0 ? 1 : 0;
                        y2 -= x2 * lval[p];
                        y3 -= x3 * lval[p++];
                        vec2[n] = y2;
                        vec3[n] = y3;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                        ridx2[rn2] = n = lidx[p];
                        y2 = vec2[n];
                        rn2 += y2.Sign == 0 ? 1 : 0;
                        y2 -= x2 * lval[p++];
                        vec2[n] = y2;
                    }
                }
            }
            else if (x3.Sign != 0)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    ridx3[rn3] = n = lidx[p];
                    y3 = vec3[n];
                    rn3 += y3.Sign == 0 ? 1 : 0;
                    y3 -= x3 * lval[p++];
                    vec3[n] = y3;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                x = x2 = x3 = Rational.Zero;
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    x += vec[lidx[p]] * lval[p];
                    x2 += vec2[lidx[p]] * lval[p];
                    x3 += vec3[lidx[p]] * lval[p];
                    p++;
                }

                ridx[rn] = ridx2[rn2] = ridx3[rn3] = j = lrow[i];
                rn += vec[j].Sign == 0 ? 1 : 0;
                rn2 += vec2[j].Sign == 0 ? 1 : 0;
                rn3 += vec3[j].Sign == 0 ? 1 : 0;
                vec[j] -= x;
                vec2[j] -= x2;
                vec3[j] -= x3;
            }
        }

        rnptr = rn;
        rn2ptr = rn2;
        rn3ptr = rn3;
    }

    private int VSolveUright(Rational[] vec, int[] vidx, Rational[] rhs, int[] ridx, int rn)
    {
        int i, j, k, r, c, n;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] rperm = _rowPerm;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        Rational x, y;

        n = 0;

        while (rn > 0)
        {
            // Find nonzero with highest permuted row index and setup i and r
            i = DeQueueMax(ridx, ref rn);
            Debug.Assert(i >= 0 && i < _thedim);
            r = rorig[i];
            Debug.Assert(r >= 0 && r < _thedim);

            x = _diag[r] * rhs[r];
            rhs[r] = Rational.Zero;

            if (x.Sign != 0)
            {
                c = corig[i];
                Debug.Assert(c >= 0 && c < _thedim);
                vidx[n++] = c;
                vec[c] = x;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    Debug.Assert(cidx[p] >= 0 && cidx[p] < _thedim);
                    k = cidx[p];
                    Debug.Assert(k >= 0 && k < _thedim);
                    y = rhs[k];

                    if (y.Sign == 0)
                    {
                        y = -x * cval[p++];

                        if (y.Sign != 0)
                        {
                            rhs[k] = y;
                            EnQueueMax(ridx, ref rn, rperm[k]);
                        }
                    }
                    else
                    {
                        y -= x * cval[p++];
                        rhs[k] = y;
                    }
                }

                if (rn > i * VerySparseFactor4Right)
                {
                    // continue with dense case
                    for (i = ridx[0]; i >= 0; --i)
                    {
                        r = rorig[i];
                        Debug.Assert(r >= 0 && r < _thedim);
                        x = _diag[r] * rhs[r];
                        rhs[r] = Rational.Zero;

                        if (x.Sign != 0)
                        {
                            c = corig[i];
                            Debug.Assert(c >= 0 && c < _thedim);
                            vidx[n++] = c;
                            vec[c] = x;
                            int q = cbeg[c];
                            j = clen[c];

                            while (j-- > 0)
                            {
                                Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                                rhs[cidx[q]] -= x * cval[q];
                                q++;
                            }
                        }
                    }

                    break;
                }
            }
        }

        return n;
    }

    private void VSolveUrightNoNZ(Rational[] vec, Rational[] rhs, int[] ridx, int rn)
    {
        int i, j, k, r, c;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] rperm = _rowPerm;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        Rational x, y;

        while (rn > 0)
        {
            if (rn > ridx[0] * VerySparseFactor4Right)
            {
                // continue with dense case
                for (i = ridx[0]; i >= 0; --i)
                {
                    Debug.Assert(i >= 0 && i < _thedim);
                    r = rorig[i];
                    Debug.Assert(r >= 0 && r < _thedim);
                    x = _diag[r] * rhs[r];
                    rhs[r] = Rational.Zero;

                    if (x.Sign != 0)
                    {
                        c = corig[i];
                        vec[c] = x;
                        int q = cbeg[c];
                        j = clen[c];

                        while (j-- > 0)
                        {
                            Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                            rhs[cidx[q]] -= x * cval[q];
                            q++;
                        }
                    }
                }

                break;
            }

            // Find nonzero with highest permuted row index and setup i and r
            i = DeQueueMax(ridx, ref rn);
            Debug.Assert(i >= 0 && i < _thedim);
            r = rorig[i];
            Debug.Assert(r >= 0 && r < _thedim);

            x = _diag[r] * rhs[r];
            rhs[r] = Rational.Zero;

            if (x.Sign != 0)
            {
                c = corig[i];
                vec[c] = x;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    k = cidx[p];
                    Debug.Assert(k >= 0 && k < _thedim);
                    y = rhs[k];

                    if (y.Sign == 0)
                    {
                        y = -x * cval[p++];

                        if (y.Sign != 0)
                        {
                            rhs[k] = y;
                            EnQueueMax(ridx, ref rn, rperm[k]);
                        }
                    }
                    else
                    {
                        y -= x * cval[p++];
                        rhs[k] = y;
                    }
                }
            }
        }
    }

    private int VSolveUright2(Rational[] vec, int[] vidx, Rational[] rhs, int[] ridx, int rn,
        Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2)
    {
        int i, j, k, r, c, n;
        int[] rorig = _rowOrig;
        int[] corig = _colOrig;
        int[] rperm = _rowPerm;
        int[] cidx = _uColIdx;
        Rational[] cval = _uColVal;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;
        Rational x, y, x2, y2;

        n = 0;

        while (rn + rn2 > 0)
        {
            // Find nonzero with highest permuted row index and setup i and r
            if (rn <= 0)
                i = DeQueueMax(ridx2, ref rn2);
            else if (rn2 <= 0)
                i = DeQueueMax(ridx, ref rn);
            else if (ridx2[0] > ridx[0])
                i = DeQueueMax(ridx2, ref rn2);
            else if (ridx2[0] < ridx[0])
                i = DeQueueMax(ridx, ref rn);
            else
            {
                DeQueueMax(ridx, ref rn);
                i = DeQueueMax(ridx2, ref rn2);
            }

            Debug.Assert(i >= 0 && i < _thedim);

            r = rorig[i];
            Debug.Assert(r >= 0 && r < _thedim);

            x = _diag[r] * rhs[r];
            x2 = _diag[r] * rhs2[r];
            rhs[r] = Rational.Zero;
            rhs2[r] = Rational.Zero;

            if (x.Sign != 0)
            {
                c = corig[i];
                vidx[n++] = c;
                vec[c] = x;
                vec2[c] = x2;
                int p = cbeg[c];
                j = clen[c];

                if (x2.Sign != 0)
                {
                    while (j-- > 0)
                    {
                        k = cidx[p];
                        Debug.Assert(k >= 0 && k < _thedim);
                        y2 = rhs2[k];

                        if (y2.Sign == 0)
                        {
                            y2 = -x2 * cval[p];

                            if (y2.Sign != 0)
                            {
                                rhs2[k] = y2;
                                EnQueueMax(ridx2, ref rn2, rperm[k]);
                            }
                        }
                        else
                        {
                            y2 -= x2 * cval[p];
                            rhs2[k] = y2;
                        }

                        y = rhs[k];

                        if (y.Sign == 0)
                        {
                            y = -x * cval[p++];

                            if (y.Sign != 0)
                            {
                                rhs[k] = y;
                                EnQueueMax(ridx, ref rn, rperm[k]);
                            }
                        }
                        else
                        {
                            y -= x * cval[p++];
                            rhs[k] = y;
                        }
                    }
                }
                else
                {
                    while (j-- > 0)
                    {
                        k = cidx[p];
                        Debug.Assert(k >= 0 && k < _thedim);
                        y = rhs[k];

                        if (y.Sign == 0)
                        {
                            y = -x * cval[p++];

                            if (y.Sign != 0)
                            {
                                rhs[k] = y;
                                EnQueueMax(ridx, ref rn, rperm[k]);
                            }
                        }
                        else
                        {
                            y -= x * cval[p++];
                            rhs[k] = y;
                        }
                    }
                }
            }
            else if (x2.Sign != 0)
            {
                c = corig[i];
                Debug.Assert(c >= 0 && c < _thedim);
                vec2[c] = x2;
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    k = cidx[p];
                    Debug.Assert(k >= 0 && k < _thedim);
                    y2 = rhs2[k];

                    if (y2.Sign == 0)
                    {
                        y2 = -x2 * cval[p++];

                        if (y2.Sign != 0)
                        {
                            rhs2[k] = y2;
                            EnQueueMax(ridx2, ref rn2, rperm[k]);
                        }
                    }
                    else
                    {
                        y2 -= x2 * cval[p++];
                        rhs2[k] = y2;
                    }
                }
            }

            if (rn + rn2 > i * VerySparseFactor4Right)
            {
                // continue with dense case
                if (ridx[0] > ridx2[0])
                    i = ridx[0];
                else
                    i = ridx2[0];

                for (; i >= 0; --i)
                {
                    Debug.Assert(i < _thedim);
                    r = rorig[i];
                    Debug.Assert(r >= 0 && r < _thedim);
                    x = _diag[r] * rhs[r];
                    x2 = _diag[r] * rhs2[r];
                    rhs[r] = Rational.Zero;
                    rhs2[r] = Rational.Zero;

                    if (x2.Sign != 0)
                    {
                        c = corig[i];
                        Debug.Assert(c >= 0 && c < _thedim);
                        vec2[c] = x2;
                        int q = cbeg[c];
                        j = clen[c];

                        if (x.Sign != 0)
                        {
                            vidx[n++] = c;
                            vec[c] = x;

                            while (j-- > 0)
                            {
                                Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                                rhs[cidx[q]] -= x * cval[q];
                                rhs2[cidx[q]] -= x2 * cval[q];
                                q++;
                            }
                        }
                        else
                        {
                            while (j-- > 0)
                            {
                                Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                                rhs2[cidx[q]] -= x2 * cval[q];
                                q++;
                            }
                        }
                    }
                    else if (x.Sign != 0)
                    {
                        c = corig[i];
                        Debug.Assert(c >= 0 && c < _thedim);
                        vidx[n++] = c;
                        vec[c] = x;
                        int q = cbeg[c];
                        j = clen[c];

                        while (j-- > 0)
                        {
                            Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                            rhs[cidx[q]] -= x * cval[q];
                            q++;
                        }
                    }
                }

                break;
            }
        }

        return n;
    }

    private int VSolveUpdateRight(Rational[] vec, int[] ridx, int n)
    {
        int i, j, k;
        int end;
        Rational x, y;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            Debug.Assert(i >= 0 && i < _thedim);
            x = vec[lrow[i]];

            if (x.Sign != 0)
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lVal.Length);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    int m = ridx[n] = lidx[p];
                    Debug.Assert(m >= 0 && m < _thedim);
                    y = vec[m];
                    n += y.Sign == 0 ? 1 : 0;
                    y = y - x * lval[p++];
                    vec[m] = y;
                }
            }
        }

        return n;
    }

    private void VSolveUpdateRightNoNZ(Rational[] vec)
    {
        int i, j, k;
        int end;
        Rational x;
        Rational[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            Debug.Assert(i >= 0 && i < _thedim);

            if ((x = vec[lrow[i]]).Sign != 0)
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lVal.Length);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    Debug.Assert(lidx[p] >= 0 && lidx[p] < _thedim);
                    vec[lidx[p]] -= x * lval[p];
                    p++;
                }
            }
        }
    }

    /// <summary>turns the index list of the nonzeros of rhs into a heap (removing zeros), optionally storing the
    /// nonzeros in forest; returns the new number of nonzeros</summary>
    private int MakeRightHeap(Rational[] rhs, int[] ridx, int rn, Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        int i, j, k;
        Rational x;
        int[] rperm = _rowPerm;

        if (forest != null)
        {
            int it = 0;

            for (i = j = 0; i < rn; ++i)
            {
                k = ridx[i];
                Debug.Assert(k >= 0 && k < _thedim);
                x = rhs[k];

                if (x.Sign != 0)
                {
                    EnQueueMax(ridx, ref j, rperm[forestIdx![it++] = k]);
                    forest[k] = x;
                }
                else
                    rhs[k] = Rational.Zero;
            }

            forestNum = rn = j;
        }
        else
        {
            for (i = j = 0; i < rn; ++i)
            {
                k = ridx[i];
                Debug.Assert(k >= 0 && k < _thedim);
                x = rhs[k];

                if (x.Sign != 0)
                    EnQueueMax(ridx, ref j, rperm[k]);
                else
                    rhs[k] = Rational.Zero;
            }

            rn = j;
        }

        return rn;
    }

    /// <summary>prepares the heap of a secondary right hand side. Note: the C++ code enqueues the zero entries and
    /// clears the nonzero ones (inverted test compared to the floating-point version); this is kept.</summary>
    private int MakeRightHeapSecondary(Rational[] rhs2, int[] ridx2, int rn2)
    {
        if (rn2 > _thedim * VerySparseFactor4Right)
        {
            ridx2[0] = _thedim - 1;
        }
        else
        {
            int i, j, k;
            Rational x;
            int[] rperm = _rowPerm;

            for (i = j = 0; i < rn2; ++i)
            {
                k = ridx2[i];
                Debug.Assert(k >= 0 && k < _thedim);
                x = rhs2[k];

                if (x.Sign == 0) // sic
                    EnQueueMax(ridx2, ref j, rperm[k]);
                else
                    rhs2[k] = Rational.Zero;
            }

            rn2 = j;
        }

        return rn2;
    }

    protected int VSolveRight4update(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn,
        Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        rn = VSolveLright(rhs, ridx, rn);

        // turn index list into a heap
        rn = MakeRightHeap(rhs, ridx, rn, forest, ref forestNum, forestIdx);

        rn = VSolveUright(vec, idx, rhs, ridx, rn);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            rn = VSolveUpdateRight(vec, idx, rn);

        return rn;
    }

    protected int VSolveRight4update2(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn,
        Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2, Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright2(rhs, ridx, ref rn, rhs2, ridx2, ref rn2);

        // turn index list into a heap
        rn = MakeRightHeap(rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = MakeRightHeapSecondary(rhs2, ridx2, rn2);

        rn = VSolveUright(vec, idx, rhs, ridx, rn);
        VSolveUrightNoNZ(vec2, rhs2, ridx2, rn2);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn);
            VSolveUpdateRightNoNZ(vec2);
        }

        return rn;
    }

    protected int VSolveRight4update3(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn,
        Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2,
        Rational[] vec3, Rational[] rhs3, int[] ridx3, int rn3,
        Rational[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright3(rhs, ridx, ref rn, rhs2, ridx2, ref rn2, rhs3, ridx3, ref rn3);

        Debug.Assert(rn >= 0 && rn <= _thedim);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);
        Debug.Assert(rn3 >= 0 && rn3 <= _thedim);

        // turn index list into a heap
        rn = MakeRightHeap(rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = MakeRightHeapSecondary(rhs2, ridx2, rn2);
        rn3 = MakeRightHeapSecondary(rhs3, ridx3, rn3);

        rn = VSolveUright(vec, idx, rhs, ridx, rn);
        VSolveUrightNoNZ(vec2, rhs2, ridx2, rn2);
        VSolveUrightNoNZ(vec3, rhs3, ridx3, rn3);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn);
            VSolveUpdateRightNoNZ(vec2);
            VSolveUpdateRightNoNZ(vec3);
        }

        return rn;
    }

    protected void VSolveRightNoNZ(Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2)
    {
        rn2 = VSolveLright(rhs2, ridx2, rn2);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);

        rn2 = MakeRightHeapSecondary(rhs2, ridx2, rn2);

        VSolveUrightNoNZ(vec2, rhs2, ridx2, rn2);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            VSolveUpdateRightNoNZ(vec2);
    }

    protected int VSolveLeft(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(rhs, ridx, rn);
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
        }
        else
        {
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(vec, idx, rn);
        }

        return SolveLleft(vec, idx, rn);
    }

    protected int VSolveLeft2(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn,
        Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(rhs, ridx, rn);
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(rhs2, ridx2, rn2);
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
        }
        else
        {
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(vec, idx, rn);
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
        }

        rn = SolveLleft(vec, idx, rn);
        SolveLleftNoNZ(vec2);

        return rn;
    }

    protected int VSolveLeft3(Rational[] vec, int[] idx, Rational[] rhs, int[] ridx, int rn,
        Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2,
        Rational[] vec3, Rational[] rhs3, int[] ridx3, int rn3)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(rhs, ridx, rn);
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(rhs2, ridx2, rn2);
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
            rn3 = SolveUpdateLeft(rhs3, ridx3, rn3);
            SolveUleftNoNZ(vec3, rhs3, ridx3, rn3);
        }
        else
        {
            rn = SolveUleft(vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(vec, idx, rn);
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
            SolveUleftNoNZ(vec3, rhs3, ridx3, rn3);
            SolveLleftForestNoNZ(vec3);
        }

        rn = SolveLleft(vec, idx, rn);
        SolveLleftNoNZ(vec2);
        SolveLleftNoNZ(vec3);

        return rn;
    }

    protected void VSolveLeftNoNZ(Rational[] vec2, Rational[] rhs2, int[] ridx2, int rn2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn2 = SolveUpdateLeft(rhs2, ridx2, rn2);
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
        }
        else
        {
            SolveUleftNoNZ(vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
        }

        SolveLleftNoNZ(vec2);
    }
}
