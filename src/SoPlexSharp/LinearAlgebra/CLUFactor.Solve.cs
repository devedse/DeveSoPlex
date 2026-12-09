// Port of clufactor.hpp (SoPlex 9.0.0), part 2: forward/backward substitutions.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class CLUFactor<R>
{
    // ===========================================================================================
    // Right solves with U
    // ===========================================================================================

    private void SolveUright(R[] wrk, R[] vec)
    {
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R[] diag = _diag;

        for (int i = _thedim - 1; i >= 0; i--)
        {
            int r = rorig[i];
            int c = corig[i];
            R x = wrk[c] = diag[r] * vec[r];

            vec[r] = R.Zero;

            if (x != R.Zero)
            {
                int end = cbeg[c] + clen[c];
                for (int j = cbeg[c]; j < end; j++)
                    vec[cidx[j]] -= x * cval[j];
            }
        }
    }

    private int SolveUrightEps(R[] vec, int[] nonz, R eps, R[] rhs)
    {
        int i, j, r, c, n;
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R x;

        n = 0;

        for (i = _thedim - 1; i >= 0; --i)
        {
            r = rorig[i];
            x = _diag[r] * rhs[r];

            if (Spx.IsNotZero(x, eps))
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

    private void SolveUright2(R[] pWork1, R[] vec1, R[] pWork2, R[] vec2)
    {
        int i, j, r, c;
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R x1, x2;

        for (i = _thedim - 1; i >= 0; --i)
        {
            r = rorig[i];
            c = corig[i];
            pWork1[c] = x1 = _diag[r] * vec1[r];
            pWork2[c] = x2 = _diag[r] * vec2[r];
            vec1[r] = vec2[r] = R.Zero;

            if (x1 != R.Zero && x2 != R.Zero)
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
            else if (x1 != R.Zero)
            {
                int p = cbeg[c];
                j = clen[c];

                while (j-- > 0)
                {
                    vec1[cidx[p]] -= x1 * cval[p];
                    p++;
                }
            }
            else if (x2 != R.Zero)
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

    private int SolveUright2eps(R[] pWork1, R[] vec1, R[] pWork2, R[] vec2, int[] nonz, R eps)
    {
        int i, j, r, c, n;
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        bool notzero1, notzero2;
        R x1, x2;
        int nz = 0;

        n = 0;

        for (i = _thedim - 1; i >= 0; --i)
        {
            c = corig[i];
            r = rorig[i];
            pWork1[c] = x1 = _diag[r] * vec1[r];
            pWork2[c] = x2 = _diag[r] * vec2[r];
            vec1[r] = vec2[r] = R.Zero;
            notzero1 = Spx.IsNotZero(x1, eps);
            notzero2 = Spx.IsNotZero(x2, eps);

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
                pWork2[c] = R.Zero;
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
                pWork1[c] = R.Zero;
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
                pWork1[c] = R.Zero;
                pWork2[c] = R.Zero;
            }
        }

        return n;
    }

    // ===========================================================================================
    // Right solves with L
    // ===========================================================================================

    protected void SolveLright(R[] vec)
    {
        int i, j, k;
        int end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            if ((x = vec[lrow[i]]) != R.Zero)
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

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                k = lbeg[i];
                int p = k;
                var tmp = new StableSum<R>(-vec[lrow[i]]);

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    tmp.Add(vec[lidx[p]] * lval[p]);
                    p++;
                }

                vec[lrow[i]] = -tmp.Value;
            }
        }
    }

    private void SolveLright2(R[] vec1, R[] vec2)
    {
        int i, j, k;
        int end;
        R x2;
        R x1;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            x1 = vec1[lrow[i]];
            x2 = vec2[lrow[i]];

            if (x1 != R.Zero && x2 != R.Zero)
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
            else if (x1 != R.Zero)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    p++;
                }
            }
            else if (x2 != R.Zero)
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
                k = lbeg[i];
                int p = k;
                var tmp1 = new StableSum<R>(-vec1[lrow[i]]);
                var tmp2 = new StableSum<R>(-vec2[lrow[i]]);

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    tmp1.Add(vec1[lidx[p]] * lval[p]);
                    tmp2.Add(vec2[lidx[p]] * lval[p]);
                    p++;
                }

                vec1[lrow[i]] = -tmp1.Value;
                vec2[lrow[i]] = -tmp2.Value;
            }
        }
    }

    private void SolveUpdateRight(R[] vec)
    {
        int i, j, k;
        int end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            if ((x = vec[lrow[i]]) != R.Zero)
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

    private void SolveUpdateRight2(R[] vec1, R[] vec2)
    {
        int i, j, k;
        int end;
        R x1, x2;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            x1 = vec1[lrow[i]];
            x2 = vec2[lrow[i]];

            if (x1 != R.Zero && x2 != R.Zero)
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
            else if (x1 != R.Zero)
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    vec1[lidx[p]] -= x1 * lval[p];
                    p++;
                }
            }
            else if (x2 != R.Zero)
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

    protected int SolveRight4update(R[] vec, int[] nonz, R eps, R[] rhs, R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        SolveLright(rhs);

        if (forest != null)
        {
            int n = 0;

            for (int i = 0; i < _thedim; i++)
            {
                forestIdx![n] = i;
                forest[i] = rhs[i];
                n += rhs[i] != R.Zero ? 1 : 0;
            }

            forestNum = n;
        }

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUright(vec, rhs);
            SolveUpdateRight(vec);
            return 0;
        }

        return SolveUrightEps(vec, nonz, eps, rhs);
    }

    protected void SolveRight(R[] vec, R[] rhs)
    {
        SolveLright(rhs);
        SolveUright(vec, rhs);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            SolveUpdateRight(vec);
    }

    protected int SolveRight2update(R[] vec1, R[] vec2, R[] rhs1, R[] rhs2, int[] nonz, R eps,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        SolveLright2(rhs1, rhs2);

        if (forest != null)
        {
            int n = 0;

            for (int i = 0; i < _thedim; i++)
            {
                forestIdx![n] = i;
                forest[i] = rhs1[i];
                n += rhs1[i] != R.Zero ? 1 : 0;
            }

            forestNum = n;
        }

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUright2(vec1, rhs1, vec2, rhs2);
            SolveUpdateRight2(vec1, vec2);
            return 0;
        }

        return SolveUright2eps(vec1, rhs1, vec2, rhs2, nonz, eps);
    }

    protected void SolveRight2(R[] vec1, R[] vec2, R[] rhs1, R[] rhs2)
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

    // ===========================================================================================
    // Left solves
    // ===========================================================================================

    [Conditional("DEBUG")]
    private void DebugCheckHugeValue(string prefix, R value)
    {
        if (R.Abs(value) >= Num<R>.From(1e40) && _hugeValues < 3)
        {
            _hugeValues++;
            OStream.Cout.Write(prefix).Write(" Huge value during triangular solve: ").Write(value).Endl();

            if (_hugeValues >= 3)
                OStream.Cout.Write("Skipping further warnings of this type during current solve.").Endl();
        }
    }

    private void SolveUleft(R[] pWork, R[] vec)
    {
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] ridx = _uRowIdx, rlen = _uRowLen, rbeg = _uRowStart;
        R[] rval = _uRowVal;

        for (int i = 0; i < _thedim; ++i)
        {
            int c = corig[i];
            int r = rorig[i];

            Debug.Assert(c >= 0 && r >= 0);

            R x = vec[c];

            vec[c] = R.Zero;

            if (x != R.Zero)
            {
                DebugCheckHugeValue("WSOLVE01", x);
                DebugCheckHugeValue("WSOLVE02", _diag[r]);
                x *= _diag[r];
                pWork[r] = x;

                int end = rbeg[r] + rlen[r];

                for (int m = rbeg[r]; m < end; m++)
                {
                    vec[ridx[m]] -= x * rval[m];
                    DebugCheckHugeValue("WSOLVE03", vec[ridx[m]]);
                }
            }
        }
    }

    private void SolveUleft2(R[] pWork1, R[] vec1, R[] pWork2, R[] vec2)
    {
        R x1;
        R x2;
        int i, k, r, c;
        int[] rorig = _rowOrig, corig = _colOrig;
        int[] ridx = _uRowIdx, rlen = _uRowLen, rbeg = _uRowStart;
        R[] rval = _uRowVal;

        for (i = 0; i < _thedim; ++i)
        {
            c = corig[i];
            r = rorig[i];
            x1 = vec1[c];
            x2 = vec2[c];

            if (x1 != R.Zero && x2 != R.Zero)
            {
                DebugCheckHugeValue("WSOLVE04", x1);
                DebugCheckHugeValue("WSOLVE05", x2);
                DebugCheckHugeValue("WSOLVE06", _diag[r]);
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
                    DebugCheckHugeValue("WSOLVE07", vec1[ridx[p]]);
                    DebugCheckHugeValue("WSOLVE08", vec2[ridx[p]]);
                    p++;
                }
            }
            else if (x1 != R.Zero)
            {
                DebugCheckHugeValue("WSOLVE09", x1);
                DebugCheckHugeValue("WSOLVE10", _diag[r]);
                x1 *= _diag[r];
                pWork1[r] = x1;
                k = rbeg[r];
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    vec1[ridx[p]] -= x1 * rval[p];
                    DebugCheckHugeValue("WSOLVE11", vec1[ridx[p]]);
                    p++;
                }
            }
            else if (x2 != R.Zero)
            {
                DebugCheckHugeValue("WSOLVE12", x2);
                DebugCheckHugeValue("WSOLVE13", _diag[r]);
                x2 *= _diag[r];
                pWork2[r] = x2;
                k = rbeg[r];
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    vec2[ridx[p]] -= x2 * rval[p];
                    DebugCheckHugeValue("WSOLVE14", vec2[ridx[p]]);
                    p++;
                }
            }
        }
    }

    private int SolveLleft2forest(R[] vec1, int[]? nonz, R[] vec2, R eps)
    {
        int i;
        int j;
        int k;
        int end;
        R x1, x2;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            j = lrow[i];
            x1 = vec1[j];
            x2 = vec2[j];

            if (x1 != R.Zero)
            {
                if (x2 != R.Zero)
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
            else if (x2 != R.Zero)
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

    private void SolveLleft2(R[] vec1, int[]? nonz, R[] vec2, R eps)
    {
        int i, j, k, r;
        bool x1not0, x2not0;
        R x1, x2;
        int[] ridx = _lRidx;
        R[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;

        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x1 = vec1[r];
            x2 = vec2[r];
            x1not0 = x1 != R.Zero;
            x2not0 = x2 != R.Zero;

            if (x1not0 && x2not0)
            {
                k = rbeg[r];
                j = rbeg[r + 1] - k;
                int p = k;

                while (j-- > 0)
                {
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
                    vec2[ridx[p]] -= x2 * rval[p];
                    p++;
                }
            }
        }
    }

    private int SolveLleftForest(R[] vec, int[]? nonz, R eps)
    {
        int i, j, k, end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            if ((x = vec[lrow[i]]) != R.Zero)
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

        return 0;
    }

    private void SolveLleft(R[] vec)
    {
        int[] lrorig = _lRorig, lrbeg = _lRbeg, lridx = _lRidx;
        R[] lrval = _lRval;

        for (int i = _thedim - 1; i >= 0; --i)
        {
            int r = lrorig[i];
            R x = vec[r];

            if (x != R.Zero)
            {
                int end = lrbeg[r + 1];
                for (int k = lrbeg[r]; k < end; k++)
                {
                    int j = lridx[k];
                    Debug.Assert(_lRperm[j] < i);
                    vec[j] -= x * lrval[k];
                }
            }
        }
    }

    private int SolveLleftEps(R[] vec, int[] nonz, R eps)
    {
        int i, j, k, n;
        int r;
        R x;
        int[] ridx = _lRidx;
        R[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;
        int nz = 0;

        n = 0;

        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x = vec[r];

            if (Spx.IsNotZero(x, eps))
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
                vec[r] = R.Zero;
        }

        return n;
    }

    private void SolveUpdateLeft(R[] vec)
    {
        int i, j, k, end;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // Forest-Tomlin Updates

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            int p = k;
            var tmp = new StableSum<R>(-vec[lrow[i]]);

            for (j = lbeg[i + 1]; j > k; --j)
            {
                tmp.Add(vec[lidx[p]] * lval[p]);
                p++;
            }

            vec[lrow[i]] = -tmp.Value;
        }
    }

    private void SolveUpdateLeft2(R[] vec1, R[] vec2)
    {
        int i, j, k, end;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // Forest-Tomlin Updates

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            int p = k;
            var tmp1 = new StableSum<R>(-vec1[lrow[i]]);
            var tmp2 = new StableSum<R>(-vec2[lrow[i]]);

            for (j = lbeg[i + 1]; j > k; --j)
            {
                tmp1.Add(vec1[lidx[p]] * lval[p]);
                tmp2.Add(vec2[lidx[p]] * lval[p]);
                p++;
            }

            vec1[lrow[i]] = -tmp1.Value;
            vec2[lrow[i]] = -tmp2.Value;
        }
    }

    private int SolveUpdateLeft(R eps, R[] vec, int[] nonz, int n)
    {
        int i, j, k, end;
        R y;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates!

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            k = lbeg[i];
            Debug.Assert(k >= 0 && k < _lSize);
            int p = k;
            // NOTE: SoPlex reuses k for the row index before using it as loop bound below (ported as is)
            k = lrow[i];
            y = vec[k];
            var tmp = new StableSum<R>(-y);

            for (j = lbeg[i + 1]; j > k; --j)
            {
                tmp.Add(vec[lidx[p]] * lval[p]);
                p++;
            }

            if (Spx.IsPlusZero(y))
            {
                y = -tmp.Value;

                if (Spx.IsNotZero(y, eps))
                {
                    nonz[n++] = k;
                    vec[k] = y;
                }
            }
            else
            {
                y = -tmp.Value;
                vec[k] = y != R.Zero ? y : Num<R>.NegZero;
            }
        }

        int nnz = 0;

        for (i = 0; i < n; ++i)
        {
            k = nonz[i];

            if (vec[k] != R.Zero)
                nonz[nnz++] = k;
            else
                vec[k] = R.Zero;
        }

        return nnz;
    }

    protected void SolveLeft(R[] vec, R[] rhs)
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
            SolveLleftForest(vec, null, R.Zero);
            SolveLleft(vec);
        }
    }

    protected int SolveLeftEps(R[] vec, R[] rhs, int[] nonz, R eps)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUpdateLeft(rhs);
            SolveUleft(vec, rhs);
            return SolveLleftEps(vec, nonz, eps);
        }

        SolveUleft(vec, rhs);
        SolveLleftForest(vec, nonz, eps);
        return SolveLleftEps(vec, nonz, eps);
    }

    protected int SolveLeft2(R[] vec1, int[]? nonz, R[] vec2, R eps, R[] rhs1, R[] rhs2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            SolveUpdateLeft2(rhs1, rhs2);
            SolveUleft2(vec1, rhs1, vec2, rhs2);
            SolveLleft2(vec1, nonz, vec2, eps);
            return 0;
        }

        SolveUleft2(vec1, rhs1, vec2, rhs2);
        SolveLleft2forest(vec1, nonz, vec2, eps);
        SolveLleft2(vec1, nonz, vec2, eps);
        return 0;
    }

    private int SolveUleft(R eps, R[] vec, int[] vecidx, R[] rhs, int[] rhsidx, int rhsn)
    {
        R x, y;
        int i, j, k, n, r, c;
        int[] rorig = _rowOrig, corig = _colOrig, cperm = _colPerm;
        int[] ridx = _uRowIdx, rlen = _uRowLen, rbeg = _uRowStart;
        R[] rval = _uRowVal;

        // move rhsidx to a heap
        for (i = 0; i < rhsn;)
            EnQueueMin(rhsidx, ref i, cperm[rhsidx[i]]);

        n = 0;

        while (rhsn > 0)
        {
            i = DeQueueMin(rhsidx, ref rhsn);
            Debug.Assert(i >= 0 && i < _thedim);
            c = corig[i];
            Debug.Assert(c >= 0 && c < _thedim);
            x = rhs[c];
            rhs[c] = R.Zero;

            if (Spx.IsNotZero(x, eps))
            {
                r = rorig[i];
                Debug.Assert(r >= 0 && r < _thedim);
                vecidx[n++] = r;
                x *= _diag[r];
                vec[r] = x;
                k = rbeg[r];
                Debug.Assert(k >= 0 && k < _uRowSize);
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    j = ridx[p];
                    Debug.Assert(j >= 0 && j < _thedim);
                    y = rhs[j];

                    if (Spx.IsPlusZero(y))
                    {
                        y = -x * rval[p++];

                        if (Spx.IsNotZero(y, eps))
                        {
                            rhs[j] = y;
                            EnQueueMin(rhsidx, ref rhsn, cperm[j]);
                        }
                    }
                    else
                    {
                        y -= x * rval[p++];
                        rhs[j] = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }
            }
        }

        return n;
    }

    private void SolveUleftNoNZ(R eps, R[] vec, R[] rhs, int[] rhsidx, int rhsn)
    {
        R x, y;
        int i, j, k, r, c;
        int[] rorig = _rowOrig, corig = _colOrig, cperm = _colPerm;
        int[] ridx = _uRowIdx, rlen = _uRowLen, rbeg = _uRowStart;
        R[] rval = _uRowVal;

        // move rhsidx to a heap
        for (i = 0; i < rhsn;)
            EnQueueMin(rhsidx, ref i, cperm[rhsidx[i]]);

        while (rhsn > 0)
        {
            i = DeQueueMin(rhsidx, ref rhsn);
            Debug.Assert(i >= 0 && i < _thedim);
            c = corig[i];
            Debug.Assert(c >= 0 && c < _thedim);
            x = rhs[c];
            rhs[c] = R.Zero;

            if (Spx.IsNotZero(x, eps))
            {
                r = rorig[i];
                Debug.Assert(r >= 0 && r < _thedim);
                x *= _diag[r];
                vec[r] = x;
                k = rbeg[r];
                Debug.Assert(k >= 0 && k < _uRowSize);
                int p = k;

                for (int m = rlen[r]; m != 0; --m)
                {
                    j = ridx[p];
                    Debug.Assert(j >= 0 && j < _thedim);
                    y = rhs[j];

                    if (Spx.IsPlusZero(y))
                    {
                        y = -x * rval[p++];

                        if (Spx.IsNotZero(y, eps))
                        {
                            rhs[j] = y;
                            EnQueueMin(rhsidx, ref rhsn, cperm[j]);
                        }
                    }
                    else
                    {
                        y -= x * rval[p++];
                        rhs[j] = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }
            }
        }
    }

    private int SolveLleftForest(R eps, R[] vec, int[] nonz, int n)
    {
        int i, j, k, end;
        R x, y;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            Debug.Assert(i >= 0 && i < _lSize);

            if ((x = vec[lrow[i]]) != R.Zero)
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lSize);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    int m = lidx[p];
                    Debug.Assert(m >= 0 && m < _thedim);
                    y = vec[m];

                    if (Spx.IsPlusZero(y))
                    {
                        y = -x * lval[p++];

                        if (Spx.IsNotZero(y, eps))
                        {
                            vec[m] = y;
                            nonz[n++] = m;
                        }
                    }
                    else
                    {
                        y -= x * lval[p++];
                        vec[m] = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }
            }
        }

        int nnz = 0;

        for (i = 0; i < n; ++i)
        {
            k = nonz[i];

            if (vec[k] != R.Zero)
                nonz[nnz++] = k;
            else
                vec[k] = R.Zero;
        }

        return nnz;
    }

    private void SolveLleftForestNoNZ(R[] vec)
    {
        int i, j, k, end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = _lFirstUnused - 1; i >= end; --i)
        {
            if ((x = vec[lrow[i]]) != R.Zero)
            {
                Debug.Assert(i >= 0 && i < _lSize);
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lSize);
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

    private int SolveLleft(R eps, R[] vec, int[] nonz, int rn)
    {
        int i, j, k, n;
        int r;
        R x, y;
        int[] ridx = _lRidx;
        R[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;
        int[] rperm = _lRperm;
        int last;

        n = 0;
        i = _lFirstUpdate - 1;

        int nzLimit = Math.Max((int)(VerySparseFactor4Left * _thedim), 1);

        last = _thedim;

        if (rn > nzLimit)
            i = _thedim;
        else
        {
            // move nonzeros to a heap
            for (i = 0; i < rn;)
                EnQueueMax(nonz, ref i, Arr.At(rperm, Arr.At(nonz, i)));

            while (rn > 0)
            {
                i = DeQueueMax(nonz, ref rn);
                r = Arr.At(rorig, i);
                x = Arr.At(vec, r);

                if (Spx.IsNotZero(x, eps))
                {
                    Arr.At(nonz, --last) = r;
                    n++;
                    k = Arr.At(rbeg, r);
                    j = Arr.At(rbeg, r + 1) - k;
                    int p = k;

                    while (j-- > 0)
                    {
                        Debug.Assert(_lRperm[ridx[p]] < i);
                        int m = Arr.At(ridx, p);
                        y = Arr.At(vec, m);

                        if (Spx.IsPlusZero(y))
                        {
                            y = -x * Arr.At(rval, p++);

                            if (Spx.IsNotZero(y, eps))
                            {
                                Arr.At(vec, m) = y;
                                EnQueueMax(nonz, ref rn, Arr.At(rperm, m));
                            }
                        }
                        else
                        {
                            y -= x * Arr.At(rval, p++);
                            Arr.At(vec, m) = y != R.Zero ? y : Num<R>.NegZero;
                        }
                    }
                }
                else
                    Arr.At(vec, r) = R.Zero;

                if (n + rn > nzLimit)
                    break;
            }
        }

        if (rn > 0)
        {
            for (--i; i >= 0; --i)
            {
                r = Arr.At(rorig, i);
                x = Arr.At(vec, r);

                if (Spx.IsNotZero(x, eps))
                {
                    Arr.At(nonz, --last) = r;
                    n++;
                    k = Arr.At(rbeg, r);
                    j = Arr.At(rbeg, r + 1) - k;
                    int p = k;

                    while (j-- > 0)
                    {
                        Debug.Assert(_lRperm[ridx[p]] < i);
                        Arr.At(vec, Arr.At(ridx, p)) -= x * Arr.At(rval, p);
                        p++;
                    }
                }
                else
                    Arr.At(vec, r) = R.Zero;
            }
        }

        int nnz = 0;

        for (i = 0; i < n; ++i)
        {
            k = Arr.At(nonz, last + i);

            if (Arr.At(vec, k) != R.Zero)
                Arr.At(nonz, nnz++) = k;
            else
                Arr.At(vec, k) = R.Zero;
        }

        n = nnz;
        return n;
    }

    private void SolveLleftNoNZ(R[] vec)
    {
        int i, j, k;
        int r;
        R x;
        int[] ridx = _lRidx;
        R[] rval = _lRval;
        int[] rbeg = _lRbeg;
        int[] rorig = _lRorig;

        for (i = _thedim; i-- > 0;)
        {
            r = rorig[i];
            x = vec[r];

            if (x != R.Zero)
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

    // ===========================================================================================
    // Sparse right solves
    // ===========================================================================================

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void UpdateSolutionVectorLright(R change, int j, ref R vec, int[] idx, ref int nnz)
    {
        // create a new entry in #ridx
        if (Spx.IsPlusZero(vec))
        {
            Debug.Assert(nnz < _thedim);
            idx[nnz] = j;
            ++nnz;
        }

        vec -= change;

        // mark the entry where exact cancellation occurred
        if (vec == R.Zero)
            vec = Num<R>.NegZero;
    }

    private void VSolveLright(R[] vec, int[] ridx, ref int rn, R eps)
    {
        int i, j, k, n;
        int end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            x = vec[lrow[i]];

            if (Spx.IsNotZero(x, eps))
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    n = lidx[p];
                    Debug.Assert(n >= 0 && n < _thedim);
                    UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                    ++p;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                k = lbeg[i];
                int p = k;
                var tmp = new StableSum<R>();

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    tmp.Add(vec[lidx[p]] * lval[p]);
                    p++;
                }

                j = lrow[i];
                x = tmp.Value;

                if (Spx.IsNotZero(x, eps))
                    UpdateSolutionVectorLright(x, j, ref vec[j], ridx, ref rn);
            }
        }
    }

    private void VSolveLright2(R[] vec, int[] ridx, ref int rn, R eps, R[] vec2, int[] ridx2, ref int rn2, R eps2)
    {
        int i, j, k, n;
        int end;
        R x, x2;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            j = lrow[i];
            x2 = vec2[j];
            x = vec[j];

            if (Spx.IsNotZero(x, eps))
            {
                k = lbeg[i];
                int p = k;

                if (Spx.IsNotZero(x2, eps2))
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                        UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                        ++p;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                        ++p;
                    }
                }
            }
            else if (Spx.IsNotZero(x2, eps2))
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    n = lidx[p];
                    UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                    ++p;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                k = lbeg[i];
                int p = k;
                var tmp1 = new StableSum<R>();
                var tmp2 = new StableSum<R>();

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    tmp1.Add(vec[lidx[p]] * lval[p]);
                    tmp2.Add(vec2[lidx[p]] * lval[p]);
                    p++;
                }

                x = tmp1.Value;
                x2 = tmp2.Value;

                j = lrow[i];

                if (Spx.IsNotZero(x, eps))
                    UpdateSolutionVectorLright(x, j, ref vec[j], ridx, ref rn);

                if (Spx.IsNotZero(x2, eps2))
                    UpdateSolutionVectorLright(x2, j, ref vec2[j], ridx2, ref rn2);
            }
        }
    }

    private void VSolveLright3(R[] vec, int[] ridx, ref int rn, R eps, R[] vec2, int[] ridx2, ref int rn2, R eps2,
        R[] vec3, int[] ridx3, ref int rn3, R eps3)
    {
        int i, j, k, n;
        int end;
        R x, x2, x3;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        end = _lFirstUpdate;

        for (i = 0; i < end; ++i)
        {
            j = lrow[i];
            x = vec[j];
            x2 = vec2[j];
            x3 = vec3[j];

            if (Spx.IsNotZero(x, eps))
            {
                k = lbeg[i];
                int p = k;

                if (Spx.IsNotZero(x2, eps2))
                {
                    if (Spx.IsNotZero(x3, eps3))
                    {
                        for (j = lbeg[i + 1]; j > k; --j)
                        {
                            n = lidx[p];
                            UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                            UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                            UpdateSolutionVectorLright(x3 * lval[p], n, ref vec3[n], ridx3, ref rn3);
                            ++p;
                        }
                    }
                    else
                    {
                        for (j = lbeg[i + 1]; j > k; --j)
                        {
                            n = lidx[p];
                            UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                            UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                            ++p;
                        }
                    }
                }
                else if (Spx.IsNotZero(x3, eps3))
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                        UpdateSolutionVectorLright(x3 * lval[p], n, ref vec3[n], ridx3, ref rn3);
                        ++p;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x * lval[p], n, ref vec[n], ridx, ref rn);
                        ++p;
                    }
                }
            }
            else if (Spx.IsNotZero(x2, eps2))
            {
                k = lbeg[i];
                int p = k;

                if (Spx.IsNotZero(x3, eps3))
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                        UpdateSolutionVectorLright(x3 * lval[p], n, ref vec3[n], ridx3, ref rn3);
                        ++p;
                    }
                }
                else
                {
                    for (j = lbeg[i + 1]; j > k; --j)
                    {
                        n = lidx[p];
                        UpdateSolutionVectorLright(x2 * lval[p], n, ref vec2[n], ridx2, ref rn2);
                        ++p;
                    }
                }
            }
            else if (Spx.IsNotZero(x3, eps3))
            {
                k = lbeg[i];
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    n = lidx[p];
                    UpdateSolutionVectorLright(x3 * lval[p], n, ref vec3[n], ridx3, ref rn3);
                    ++p;
                }
            }
        }

        if (_lUpdateType != 0) // Forest-Tomlin Updates
        {
            end = _lFirstUnused;

            for (; i < end; ++i)
            {
                k = lbeg[i];
                int p = k;
                var tmp1 = new StableSum<R>();
                var tmp2 = new StableSum<R>();
                var tmp3 = new StableSum<R>();

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    tmp1.Add(vec[lidx[p]] * lval[p]);
                    tmp2.Add(vec2[lidx[p]] * lval[p]);
                    tmp3.Add(vec3[lidx[p]] * lval[p]);
                    p++;
                }

                x = tmp1.Value;
                x2 = tmp2.Value;
                x3 = tmp3.Value;

                j = lrow[i];

                if (Spx.IsNotZero(x, eps))
                    UpdateSolutionVectorLright(x, j, ref vec[j], ridx, ref rn);

                if (Spx.IsNotZero(x2, eps2))
                    UpdateSolutionVectorLright(x2, j, ref vec2[j], ridx2, ref rn2);

                if (Spx.IsNotZero(x3, eps3))
                    UpdateSolutionVectorLright(x3, j, ref vec3[j], ridx3, ref rn3);
            }
        }
    }

    private int VSolveUright(R[] vec, int[] vidx, R[] rhs, int[] ridx, int rn, R eps)
    {
        int i, j, k, r, c, n;
        int[] rorig = _rowOrig, corig = _colOrig, rperm = _rowPerm;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R[] diag = _diag;
        R x, y;

        n = 0;

        while (rn > 0)
        {
            // Find nonzero with highest permuted row index and setup i and r
            i = DeQueueMax(ridx, ref rn);
            Debug.Assert(i >= 0 && i < _thedim);
            r = Arr.At(rorig, i);
            Debug.Assert(r >= 0 && r < _thedim);

            x = Arr.At(diag, r) * Arr.At(rhs, r);
            Arr.At(rhs, r) = R.Zero;

            if (Spx.IsNotZero(x, eps))
            {
                c = Arr.At(corig, i);
                Debug.Assert(c >= 0 && c < _thedim);
                Arr.At(vidx, n++) = c;
                Arr.At(vec, c) = x;
                int p = Arr.At(cbeg, c);
                j = Arr.At(clen, c);

                while (j-- > 0)
                {
                    k = Arr.At(cidx, p);
                    Debug.Assert(k >= 0 && k < _thedim);
                    y = Arr.At(rhs, k);

                    if (Spx.IsPlusZero(y))
                    {
                        y = -x * Arr.At(cval, p++);

                        if (Spx.IsNotZero(y, eps))
                        {
                            Arr.At(rhs, k) = y;
                            EnQueueMax(ridx, ref rn, Arr.At(rperm, k));
                        }
                    }
                    else
                    {
                        y -= x * Arr.At(cval, p++);
                        Arr.At(rhs, k) = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }

                if (rn > i * VerySparseFactor4Right)
                {
                    // continue with dense case
                    for (i = ridx[0]; i >= 0; --i)
                    {
                        r = Arr.At(rorig, i);
                        Debug.Assert(r >= 0 && r < _thedim);
                        x = Arr.At(diag, r) * Arr.At(rhs, r);
                        Arr.At(rhs, r) = R.Zero;

                        if (Spx.IsNotZero(x, eps))
                        {
                            c = Arr.At(corig, i);
                            Debug.Assert(c >= 0 && c < _thedim);
                            Arr.At(vidx, n++) = c;
                            Arr.At(vec, c) = x;
                            int q = Arr.At(cbeg, c);
                            j = Arr.At(clen, c);

                            while (j-- > 0)
                            {
                                Debug.Assert(cidx[q] >= 0 && cidx[q] < _thedim);
                                Arr.At(rhs, Arr.At(cidx, q)) -= x * Arr.At(cval, q);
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

    private void VSolveUrightNoNZ(R[] vec, R[] rhs, int[] ridx, int rn, R eps)
    {
        int i, j, k, r, c;
        int[] rorig = _rowOrig, corig = _colOrig, rperm = _rowPerm;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R x, y;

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
                    rhs[r] = R.Zero;

                    if (Spx.IsNotZero(x, eps))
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
            rhs[r] = R.Zero;

            if (Spx.IsNotZero(x, eps))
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

                    if (Spx.IsPlusZero(y))
                    {
                        y = -x * cval[p++];

                        if (Spx.IsNotZero(y, eps))
                        {
                            rhs[k] = y;
                            EnQueueMax(ridx, ref rn, rperm[k]);
                        }
                    }
                    else
                    {
                        y -= x * cval[p++];
                        rhs[k] = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }
            }
        }
    }

    private int VSolveUright2(R[] vec, int[] vidx, R[] rhs, int[] ridx, int rn, R eps,
        R[] vec2, R[] rhs2, int[] ridx2, int rn2, R eps2)
    {
        int i, j, k, r, c, n;
        int[] rorig = _rowOrig, corig = _colOrig, rperm = _rowPerm;
        int[] cidx = _uColIdx, clen = _uColLen, cbeg = _uColStart;
        R[] cval = _uColVal;
        R x, y;
        R x2, y2;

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
            rhs[r] = R.Zero;
            rhs2[r] = R.Zero;

            if (Spx.IsNotZero(x, eps))
            {
                c = corig[i];
                vidx[n++] = c;
                vec[c] = x;
                vec2[c] = x2;
                int p = cbeg[c];
                j = clen[c];

                if (Spx.IsNotZero(x2, eps2))
                {
                    while (j-- > 0)
                    {
                        k = cidx[p];
                        Debug.Assert(k >= 0 && k < _thedim);
                        y2 = rhs2[k];

                        if (Spx.IsPlusZero(y2))
                        {
                            y2 = -x2 * cval[p];

                            if (Spx.IsNotZero(y2, eps2))
                            {
                                rhs2[k] = y2;
                                EnQueueMax(ridx2, ref rn2, rperm[k]);
                            }
                        }
                        else
                        {
                            y2 -= x2 * cval[p];
                            rhs2[k] = y2 != R.Zero ? y2 : Num<R>.NegZero;
                        }

                        y = rhs[k];

                        if (Spx.IsPlusZero(y))
                        {
                            y = -x * cval[p++];

                            if (Spx.IsNotZero(y, eps))
                            {
                                rhs[k] = y;
                                EnQueueMax(ridx, ref rn, rperm[k]);
                            }
                        }
                        else
                        {
                            y -= x * cval[p++];
                            rhs[k] = y != R.Zero ? y : Num<R>.NegZero;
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

                        if (Spx.IsPlusZero(y))
                        {
                            y = -x * cval[p++];

                            if (Spx.IsNotZero(y, eps))
                            {
                                rhs[k] = y;
                                EnQueueMax(ridx, ref rn, rperm[k]);
                            }
                        }
                        else
                        {
                            y -= x * cval[p++];
                            rhs[k] = y != R.Zero ? y : Num<R>.NegZero;
                        }
                    }
                }
            }
            else if (Spx.IsNotZero(x2, eps2))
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

                    if (Spx.IsPlusZero(y2))
                    {
                        y2 = -x2 * cval[p++];

                        if (Spx.IsNotZero(y2, eps2))
                        {
                            rhs2[k] = y2;
                            EnQueueMax(ridx2, ref rn2, rperm[k]);
                        }
                    }
                    else
                    {
                        y2 -= x2 * cval[p++];
                        rhs2[k] = y2 != R.Zero ? y2 : Num<R>.NegZero;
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
                    rhs[r] = R.Zero;
                    rhs2[r] = R.Zero;

                    if (Spx.IsNotZero(x2, eps2))
                    {
                        c = corig[i];
                        Debug.Assert(c >= 0 && c < _thedim);
                        vec2[c] = x2;
                        int q = cbeg[c];
                        j = clen[c];

                        if (Spx.IsNotZero(x, eps))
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
                    else if (Spx.IsNotZero(x, eps))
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

    private int VSolveUpdateRight(R[] vec, int[] ridx, int n, R eps)
    {
        int i, j, k;
        int end;
        R x, y;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            Debug.Assert(i >= 0 && i < _thedim);
            x = vec[lrow[i]];

            if (Spx.IsNotZero(x, eps))
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lSize);
                int p = k;

                for (j = lbeg[i + 1]; j > k; --j)
                {
                    int m = lidx[p];
                    Debug.Assert(m >= 0 && m < _thedim);
                    y = vec[m];

                    if (Spx.IsPlusZero(y))
                        ridx[n++] = m;

                    y = y - x * lval[p++];
                    vec[m] = y != R.Zero ? y : Num<R>.NegZero;
                }
            }
        }

        int nnz = 0;

        for (i = 0; i < n; ++i)
        {
            k = ridx[i];

            if (vec[k] != R.Zero)
                ridx[nnz++] = k;
            else
                vec[k] = R.Zero;
        }

        return nnz;
    }

    private void VSolveUpdateRightNoNZ(R[] vec, R eps)
    {
        int i, j, k;
        int end;
        R x;
        R[] lval = _lVal;
        int[] lidx = _lIdx;
        int[] lrow = _lRow;
        int[] lbeg = _lStart;

        Debug.Assert(_lUpdateType == 0); // no Forest-Tomlin Updates

        end = _lFirstUnused;

        for (i = _lFirstUpdate; i < end; ++i)
        {
            Debug.Assert(i >= 0 && i < _thedim);

            if ((x = vec[lrow[i]]) != R.Zero)
            {
                k = lbeg[i];
                Debug.Assert(k >= 0 && k < _lSize);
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

    /// <summary>prepares the heap of permuted row indices of the nonzeros in rhs (forest version)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int PrepareRightHeap(R eps, R[] rhs, int[] ridx, int rn, R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        R x;
        int i, j, k;
        int[] rperm = _rowPerm;

        if (forest != null)
        {
            int it = 0;

            for (i = j = 0; i < rn; ++i)
            {
                k = ridx[i];
                Debug.Assert(k >= 0 && k < _thedim);
                x = rhs[k];

                if (Spx.IsNotZero(x, eps))
                {
                    forestIdx![it++] = k;
                    EnQueueMax(ridx, ref j, rperm[k]);
                    forest[k] = x;
                }
                else
                    rhs[k] = R.Zero;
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

                if (Spx.IsNotZero(x, eps))
                    EnQueueMax(ridx, ref j, rperm[k]);
                else
                    rhs[k] = R.Zero;
            }

            rn = j;
        }

        return rn;
    }

    /// <summary>heap preparation for the "NoNZ" right hand sides (uses explicit sign tests as in C++)</summary>
    private int PrepareRightHeapNoNZ(R eps2, R[] rhs2, int[] ridx2, int rn2)
    {
        if (rn2 > _thedim * VerySparseFactor4Right)
        {
            ridx2[0] = _thedim - 1;
            return rn2;
        }

        R x;
        int i, j, k;
        int[] rperm = _rowPerm;

        for (i = j = 0; i < rn2; ++i)
        {
            k = ridx2[i];
            Debug.Assert(k >= 0 && k < _thedim);
            x = rhs2[k];

            if (x < -eps2)
                EnQueueMax(ridx2, ref j, rperm[k]);
            else if (x > eps2)
                EnQueueMax(ridx2, ref j, rperm[k]);
            else
                rhs2[k] = R.Zero;
        }

        return j;
    }

    /// <summary>heap preparation used by the sparse multi-rhs variants</summary>
    private int PrepareRightHeapSparse(R eps2, R[] rhs2, int[] ridx2, int rn2)
    {
        R x;
        int i, j, k;
        int[] rperm = _rowPerm;

        for (i = j = 0; i < rn2; ++i)
        {
            k = ridx2[i];
            Debug.Assert(k >= 0 && k < _thedim);
            x = rhs2[k];

            if (Spx.IsNotZero(x, eps2))
                EnQueueMax(ridx2, ref j, rperm[k]);
            else
                rhs2[k] = R.Zero;
        }

        return j;
    }

    protected int VSolveRight4update(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright(rhs, ridx, ref rn, eps);
        Debug.Assert(rn >= 0 && rn <= _thedim);

        // turn index list into a heap
        rn = PrepareRightHeap(eps, rhs, ridx, rn, forest, ref forestNum, forestIdx);

        rn = VSolveUright(vec, idx, rhs, ridx, rn, eps);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            rn = VSolveUpdateRight(vec, idx, rn, eps);

        return rn;
    }

    protected int VSolveRight4update2(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn,
        R[] vec2, R eps2, R[] rhs2, int[] ridx2, int rn2,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright2(rhs, ridx, ref rn, eps, rhs2, ridx2, ref rn2, eps2);
        Debug.Assert(rn >= 0 && rn <= _thedim);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);

        // turn index list into a heap
        rn = PrepareRightHeap(eps, rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = PrepareRightHeapNoNZ(eps2, rhs2, ridx2, rn2);

        rn = VSolveUright(vec, idx, rhs, ridx, rn, eps);
        VSolveUrightNoNZ(vec2, rhs2, ridx2, rn2, eps2);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn, eps);
            VSolveUpdateRightNoNZ(vec2, eps2);
        }

        return rn;
    }

    protected void VSolveRight4update2sparse(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, ref int rn,
        R eps2, R[] vec2, int[] idx2, R[] rhs2, int[] ridx2, ref int rn2,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright2(rhs, ridx, ref rn, eps, rhs2, ridx2, ref rn2, eps2);
        Debug.Assert(rn >= 0 && rn <= _thedim);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);

        // turn index list into a heap
        rn = PrepareRightHeap(eps, rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = PrepareRightHeapSparse(eps2, rhs2, ridx2, rn2);

        rn = VSolveUright(vec, idx, rhs, ridx, rn, eps);
        rn2 = VSolveUright(vec2, idx2, rhs2, ridx2, rn2, eps2);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn, eps);
            rn2 = VSolveUpdateRight(vec2, idx2, rn2, eps2);
        }
    }

    protected int VSolveRight4update3(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn,
        R[] vec2, R eps2, R[] rhs2, int[] ridx2, int rn2,
        R[] vec3, R eps3, R[] rhs3, int[] ridx3, int rn3,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright3(rhs, ridx, ref rn, eps, rhs2, ridx2, ref rn2, eps2, rhs3, ridx3, ref rn3, eps3);
        Debug.Assert(rn >= 0 && rn <= _thedim);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);
        Debug.Assert(rn3 >= 0 && rn3 <= _thedim);

        // turn index list into a heap
        rn = PrepareRightHeap(eps, rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = PrepareRightHeapNoNZ(eps2, rhs2, ridx2, rn2);
        rn3 = PrepareRightHeapNoNZ(eps3, rhs3, ridx3, rn3);

        rn = VSolveUright(vec, idx, rhs, ridx, rn, eps);
        VSolveUrightNoNZ(vec2, rhs2, ridx2, rn2, eps2);
        VSolveUrightNoNZ(vec3, rhs3, ridx3, rn3, eps3);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn, eps);
            VSolveUpdateRightNoNZ(vec2, eps2);
            VSolveUpdateRightNoNZ(vec3, eps3);
        }

        return rn;
    }

    protected void VSolveRight4update3sparse(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, ref int rn,
        R eps2, R[] vec2, int[] idx2, R[] rhs2, int[] ridx2, ref int rn2,
        R eps3, R[] vec3, int[] idx3, R[] rhs3, int[] ridx3, ref int rn3,
        R[]? forest, ref int forestNum, int[]? forestIdx)
    {
        VSolveLright3(rhs, ridx, ref rn, eps, rhs2, ridx2, ref rn2, eps2, rhs3, ridx3, ref rn3, eps3);
        Debug.Assert(rn >= 0 && rn <= _thedim);
        Debug.Assert(rn2 >= 0 && rn2 <= _thedim);
        Debug.Assert(rn3 >= 0 && rn3 <= _thedim);

        // turn index list into a heap
        rn = PrepareRightHeap(eps, rhs, ridx, rn, forest, ref forestNum, forestIdx);
        rn2 = PrepareRightHeapSparse(eps2, rhs2, ridx2, rn2);
        rn3 = PrepareRightHeapSparse(eps3, rhs3, ridx3, rn3);

        rn = VSolveUright(vec, idx, rhs, ridx, rn, eps);
        rn2 = VSolveUright(vec2, idx2, rhs2, ridx2, rn2, eps2);
        rn3 = VSolveUright(vec3, idx3, rhs3, ridx3, rn3, eps3);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = VSolveUpdateRight(vec, idx, rn, eps);
            rn2 = VSolveUpdateRight(vec2, idx2, rn2, eps2);
            rn3 = VSolveUpdateRight(vec3, idx3, rn3, eps3);
        }
    }

    protected void VSolveRightNoNZ(R[] vec, R eps, R[] rhs, int[] ridx, int rn)
    {
        VSolveLright(rhs, ridx, ref rn, eps);
        Debug.Assert(rn >= 0 && rn <= _thedim);

        rn = PrepareRightHeapNoNZ(eps, rhs, ridx, rn);

        VSolveUrightNoNZ(vec, rhs, ridx, rn, eps);

        if (_lUpdateType == 0) // no Forest-Tomlin Updates
            VSolveUpdateRightNoNZ(vec, eps);
    }

    // ===========================================================================================
    // Sparse left solves
    // ===========================================================================================

    protected int VSolveLeft(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(eps, rhs, ridx, rn);
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
        }
        else
        {
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(eps, vec, idx, rn);
        }

        return SolveLleft(eps, vec, idx, rn);
    }

    protected int VSolveLeft2(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn,
        R[] vec2, R[] rhs2, int[] ridx2, int rn2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(eps, rhs, ridx, rn);
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(eps, rhs2, ridx2, rn2);
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
        }
        else
        {
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(eps, vec, idx, rn);
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
        }

        rn = SolveLleft(eps, vec, idx, rn);
        SolveLleftNoNZ(vec2);

        return rn;
    }

    protected void VSolveLeft2sparse(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, ref int rn,
        R[] vec2, int[] idx2, R[] rhs2, int[] ridx2, ref int rn2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(eps, rhs, ridx, rn);
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(eps, rhs2, ridx2, rn2);
            rn2 = SolveUleft(eps, vec2, idx2, rhs2, ridx2, rn2);
        }
        else
        {
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(eps, vec, idx, rn);
            rn2 = SolveUleft(eps, vec2, idx2, rhs2, ridx2, rn2);
            rn2 = SolveLleftForest(eps, vec2, idx2, rn2);
        }

        rn = SolveLleft(eps, vec, idx, rn);
        rn2 = SolveLleft(eps, vec2, idx2, rn2);
    }

    protected int VSolveLeft3(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, int rn,
        R[] vec2, R[] rhs2, int[] ridx2, int rn2,
        R[] vec3, R[] rhs3, int[] ridx3, int rn3)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(eps, rhs, ridx, rn);
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(eps, rhs2, ridx2, rn2);
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
            rn3 = SolveUpdateLeft(eps, rhs3, ridx3, rn3);
            SolveUleftNoNZ(eps, vec3, rhs3, ridx3, rn3);
        }
        else
        {
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(eps, vec, idx, rn);
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
            SolveUleftNoNZ(eps, vec3, rhs3, ridx3, rn3);
            SolveLleftForestNoNZ(vec3);
        }

        rn = SolveLleft(eps, vec, idx, rn);
        SolveLleftNoNZ(vec2);
        SolveLleftNoNZ(vec3);

        return rn;
    }

    protected void VSolveLeft3sparse(R eps, R[] vec, int[] idx, R[] rhs, int[] ridx, ref int rn,
        R[] vec2, int[] idx2, R[] rhs2, int[] ridx2, ref int rn2,
        R[] vec3, int[] idx3, R[] rhs3, int[] ridx3, ref int rn3)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn = SolveUpdateLeft(eps, rhs, ridx, rn);
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn2 = SolveUpdateLeft(eps, rhs2, ridx2, rn2);
            rn2 = SolveUleft(eps, vec2, idx2, rhs2, ridx2, rn2);
            rn3 = SolveUpdateLeft(eps, rhs3, ridx3, rn3);
            rn3 = SolveUleft(eps, vec3, idx3, rhs3, ridx3, rn3);
        }
        else
        {
            rn = SolveUleft(eps, vec, idx, rhs, ridx, rn);
            rn = SolveLleftForest(eps, vec, idx, rn);
            rn2 = SolveUleft(eps, vec2, idx2, rhs2, ridx2, rn2);
            rn2 = SolveLleftForest(eps, vec2, idx2, rn2);
            rn3 = SolveUleft(eps, vec3, idx3, rhs3, ridx3, rn3);
            rn3 = SolveLleftForest(eps, vec3, idx3, rn3);
        }

        rn = SolveLleft(eps, vec, idx, rn);
        rn2 = SolveLleft(eps, vec2, idx2, rn2);
        rn3 = SolveLleft(eps, vec3, idx3, rn3);
    }

    protected void VSolveLeftNoNZ(R eps, R[] vec2, R[] rhs2, int[] ridx2, int rn2)
    {
        if (_lUpdateType == 0) // no Forest-Tomlin Updates
        {
            rn2 = SolveUpdateLeft(eps, rhs2, ridx2, rn2);
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
        }
        else
        {
            SolveUleftNoNZ(eps, vec2, rhs2, ridx2, rn2);
            SolveLleftForestNoNZ(vec2);
        }

        SolveLleftNoNZ(vec2);
    }
}
