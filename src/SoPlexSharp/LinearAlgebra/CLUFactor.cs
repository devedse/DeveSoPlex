// Port of clufactor.h / clufactor.hpp (SoPlex 9.0.0), part 1: data structures, factorization and updates.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
//
// Pointer based rings of the C++ code (Dring/Pring) are represented by index based node arrays:
//  * U row/column rings: arrays next/prev of size dim+1, node i <-> row/column i, node dim = list head.
//  * pivot rings (Temp): one node pool [pivot_col | pivot_colNZ | pivot_row | pivot_rowNZ | pivots].
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Implementation of sparse LU factorization (CLUFactor).</summary>
public partial class CLUFactor<R> where R : struct, INumber<R>
{
    protected const double VerySparseFactor = 0.001;
    protected const double VerySparseFactor4Right = 0.2;
    protected const double VerySparseFactor4Left = 0.01;

    // -------------------------------------------------------------------------------------------
    // Pivot ring node pool (C++ class Pring)
    // -------------------------------------------------------------------------------------------
    protected struct PNode
    {
        public int Next;
        public int Prev;
        /// <summary>index of pivot row</summary>
        public int Idx;
        /// <summary>position of pivot column in row</summary>
        public int Pos;
        /// <summary>markowitz number of pivot</summary>
        public int Mkwtz;
    }

    // -------------------------------------------------------------------------------------------
    // Data (C++ members)
    // -------------------------------------------------------------------------------------------

    /// <summary>Status indicator.</summary>
    protected SLinSolverStatus _stat;
    /// <summary>dimension of factorized matrix</summary>
    protected int _thedim;
    /// <summary>number of nonzeros in U</summary>
    protected int _nzCnt;
    /// <summary>maximum abs number in initial Matrix</summary>
    protected R _initMaxabs;
    /// <summary>maximum abs number in L and U</summary>
    protected R _maxabs;
    /// <summary>factor of minimum Memory * number of nonzeros</summary>
    protected R _rowMemMult;
    protected R _colMemMult;
    protected R _lMemMult;

    // row and column permutations (C++ Perm row, col)
    /// <summary>row.orig[p] original index from p</summary>
    protected int[] _rowOrig = [];
    /// <summary>row.perm[i] permuted index from i</summary>
    protected int[] _rowPerm = [];
    protected int[] _colOrig = [];
    protected int[] _colPerm = [];

    // L matrix (C++ struct L)
    protected int _lSize;
    protected R[] _lVal = [];
    protected int[] _lIdx = [];
    protected int _lStartSize;
    protected int _lFirstUpdate;
    protected int _lFirstUnused;
    protected int[] _lStart = [];
    protected int[] _lRow = [];
    /// <summary>type of updates to be used (0 = ETA, 1 = Forest-Tomlin)</summary>
    protected int _lUpdateType;
    protected R[] _lRval = [];
    protected int[] _lRidx = [];
    protected int[] _lRbeg = [];
    protected int[] _lRorig = [];
    protected int[] _lRperm = [];

    /// <summary>Array of pivot elements</summary>
    protected R[] _diag = [];

    // U matrix: rows (C++ u.row)
    protected int[] _uRowNext = [];
    protected int[] _uRowPrev = [];
    protected int _uRowSize;
    protected int _uRowUsed;
    protected R[] _uRowVal = [];
    protected int[] _uRowIdx = [];
    protected int[] _uRowStart = [];
    protected int[] _uRowLen = [];
    protected int[] _uRowMax = [];

    // U matrix: columns (C++ u.col)
    protected int[] _uColNext = [];
    protected int[] _uColPrev = [];
    protected int _uColSize;
    protected int _uColUsed;
    protected int[] _uColIdx = [];
    protected R[] _uColVal = [];
    protected int[] _uColStart = [];
    protected int[] _uColLen = [];
    protected int[] _uColMax = [];

    /// <summary>Working array: must always be left as 0!</summary>
    protected R[] _work = [];
    /// <summary>Time spent in factorizations</summary>
    protected Timer _factorTime = new NoTimer();
    /// <summary>Number of factorizations</summary>
    protected int _factorCount;
    /// <summary>number of times huge values occurred during solve (only used in debug mode)</summary>
    protected int _hugeValues;
    /// <summary>Tolerances for the factorization</summary>
    protected Tolerances? _tolerances;

    // Temp (C++ class Temp)
    private int[] _sMark = [];
    private R[] _sMax = [];
    private int[] _sCact = [];
    private int _stage;
    private PNode[] _pr = [];
    private int _pColNZ;
    private int _pRow;
    private int _pRowNZ;
    private int _pPivots;

    /// <summary>set tolerances</summary>
    public virtual void SetTolerances(Tolerances? tolerances) => _tolerances = tolerances;

    /// <summary>get tolerances</summary>
    public Tolerances? Tolerances => _tolerances;

    // -------------------------------------------------------------------------------------------
    // ring helpers (cring.h)
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void RemoveDR(int[] next, int[] prev, int n)
    {
        prev[next[n]] = prev[n];
        next[prev[n]] = next[n];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void Init2DR(int[] next, int[] prev, int elem, int ring)
    {
        next[elem] = next[ring];
        prev[next[elem]] = elem;
        prev[elem] = ring;
        next[ring] = elem;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void PRemove(int n)
    {
        _pr[_pr[n].Next].Prev = _pr[n].Prev;
        _pr[_pr[n].Prev].Next = _pr[n].Next;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void PInit2(int elem, int ring)
    {
        _pr[elem].Next = _pr[ring].Next;
        _pr[_pr[elem].Next].Prev = elem;
        _pr[elem].Prev = ring;
        _pr[ring].Next = elem;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private void PInit(int ring)
    {
        _pr[ring].Prev = ring;
        _pr[ring].Next = ring;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int PivotCol(int i) => i;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int PivotColNZ(int i) => _pColNZ + i;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int PivotRow(int i) => _pRow + i;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int PivotRowNZ(int i) => _pRowNZ + i;

    // -------------------------------------------------------------------------------------------
    // heap helpers
    // -------------------------------------------------------------------------------------------

    /// <summary>add elem to a max heap of int values</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected static void EnQueueMax(int[] heap, ref int size, int elem)
    {
        int i, j;

        j = size++;

        while (j > 0)
        {
            i = (j - 1) >> 1; // j > 0

            if (elem > Arr.At(heap, i))
            {
                Arr.At(heap, j) = Arr.At(heap, i);
                j = i;
            }
            else
                break;
        }

        Arr.At(heap, j) = elem;
    }

    /// <summary>remove the maximum element from a max heap of int values</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected static int DeQueueMax(int[] heap, ref int size)
    {
        int e, elem;
        int i, j, s;
        int e1, e2;

        elem = Arr.At(heap, 0);
        e = Arr.At(heap, s = --size);
        --s;

        for (j = 0, i = 1; i < s; i = 2 * j + 1)
        {
            e1 = Arr.At(heap, i);
            e2 = Arr.At(heap, i + 1);

            if (e1 > e2)
            {
                if (e < e1)
                {
                    Arr.At(heap, j) = e1;
                    j = i;
                }
                else
                {
                    Arr.At(heap, j) = e;
                    return elem;
                }
            }
            else
            {
                if (e < e2)
                {
                    Arr.At(heap, j) = e2;
                    j = i + 1;
                }
                else
                {
                    Arr.At(heap, j) = e;
                    return elem;
                }
            }
        }

        if (i < size && e < Arr.At(heap, i))
        {
            Arr.At(heap, j) = Arr.At(heap, i);
            j = i;
        }

        Arr.At(heap, j) = e;
        return elem;
    }

    /// <summary>add elem to a min heap of int values</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected static void EnQueueMin(int[] heap, ref int size, int elem)
    {
        int i, j;

        j = size++;

        while (j > 0)
        {
            i = (j - 1) >> 1; // j > 0

            if (elem < Arr.At(heap, i))
            {
                Arr.At(heap, j) = Arr.At(heap, i);
                j = i;
            }
            else
                break;
        }

        Arr.At(heap, j) = elem;
    }

    /// <summary>remove the minimum element from a min heap of int values</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected static int DeQueueMin(int[] heap, ref int size)
    {
        int e, elem;
        int i, j, s;
        int e1, e2;

        elem = Arr.At(heap, 0);
        e = Arr.At(heap, s = --size);
        --s;

        for (j = 0, i = 1; i < s; i = 2 * j + 1)
        {
            e1 = Arr.At(heap, i);
            e2 = Arr.At(heap, i + 1);

            if (e1 < e2)
            {
                if (e > e1)
                {
                    Arr.At(heap, j) = e1;
                    j = i;
                }
                else
                {
                    Arr.At(heap, j) = e;
                    return elem;
                }
            }
            else
            {
                if (e > e2)
                {
                    Arr.At(heap, j) = e2;
                    j = i + 1;
                }
                else
                {
                    Arr.At(heap, j) = e;
                    return elem;
                }
            }
        }

        if (i < size && e > Arr.At(heap, i))
        {
            Arr.At(heap, j) = Arr.At(heap, i);
            j = i;
        }

        Arr.At(heap, j) = e;
        return elem;
    }

    // -------------------------------------------------------------------------------------------
    // Temp
    // -------------------------------------------------------------------------------------------

    private void TempInit(int pDim)
    {
        if (_sMax.Length != pDim)
            Array.Resize(ref _sMax, pDim);
        if (_sCact.Length < pDim)
            Array.Resize(ref _sCact, pDim);
        if (_sMark.Length < pDim)
            Array.Resize(ref _sMark, pDim);
        _stage = 0;
    }

    protected void TempClear()
    {
        _sMark = [];
        _sCact = [];
        _sMax = [];
        _pr = [];
    }

    // -------------------------------------------------------------------------------------------
    // Factorization helpers
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void InitPerm()
    {
        for (int i = 0; i < _thedim; ++i)
            _rowOrig[i] = _rowPerm[i] = _colOrig[i] = _colPerm[i] = -1;
    }

    private void SetPivot(int pStage, int pCol, int pRow, R val)
    {
        Debug.Assert(_rowPerm[pRow] < 0);
        Debug.Assert(_colPerm[pCol] < 0);

        _rowOrig[pStage] = pRow;
        _colOrig[pStage] = pCol;
        _rowPerm[pRow] = pStage;
        _colPerm[pCol] = pStage;
        _diag[pRow] = R.One / val;

        if (R.Abs(val) < Num<R>.From(_tolerances!.EpsilonPivot))
        {
#if DEBUG
            OStream.Cerr.Write("LU pivot element is almost zero (< ").Write(_tolerances.EpsilonPivot)
                .Write(") - Basis is numerically singular").Endl();
#endif
            _stat = SLinSolverStatus.Singular;
        }

        if (R.Abs(_diag[pRow]) > _maxabs)
            _maxabs = R.Abs(_diag[pRow]);
    }

    /// <summary>Perform garbage collection on row file</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PackRows()
    {
        int n, i, j, lRow;
        int[] next = _uRowNext;
        int list = _thedim;

        int[] lRidx = _uRowIdx;
        R[] lRval = _uRowVal;
        int[] lRlen = _uRowLen;
        int[] lRmax = _uRowMax;
        int[] lRbeg = _uRowStart;

        n = 0;

        for (int ring = next[list]; ring != list; ring = next[ring])
        {
            lRow = ring;

            if (lRbeg[lRow] != n)
            {
                do
                {
                    lRow = ring;
                    i = lRbeg[lRow];
                    Debug.Assert(lRlen[lRow] <= lRmax[lRow]);
                    lRbeg[lRow] = n;
                    lRmax[lRow] = lRlen[lRow];
                    j = i + lRlen[lRow];

                    for (; i < j; ++i, ++n)
                    {
                        Debug.Assert(n <= i);
                        lRidx[n] = lRidx[i];
                        lRval[n] = lRval[i];
                    }

                    ring = next[ring];
                }
                while (ring != list);

                goto TerminatePackRows;
            }

            n += lRlen[lRow];
            lRmax[lRow] = lRlen[lRow];
        }

    TerminatePackRows:
        _uRowMax[_thedim] = 0;
        _uRowUsed = n;
    }

    /// <summary>Perform garbage collection on column file (including values)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ForestPackColumns()
    {
        int n, i, j, colno;
        int[] next = _uColNext;
        int list = _thedim;

        R[] cval = _uColVal;
        int[] cidx = _uColIdx;
        int[] clen = _uColLen;
        int[] cmax = _uColMax;
        int[] cbeg = _uColStart;

        n = 0;

        for (int ring = next[list]; ring != list; ring = next[ring])
        {
            colno = ring;

            if (cbeg[colno] != n)
            {
                do
                {
                    colno = ring;
                    i = cbeg[colno];
                    cbeg[colno] = n;
                    cmax[colno] = clen[colno];
                    j = i + clen[colno];

                    for (; i < j; ++i)
                    {
                        cval[n] = cval[i];
                        cidx[n++] = cidx[i];
                    }

                    ring = next[ring];
                }
                while (ring != list);

                goto TerminatePackColumns;
            }

            n += clen[colno];
            cmax[colno] = clen[colno];
        }

    TerminatePackColumns:
        _uColUsed = n;
        _uColMax[_thedim] = 0;
    }

    /// <summary>Make row of fac large enough to hold len nonzeros.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void RemaxRow(int pRow, int len)
    {
        Debug.Assert(_uRowMax[pRow] < len);

        if (_uRowNext[pRow] == _thedim) // last in row file
        {
            int delta = len - _uRowMax[pRow];

            if (delta > _uRowSize - _uRowUsed)
            {
                PackRows();
                delta = len - _uRowMax[pRow]; // packRows() changes u.row.max[] !

                if (_uRowSize < double.CreateTruncating(_rowMemMult) * _uRowUsed + len)
                    MinRowMem(2 * _uRowUsed + len);
            }

            Debug.Assert(delta <= _uRowSize - _uRowUsed, "ERROR: could not allocate memory for row file");

            _uRowUsed += delta;
            _uRowMax[pRow] = len;
        }
        else // move row to end of row file
        {
            int i, j, k;

            if (len > _uRowSize - _uRowUsed)
            {
                PackRows();

                if (_uRowSize < double.CreateTruncating(_rowMemMult) * _uRowUsed + len)
                    MinRowMem(2 * _uRowUsed + len);
            }

            Debug.Assert(len <= _uRowSize - _uRowUsed, "ERROR: could not allocate memory for row file");

            j = _uRowUsed;
            i = _uRowStart[pRow];
            k = _uRowLen[pRow] + i;
            _uRowStart[pRow] = j;
            _uRowUsed += len;

            _uRowMax[_uRowPrev[pRow]] += _uRowMax[pRow];
            _uRowMax[pRow] = len;
            RemoveDR(_uRowNext, _uRowPrev, pRow);
            int ring = _uRowPrev[_thedim];
            Init2DR(_uRowNext, _uRowPrev, pRow, ring);

            int[] idx = _uRowIdx;
            R[] val = _uRowVal;

            for (; i < k; ++i, ++j)
            {
                val[j] = val[i];
                idx[j] = idx[i];
            }
        }

        Debug.Assert(_uRowStart[_uRowPrev[_thedim]] + _uRowMax[_uRowPrev[_thedim]] == _uRowUsed);
    }

    /// <summary>Perform garbage collection on column file (indices only)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void PackColumns()
    {
        int n, i, j, lCol;
        int[] next = _uColNext;
        int list = _thedim;

        int[] lCidx = _uColIdx;
        int[] lClen = _uColLen;
        int[] lCmax = _uColMax;
        int[] lCbeg = _uColStart;

        n = 0;

        for (int ring = next[list]; ring != list; ring = next[ring])
        {
            lCol = ring;

            if (lCbeg[lCol] != n)
            {
                do
                {
                    lCol = ring;
                    i = lCbeg[lCol];
                    lCbeg[lCol] = n;
                    lCmax[lCol] = lClen[lCol];
                    j = i + lClen[lCol];

                    for (; i < j; ++i)
                        lCidx[n++] = lCidx[i];

                    ring = next[ring];
                }
                while (ring != list);

                goto TerminatePackColumns;
            }

            n += lClen[lCol];
            lCmax[lCol] = lClen[lCol];
        }

    TerminatePackColumns:
        _uColUsed = n;
        _uColMax[_thedim] = 0;
    }

    /// <summary>Make column col of fac large enough to hold len nonzeros.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void RemaxCol(int pCol, int len)
    {
        Debug.Assert(_uColMax[pCol] < len);

        if (_uColNext[pCol] == _thedim) // last in column file
        {
            int delta = len - _uColMax[pCol];

            if (delta > _uColSize - _uColUsed)
            {
                PackColumns();
                delta = len - _uColMax[pCol];

                if (_uColSize < double.CreateTruncating(_colMemMult) * _uColUsed + len)
                    MinColMem(2 * _uColUsed + len);
            }

            Debug.Assert(delta <= _uColSize - _uColUsed, "ERROR: could not allocate memory for column file");

            _uColUsed += delta;
            _uColMax[pCol] = len;
        }
        else // move column to end of column file
        {
            int i, j, k;

            if (len > _uColSize - _uColUsed)
            {
                PackColumns();

                if (_uColSize < double.CreateTruncating(_colMemMult) * _uColUsed + len)
                    MinColMem(2 * _uColUsed + len);
            }

            Debug.Assert(len <= _uColSize - _uColUsed, "ERROR: could not allocate memory for column file");

            j = _uColUsed;
            i = _uColStart[pCol];
            k = _uColLen[pCol] + i;
            _uColStart[pCol] = j;
            _uColUsed += len;

            _uColMax[_uColPrev[pCol]] += _uColMax[pCol];
            _uColMax[pCol] = len;
            RemoveDR(_uColNext, _uColPrev, pCol);
            int ring = _uColPrev[_thedim];
            Init2DR(_uColNext, _uColPrev, pCol, ring);

            int[] idx = _uColIdx;

            for (; i < k; ++i)
                idx[j++] = idx[i];
        }
    }

    /// <summary>Make column col of fac large enough to hold len nonzeros (including values).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ForestReMaxCol(int pCol, int len)
    {
        Debug.Assert(_uColMax[pCol] < len);

        if (_uColNext[pCol] == _thedim) // last in column file
        {
            int delta = len - _uColMax[pCol];

            if (delta > _uColSize - _uColUsed)
            {
                ForestPackColumns();
                delta = len - _uColMax[pCol];

                if (_uColSize < double.CreateTruncating(_colMemMult) * _uColUsed + len)
                    ForestMinColMem((int)(double.CreateTruncating(_colMemMult) * _uColUsed + len));
            }

            Debug.Assert(delta <= _uColSize - _uColUsed, "ERROR: could not allocate memory for column file");

            _uColUsed += delta;
            _uColMax[pCol] = len;
        }
        else // move column to end of column file
        {
            int i, j, k;

            if (len > _uColSize - _uColUsed)
            {
                ForestPackColumns();

                if (_uColSize < double.CreateTruncating(_colMemMult) * _uColUsed + len)
                    ForestMinColMem((int)(double.CreateTruncating(_colMemMult) * _uColUsed + len));
            }

            Debug.Assert(len <= _uColSize - _uColUsed, "ERROR: could not allocate memory for column file");

            j = _uColUsed;
            i = _uColStart[pCol];
            k = _uColLen[pCol] + i;
            _uColStart[pCol] = j;
            _uColUsed += len;

            _uColMax[_uColPrev[pCol]] += _uColMax[pCol];
            _uColMax[pCol] = len;
            RemoveDR(_uColNext, _uColPrev, pCol);
            int ring = _uColPrev[_thedim];
            Init2DR(_uColNext, _uColPrev, pCol, ring);

            int[] idx = _uColIdx;
            R[] val = _uColVal;

            for (; i < k; ++i)
            {
                val[j] = val[i];
                idx[j++] = idx[i];
            }
        }
    }

    // -------------------------------------------------------------------------------------------
    // Updates
    // -------------------------------------------------------------------------------------------

    /// <summary>Performs the Forest-Tomlin update.</summary>
    protected void ForestUpdate(int pCol, R[] pWork, int num, int[]? nonz)
    {
        int i, j, k, h, m, n;
        int ll, c, r, rowno;
        R x;

        R[] lval;
        int[] lidx;

        R[] cval;
        int[] cidx = _uColIdx;
        int[] cmax = _uColMax;
        int[] clen = _uColLen;
        int[] cbeg = _uColStart;

        R[] rval = _uRowVal;
        int[] ridx = _uRowIdx;
        int[] rmax = _uRowMax;
        int[] rlen = _uRowLen;
        int[] rbeg = _uRowStart;

        int[] rperm = _rowPerm;
        int[] rorig = _rowOrig;
        int[] cperm = _colPerm;
        int[] corig = _colOrig;

        R lMaxabs = _maxabs;
        int dim = _thedim;
        R epsUpdate = Num<R>.From(_tolerances!.EpsilonUpdate);

        // Remove column p_col from U
        j = cbeg[pCol];
        i = clen[pCol];
        _nzCnt -= i;

        for (i += j - 1; i >= j; --i)
        {
            m = cidx[i]; // remove column p_col from row m
            k = rbeg[m];
            h = --rlen[m] + k; // decrease row length

            while (ridx[k] != pCol)
                ++k;

            Debug.Assert(k <= h); // k is the position of p_col, h is last position

            ridx[k] = ridx[h]; // store last index at the position of p_col
            rval[k] = rval[h];
        }

        // Insert new vector column p_col thereby determining the highest permuted row index r.
        Debug.Assert(num != 0);

        if (num != 0)
        {
            Debug.Assert(nonz != null);

            clen[pCol] = 0;

            if (num > cmax[pCol])
                ForestReMaxCol(pCol, num);

            cidx = _uColIdx;
            cval = _uColVal;
            k = cbeg[pCol];
            r = 0;

            for (j = 0; j < num; ++j)
            {
                i = nonz![j];
                x = pWork[i];
                pWork[i] = R.Zero;

                if (Spx.IsNotZero(x, epsUpdate))
                {
                    if (R.Abs(x) > lMaxabs)
                        lMaxabs = R.Abs(x);

                    // insert to column file
                    Debug.Assert(k - cbeg[pCol] < cmax[pCol]);
                    cval[k] = x;
                    cidx[k++] = i;

                    // insert to row file
                    if (rmax[i] <= rlen[i])
                    {
                        RemaxRow(i, rlen[i] + 1);
                        rval = _uRowVal;
                        ridx = _uRowIdx;
                    }

                    h = rbeg[i] + rlen[i]++;
                    rval[h] = x;
                    ridx[h] = pCol;

                    // check permuted row index
                    if (rperm[i] > r)
                        r = rperm[i];
                }
            }

            _nzCnt += clen[pCol] = k - cbeg[pCol];
        }
        else
        {
            cidx = _uColIdx;
            cval = _uColVal;
            k = cbeg[pCol];
            j = k + cmax[pCol];
            r = 0;

            for (i = 0; i < dim; ++i)
            {
                x = pWork[i];
                pWork[i] = R.Zero;

                if (Spx.IsNotZero(x, epsUpdate))
                {
                    if (R.Abs(x) > lMaxabs)
                        lMaxabs = R.Abs(x);

                    // insert to column file
                    if (k >= j)
                    {
                        clen[pCol] = k - cbeg[pCol];
                        ForestReMaxCol(pCol, dim - i);
                        cidx = _uColIdx;
                        cval = _uColVal;
                        k = cbeg[pCol];
                        j = k + cmax[pCol];
                        k += clen[pCol];
                    }

                    Debug.Assert(k - cbeg[pCol] < cmax[pCol]);
                    cval[k] = x;
                    cidx[k++] = i;

                    // insert to row file
                    if (rmax[i] <= rlen[i])
                    {
                        RemaxRow(i, rlen[i] + 1);
                        rval = _uRowVal;
                        ridx = _uRowIdx;
                    }

                    h = rbeg[i] + rlen[i]++;
                    rval[h] = x;
                    ridx[h] = pCol;

                    // check permuted row index
                    if (rperm[i] > r)
                        r = rperm[i];
                }
            }

            _nzCnt += clen[pCol] = k - cbeg[pCol];

            if (cbeg[pCol] + cmax[pCol] == _uColUsed)
            {
                _uColUsed -= cmax[pCol];
                cmax[pCol] = clen[pCol];
                _uColUsed += cmax[pCol];
            }
        }

        c = cperm[pCol];

        if (r > c) // Forest Tomlin update
        {
            // update permutations
            j = rorig[c];
            Array.Copy(rorig, c + 1, rorig, c, r - c);
            rorig[r] = j;

            for (i = c; i <= r; ++i)
                rperm[rorig[i]] = i;

            j = corig[c];
            Array.Copy(corig, c + 1, corig, c, r - c);
            corig[r] = j;

            for (i = c; i <= r; ++i)
                cperm[corig[i]] = i;

            rowno = rorig[r];
            j = rbeg[rowno];
            i = rlen[rowno];
            _nzCnt -= i;

            if (i < VerySparseFactor * (dim - c)) // few nonzeros to be eliminated
            {
                // move row r from U to p_work
                num = 0;

                for (i += j - 1; i >= j; --i)
                {
                    k = ridx[i];
                    pWork[k] = rval[i];
                    EnQueueMin(nonz!, ref num, cperm[k]);
                    m = --clen[k] + cbeg[k];

                    for (h = m; cidx[h] != rowno; --h)
                    {
                    }

                    cidx[h] = cidx[m];
                    cval[h] = cval[m];
                }

                // Eliminate row r from U to L file
                ll = MakeLvec(r - c, rowno);
                lval = _lVal;
                lidx = _lIdx;

                while (num != 0)
                {
                    i = DeQueueMin(nonz!, ref num);

                    if (i == r)
                        break;

                    k = corig[i];

                    if (pWork[k] == R.Zero)
                    {
                        pWork[k] = R.Zero;
                        continue;
                    }

                    n = rorig[i];
                    x = pWork[k] * _diag[n];
                    lidx[ll] = n;
                    lval[ll] = x;
                    pWork[k] = R.Zero;
                    ll++;

                    if (R.Abs(x) > lMaxabs)
                        lMaxabs = R.Abs(x);

                    j = rbeg[n];
                    m = rlen[n] + j;

                    for (; j < m; ++j)
                    {
                        int jj = ridx[j];
                        R y = pWork[jj];

                        if (Spx.IsPlusZero(y))
                            EnQueueMin(nonz!, ref num, cperm[jj]);

                        y -= x * rval[j];
                        pWork[jj] = y != R.Zero ? y : Num<R>.NegZero;
                    }
                }

                // C++ uses a possibly stale pointer to l.start here; l.start is re-fetched
                if (_lStart[_lFirstUnused - 1] == ll)
                    _lFirstUnused--;
                else
                    _lStart[_lFirstUnused] = ll;

                // Set diagonal value
                k = corig[r];
                x = pWork[k];
                pWork[k] = R.Zero;

                if (x == R.Zero)
                {
                    _stat = SLinSolverStatus.Singular;
                    throw new SPxStatusException("XFORE01 The loaded matrix is singular");
                }

                Debug.Assert(i == r);
                _diag[rowno] = R.One / x;

                // make row large enough to fit all nonzeros.
                if (rmax[rowno] < num)
                {
                    rlen[rowno] = 0;
                    RemaxRow(rowno, num);
                    rval = _uRowVal;
                    ridx = _uRowIdx;
                }

                _nzCnt += num;

                // Insert work to updated row thereby clearing work;
                n = rbeg[rowno];

                for (i = 0; i < num; ++i)
                {
                    j = corig[nonz![i]];
                    x = pWork[j];

                    if (x != R.Zero)
                    {
                        if (R.Abs(x) > lMaxabs)
                            lMaxabs = R.Abs(x);

                        ridx[n] = j;
                        rval[n] = x;
                        ++n;

                        // insert new elements to column file
                        if (clen[j] >= cmax[j])
                        {
                            ForestReMaxCol(j, clen[j] + 1);
                            cidx = _uColIdx;
                            cval = _uColVal;
                        }

                        cval[cbeg[j] + clen[j]] = x;
                        cidx[cbeg[j] + clen[j]++] = rowno;
                    }

                    pWork[j] = R.Zero;
                }

                rlen[rowno] = n - rbeg[rowno];
            }
            else // few nonzeros to be eliminated
            {
                // move row r from U to p_work
                for (i += j - 1; i >= j; --i)
                {
                    k = ridx[i];
                    pWork[k] = rval[i];
                    m = --clen[k] + cbeg[k];

                    for (h = m; cidx[h] != rowno; --h)
                    {
                    }

                    cidx[h] = cidx[m];
                    cval[h] = cval[m];
                }

                // Eliminate row r from U to L file
                ll = MakeLvec(r - c, rowno);
                lval = _lVal;
                lidx = _lIdx;

                for (i = c; i < r; ++i)
                {
                    k = corig[i];

                    if (pWork[k] != R.Zero)
                    {
                        n = rorig[i];
                        x = pWork[k] * _diag[n];
                        lidx[ll] = n;
                        lval[ll] = x;
                        ll++;

                        if (R.Abs(x) > lMaxabs)
                            lMaxabs = R.Abs(x);

                        j = rbeg[n];
                        m = rlen[n] + j;

                        for (; j < m; ++j)
                            pWork[ridx[j]] -= x * rval[j];
                    }

                    pWork[k] = R.Zero;
                }

                if (_lStart[_lFirstUnused - 1] == ll)
                    _lFirstUnused--;
                else
                    _lStart[_lFirstUnused] = ll;

                // Set diagonal value
                k = corig[r];
                x = pWork[k];
                pWork[k] = R.Zero;

                if (x == R.Zero)
                {
                    _stat = SLinSolverStatus.Singular;
                    throw new SPxStatusException("XFORE02 The loaded matrix is singular");
                }

                _diag[rowno] = R.One / x;

                // count remaining nonzeros in work and make row large enough to fit all nonzeros.
                n = 0;

                for (i = r + 1; i < dim; ++i)
                    if (pWork[corig[i]] != R.Zero)
                        n++;

                if (rmax[rowno] < n)
                {
                    rlen[rowno] = 0;
                    RemaxRow(rowno, n);
                    rval = _uRowVal;
                    ridx = _uRowIdx;
                }

                _nzCnt += n;

                // Insert p_work to updated row thereby clearing p_work;
                n = rbeg[rowno];

                for (i = r + 1; i < dim; ++i)
                {
                    j = corig[i];
                    x = pWork[j];

                    if (x != R.Zero)
                    {
                        if (R.Abs(x) > lMaxabs)
                            lMaxabs = R.Abs(x);

                        ridx[n] = j;
                        rval[n] = x;
                        ++n;

                        // insert new elements to column file
                        if (clen[j] >= cmax[j])
                        {
                            ForestReMaxCol(j, clen[j] + 1);
                            cidx = _uColIdx;
                            cval = _uColVal;
                        }

                        cval[cbeg[j] + clen[j]] = x;
                        cidx[cbeg[j] + clen[j]++] = rowno;
                    }

                    pWork[j] = R.Zero;
                }

                rlen[rowno] = n - rbeg[rowno];
            }
        }
        else if (r == c)
        {
            // Move diagonal element to diag. Note, that it must be the last element, since it has just been inserted above.
            rowno = rorig[r];
            i = rbeg[rowno] + --rlen[rowno];
            _diag[rowno] = R.One / rval[i];

            for (j = i = --clen[pCol] + cbeg[pCol]; cidx[i] != rowno; --i)
            {
            }

            cidx[i] = cidx[j];
            cval[i] = cval[j];
        }
        else // r < c
        {
            _stat = SLinSolverStatus.Singular;
            throw new SPxStatusException("XFORE03 The loaded matrix is singular");
        }

        _maxabs = lMaxabs;

        Debug.Assert(IsConsistent());
        _stat = SLinSolverStatus.OK;
    }

    /// <summary>ETA update (clears p_work).</summary>
    protected void Update(int pCol, R[] pWork, int[] pIdx, int num)
    {
        int ll, i, j;
        R x, rezi;

        Debug.Assert(pWork[pCol] != R.Zero);
        rezi = R.One / pWork[pCol];
        pWork[pCol] = R.Zero;

        ll = MakeLvec(num, pCol);
        R[] lval = _lVal;
        int[] lidx = _lIdx;

        for (i = num - 1; (j = pIdx[i]) != pCol; --i)
        {
            lidx[ll] = j;
            lval[ll] = rezi * pWork[j];
            pWork[j] = R.Zero;
            ++ll;
        }

        lidx[ll] = pCol;
        lval[ll] = R.One - rezi;
        ++ll;

        for (--i; i >= 0; --i)
        {
            j = pIdx[i];
            lidx[ll] = j;
            lval[ll] = x = rezi * pWork[j];
            pWork[j] = R.Zero;
            ++ll;

            if (R.Abs(x) > _maxabs)
                _maxabs = R.Abs(x);
        }

        _stat = SLinSolverStatus.OK;
    }

    /// <summary>ETA update (does not clear p_work).</summary>
    protected void UpdateNoClear(int pCol, R[] pWork, int[] pIdx, int num)
    {
        int ll, i, j;
        R x, rezi;

        Debug.Assert(pWork[pCol] != R.Zero);
        rezi = R.One / pWork[pCol];
        ll = MakeLvec(num, pCol);
        R[] lval = _lVal;
        int[] lidx = _lIdx;

        for (i = num - 1; (j = pIdx[i]) != pCol; --i)
        {
            lidx[ll] = j;
            lval[ll] = rezi * pWork[j];
            ++ll;
        }

        lidx[ll] = pCol;
        lval[ll] = R.One - rezi;
        ++ll;

        for (--i; i >= 0; --i)
        {
            j = pIdx[i];
            lidx[ll] = j;
            lval[ll] = x = rezi * pWork[j];
            ++ll;

            if (R.Abs(x) > _maxabs)
                _maxabs = R.Abs(x);
        }

        _stat = SLinSolverStatus.OK;
    }

    // -------------------------------------------------------------------------------------------
    // Factorization
    // -------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void InitFactorMatrix(SVectorBase<R>[] vec, R eps)
    {
        R x;
        int m;
        int tot;
        SVectorBase<R> psv;
        int[] sing = _sMark;

        // Initialize: u.row.max[i] counts nonzeros in row i
        for (int i = 0; i < _thedim; i++)
            _uRowMax[i] = _uRowLen[i] = 0;

        tot = 0;

        for (int i = 0; i < _thedim; i++)
        {
            int k;

            psv = vec[i];
            k = psv.Size;

            if (k > 1)
            {
                tot += k;

                for (int j = 0; j < k; ++j)
                    _uRowMax[psv.Index(j)]++;
            }
            else if (k == 0)
            {
                _stat = SLinSolverStatus.Singular;
                return;
            }
        }

        // Resize nonzero memory if necessary
        MinRowMem((int)(double.CreateTruncating(_rowMemMult) * tot));
        MinColMem((int)(double.CreateTruncating(_colMemMult) * tot));
        MinLMem((int)(double.CreateTruncating(_lMemMult) * tot));

        // Initialize: u.row.start, rings
        _uRowStart[0] = 0;

        int[] rnext = _uRowNext, rprev = _uRowPrev;
        int[] cnext = _uColNext, cprev = _uColPrev;
        int lastrring = _thedim;
        rnext[lastrring] = 0;
        int lastcring = _thedim;
        cnext[lastcring] = 0;

        m = 0;

        for (int i = 0; i < _thedim; i++)
        {
            _uRowStart[i] = m;
            m += _uRowMax[i];

            rprev[i] = lastrring;
            rnext[lastrring] = i;
            lastrring = i;

            cprev[i] = lastcring;
            cnext[lastcring] = i;
            lastcring = i;
        }

        _uRowStart[_thedim] = 0;
        _uRowMax[_thedim] = 0;
        _uRowUsed = m;

        rnext[lastrring] = _thedim;
        rprev[_thedim] = lastrring;

        cnext[lastcring] = _thedim;
        cprev[_thedim] = lastcring;

        // Copy matrix to row and column file, excluding and marking column singletons!
        m = 0;
        _stage = 0;

        _initMaxabs = R.Zero;

        for (int i = 0; i < _thedim; i++)
        {
            int nnonzeros;

            psv = vec[i];
            _uColStart[i] = m;

            // check whether number of nonzeros above tolerance is 0, 1 or >= 2
            nnonzeros = 0;

            for (int j = 0; j < psv.Size && nnonzeros <= 1; j++)
            {
                if (Spx.IsNotZero(psv.Value(j), eps))
                    nnonzeros++;
            }

            // basis is singular due to empty column
            if (nnonzeros == 0)
            {
                _stat = SLinSolverStatus.Singular;
                return;
            }
            // exclude column singletons
            else if (nnonzeros == 1)
            {
                int j;

                // find nonzero
                for (j = 0; Spx.IsZero(psv.Value(j), eps); j++)
                {
                }

                Debug.Assert(j < psv.Size);

                // basis is singular due to two linearly dependent column singletons
                if (_rowPerm[psv.Index(j)] >= 0)
                {
                    _stat = SLinSolverStatus.Singular;
                    return;
                }

                // update maximum absolute nonzero value
                x = psv.Value(j);

                if (R.Abs(x) > _initMaxabs)
                    _initMaxabs = R.Abs(x);

                // permute to front and mark as singleton
                SetPivot(_stage, i, psv.Index(j), x);

                sing[_stage] = i;
                _stage++;

                // set column length to zero
                _sCact[i] = _uColLen[i] = _uColMax[i] = 0;
            }
            // add to active matrix if not a column singleton
            else
            {
                int end;
                int k;

                // go through all nonzeros in column
                Debug.Assert(nnonzeros >= 2);
                nnonzeros = 0;

                for (int j = 0; j < psv.Size; j++)
                {
                    x = psv.Value(j);

                    if (Spx.IsNotZero(x, eps))
                    {
                        // add to column array
                        k = psv.Index(j);
                        _uColIdx[m] = k;
                        m++;

                        // add to row array
                        end = _uRowStart[k] + _uRowLen[k];
                        _uRowIdx[end] = i;
                        _uRowVal[end] = x;
                        _uRowLen[k]++;

                        // update maximum absolute nonzero value
                        if (R.Abs(x) > _initMaxabs)
                            _initMaxabs = R.Abs(x);

                        nnonzeros++;
                    }
                }

                Debug.Assert(nnonzeros >= 2);

                // set column length
                _sCact[i] = _uColLen[i] = _uColMax[i] = nnonzeros;
            }
        }

        _uColUsed = m;
    }

    /// <summary>Remove column singletons</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ColSingletons()
    {
        int i, j, k, n;
        int len;
        int pCol, pRow, newrow;
        int[] rorig = _rowOrig;
        int[] rperm = _rowPerm;
        int[] sing = _sMark;

        // Iteratively update column counts due to removed column singletons thereby removing new arising columns
        // singletons and computing the index of the first row singleton (-1) until no more can be found.
        for (i = 0; i < _stage; ++i)
        {
            pRow = rorig[i];
            Debug.Assert(pRow >= 0);
            int idxBase = _uRowStart[pRow];
            len = _uRowLen[pRow];

            for (j = 0; j < len; ++j)
            {
                // Move pivotal nonzeros to front of column.
                pCol = _uRowIdx[idxBase + j];
                Debug.Assert(_sCact[pCol] > 0);

                n = _uColStart[pCol] + _uColLen[pCol] - _sCact[pCol];

                for (k = n; _uColIdx[k] != pRow; ++k)
                {
                }

                Debug.Assert(k < _uColStart[pCol] + _uColLen[pCol]);
                _uColIdx[k] = _uColIdx[n];
                _uColIdx[n] = pRow;

                n = --_sCact[pCol]; // column nonzeros of ACTIVE matrix

                if (n == 1) // Here is another singleton
                {
                    newrow = _uColIdx[--_uColLen[pCol] + _uColStart[pCol]];

                    // Ensure, matrix not singular
                    if (rperm[newrow] >= 0)
                    {
                        _stat = SLinSolverStatus.Singular;
                        return;
                    }

                    // Find singleton in row.
                    n = _uRowStart[newrow] + --_uRowLen[newrow];

                    for (k = n; _uRowIdx[k] != pCol; --k)
                    {
                    }

                    // Remove singleton from column.
                    SetPivot(_stage, pCol, newrow, _uRowVal[k]);
                    sing[_stage++] = pCol;

                    // Move pivot element to diag.
                    _uRowVal[k] = _uRowVal[n];
                    _uRowIdx[k] = _uRowIdx[n];
                }
                else if (n == 0)
                {
                    _stat = SLinSolverStatus.Singular;
                    return;
                }
            }
        }

        Debug.Assert(_stage <= _thedim);
    }

    /// <summary>Remove row singletons</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void RowSingletons()
    {
        R pval;
        int i, j, k, ll, r;
        int pRow, pCol, len, rs, lk;
        int[] rperm = _rowPerm;
        int[] sing = _sMark;

        // Mark row singletons
        rs = _stage;

        for (i = 0; i < _thedim; ++i)
        {
            if (rperm[i] < 0 && _uRowLen[i] == 1)
                sing[_stage++] = i;
        }

        // Eliminate row singletons, thereby marking newly arising ones until no more can be found.
        for (; rs < _stage; ++rs)
        {
            // Move pivot element from row file to diag
            pRow = sing[rs];
            j = _uRowStart[pRow];
            pCol = _uRowIdx[j];
            pval = _uRowVal[j];
            SetPivot(rs, pCol, pRow, pval);
            _uRowLen[pRow] = 0;

            // Remove pivot column from working matrix thereby building up L vector.
            int idxBase = _uColStart[pCol];
            i = _sCact[pCol]; // nr. nonzeros of new L vector
            lk = MakeLvec(i - 1, pRow);
            len = _uColLen[pCol];
            i = _uColLen[pCol] -= i; // remove pivot column from U

            for (; i < len; ++i)
            {
                r = _uColIdx[idxBase + i];

                if (r != pRow)
                {
                    // Find pivot column in row.
                    ll = --_uRowLen[r];
                    k = _uRowStart[r] + ll;

                    for (j = k; _uRowIdx[j] != pCol; --j)
                    {
                    }

                    Debug.Assert(k >= _uRowStart[r]);

                    // Initialize L vector
                    _lIdx[lk] = r;
                    _lVal[lk] = _uRowVal[j] / pval;
                    ++lk;

                    // Remove pivot column from row.
                    _uRowIdx[j] = _uRowIdx[k];
                    _uRowVal[j] = _uRowVal[k];

                    // Check new row length.
                    if (ll == 1) // new row singleton
                        sing[_stage++] = r;
                    else if (ll == 0) // singular matrix
                    {
                        _stat = SLinSolverStatus.Singular;
                        return;
                    }
                }
            }
        }
    }

    /// <summary>Init nonzero number Ring lists required for selecting the pivot elements.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void InitFactorRings()
    {
        int i;
        int[] rperm = _rowPerm;
        int[] cperm = _colPerm;

        Debug.Assert(_thedim >= 0);

        // allocate the node pool: pivot_col | pivot_colNZ | pivot_row | pivot_rowNZ | pivots
        int n1 = _thedim + 1;
        _pColNZ = n1;
        _pRow = 2 * n1;
        _pRowNZ = 3 * n1;
        _pPivots = 4 * n1;
        int total = 4 * n1 + 1;
        if (_pr.Length < total)
            _pr = new PNode[total];

        for (i = _thedim - _stage; i >= 0; --i)
        {
            PInit(PivotColNZ(i));
            PInit(PivotRowNZ(i));
        }

        for (i = 0; i < _thedim; ++i)
        {
            if (rperm[i] < 0)
            {
                if (_uRowLen[i] <= 0)
                {
                    _stat = SLinSolverStatus.Singular;
                    return;
                }

                PInit2(PivotRow(i), PivotRowNZ(_uRowLen[i]));
                _pr[PivotRow(i)].Idx = i;
                _sMax[i] = Num<R>.MinusOne;
            }

            if (cperm[i] < 0)
            {
                if (_sCact[i] <= 0)
                {
                    _stat = SLinSolverStatus.Singular;
                    return;
                }

                PInit2(PivotCol(i), PivotColNZ(_sCact[i]));
                _pr[PivotCol(i)].Idx = i;
                _sMark[i] = 0;
            }
        }
    }

    /// <summary>Free the nonzero number rings (the node pool is kept for reuse).</summary>
    private static void FreeFactorRings()
    {
    }

    /// <summary>Eliminate all row singletons from nucleus. A row singleton may well be column singleton at the same time!</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EliminateRowSingletons()
    {
        int i, j, k, ll, r;
        int len, lk;
        int pcol, prow;
        R pval;
        int sing;
        int head = PivotRowNZ(1);

        for (sing = _pr[head].Prev; sing != head; sing = _pr[sing].Prev)
        {
            prow = _pr[sing].Idx;
            i = _uRowStart[prow];
            pcol = _uRowIdx[i];
            pval = _uRowVal[i];
            SetPivot(_stage++, pcol, prow, pval);
            _uRowLen[prow] = 0;
            PRemove(PivotCol(pcol));

            // Eliminate pivot column and build L vector.
            i = _sCact[pcol];

            if (i > 1)
            {
                int idxBase = _uColStart[pcol];
                len = _uColLen[pcol];
                lk = MakeLvec(i - 1, prow);
                i = _uColLen[pcol] -= i;

                for (; (r = _uColIdx[idxBase + i]) != prow; ++i)
                {
                    // Find pivot column in row.
                    ll = --_uRowLen[r];
                    k = _uRowStart[r] + ll;

                    for (j = k; _uRowIdx[j] != pcol; --j)
                    {
                    }

                    Debug.Assert(j >= _uRowStart[r]);

                    // Initialize L vector
                    _lIdx[lk] = r;
                    _lVal[lk] = _uRowVal[j] / pval;
                    ++lk;

                    // Remove pivot column from row.
                    _uRowIdx[j] = _uRowIdx[k];
                    _uRowVal[j] = _uRowVal[k];

                    // Move column to appropriate nonzero ring.
                    PRemove(PivotRow(r));
                    PInit2(PivotRow(r), PivotRowNZ(ll));
                    Debug.Assert(_rowPerm[r] < 0);
                    _sMax[r] = Num<R>.MinusOne;
                }

                // skip pivot element
                Debug.Assert(i < len, "ERROR: pivot column does not contain pivot row");

                for (++i; i < len; ++i)
                {
                    // Find pivot column in row.
                    r = _uColIdx[idxBase + i];
                    ll = --_uRowLen[r];
                    k = _uRowStart[r] + ll;

                    for (j = k; _uRowIdx[j] != pcol; --j)
                    {
                    }

                    Debug.Assert(j >= _uRowStart[r]);

                    // Initialize L vector
                    _lIdx[lk] = r;
                    _lVal[lk] = _uRowVal[j] / pval;
                    ++lk;

                    // Remove pivot column from row.
                    _uRowIdx[j] = _uRowIdx[k];
                    _uRowVal[j] = _uRowVal[k];

                    // Move column to appropriate nonzero ring.
                    PRemove(PivotRow(r));
                    PInit2(PivotRow(r), PivotRowNZ(ll));
                    Debug.Assert(_rowPerm[r] < 0);
                    _sMax[r] = Num<R>.MinusOne;
                }
            }
            else
                _uColLen[pcol] -= i;
        }

        PInit(head);
    }

    /// <summary>Eliminate all column singletons from nucleus.</summary>
    private void EliminateColSingletons()
    {
        int i, j, k, m, c;
        int pcol, prow;
        int sing;
        int head = PivotColNZ(1);

        for (sing = _pr[head].Prev; sing != head; sing = _pr[sing].Prev)
        {
            // Find pivot value
            pcol = _pr[sing].Idx;
            j = --_uColLen[pcol] + _uColStart[pcol]; // remove pivot column
            prow = _uColIdx[j];
            PRemove(PivotRow(prow));

            j = --_uRowLen[prow] + _uRowStart[prow];

            for (i = j; (c = _uRowIdx[i]) != pcol; --i)
            {
                m = _uColLen[c] + _uColStart[c] - _sCact[c]--;

                for (k = m; _uColIdx[k] != prow; ++k)
                {
                }

                _uColIdx[k] = _uColIdx[m];
                _uColIdx[m] = prow;

                m = _sCact[c];
                PRemove(PivotCol(c));
                PInit2(PivotCol(c), PivotColNZ(m));
                Debug.Assert(_colPerm[c] < 0);
            }

            // remove pivot element from pivot row
            SetPivot(_stage++, pcol, prow, _uRowVal[i]);
            _uRowIdx[i] = _uRowIdx[j];
            _uRowVal[i] = _uRowVal[j];

            j = _uRowStart[prow];

            for (--i; i >= j; --i)
            {
                c = _uRowIdx[i];
                m = _uColLen[c] + _uColStart[c] - _sCact[c]--;

                for (k = m; _uColIdx[k] != prow; ++k)
                {
                }

                _uColIdx[k] = _uColIdx[m];
                _uColIdx[m] = prow;

                m = _sCact[c];
                PRemove(PivotCol(c));
                PInit2(PivotCol(c), PivotColNZ(m));
                Debug.Assert(_colPerm[c] < 0);
            }
        }

        PInit(head);
    }

    /// <summary>Select pivot elements</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SelectPivots(R threshold)
    {
        int ii;
        int i;
        int j;
        int k;
        int ll = -1; // This value should never be used.
        int kk;
        int m;
        int count;
        int num;
        int rw = -1; // This value should never be used.
        int cl = -1; // This value should never be used.
        int len;
        int beg;
        R lMaxabs;
        R x = R.Zero; // This value should never be used.
        int mkwtz;
        int candidates;

        candidates = _thedim - _stage - 1;

        if (candidates > 4)
            candidates = 4;

        num = 0;

        count = 2;

        for (;;)
        {
            ii = -1;

            if (_pr[PivotRowNZ(count)].Next != PivotRowNZ(count))
            {
                rw = _pr[_pr[PivotRowNZ(count)].Next].Idx;
                beg = _uRowStart[rw];
                len = _uRowLen[rw] + beg - 1;

                // set l_maxabs to maximum absolute value in row
                if ((lMaxabs = _sMax[rw]) < R.Zero)
                {
                    lMaxabs = R.Abs(_uRowVal[len]);

                    for (i = len - 1; i >= beg; --i)
                        if (lMaxabs < R.Abs(_uRowVal[i]))
                            lMaxabs = R.Abs(_uRowVal[i]);

                    _sMax[rw] = lMaxabs; // ##### door
                }

                lMaxabs *= threshold;

                // select pivot element with lowest markowitz number in row
                mkwtz = _thedim + 1;

                for (i = len; i >= beg; --i)
                {
                    k = _uRowIdx[i];
                    j = _sCact[k];
                    x = _uRowVal[i];

                    if (j < mkwtz && R.Abs(x) > lMaxabs)
                    {
                        mkwtz = j;
                        cl = k;
                        ii = i;

                        if (j <= count) // ##### door
                            break;
                    }
                }
            }
            else if (_pr[PivotColNZ(count)].Next != PivotColNZ(count))
            {
                cl = _pr[_pr[PivotColNZ(count)].Next].Idx;
                beg = _uColStart[cl];
                len = _uColLen[cl] + beg - 1;
                beg = len - _sCact[cl] + 1;
                Debug.Assert(count == _sCact[cl]);

                // select pivot element with lowest markowitz number in column
                mkwtz = _thedim + 1;

                for (i = len; i >= beg; --i)
                {
                    k = _uColIdx[i];
                    j = _uRowLen[k];

                    if (j < mkwtz)
                    {
                        // ensure that element (cl,k) is stable.
                        if (_sMax[k] > R.Zero)
                        {
                            // case 1: l_maxabs is known
                            for (m = _uRowStart[k], kk = m + _uRowLen[k] - 1; kk >= m; --kk)
                            {
                                if (_uRowIdx[kk] == cl)
                                {
                                    x = _uRowVal[kk];
                                    ll = kk;
                                    break;
                                }
                            }

                            lMaxabs = _sMax[k];
                        }
                        else
                        {
                            // case 2: l_maxabs needs to be computed
                            m = _uRowStart[k];
                            lMaxabs = R.Abs(_uRowVal[m]);

                            for (kk = m + _uRowLen[k] - 1; kk >= m; --kk)
                            {
                                if (lMaxabs < R.Abs(_uRowVal[kk]))
                                    lMaxabs = R.Abs(_uRowVal[kk]);

                                if (_uRowIdx[kk] == cl)
                                {
                                    x = _uRowVal[kk];
                                    ll = kk;
                                    break;
                                }
                            }

                            for (--kk; kk > m; --kk)
                            {
                                if (lMaxabs < R.Abs(_uRowVal[kk]))
                                    lMaxabs = R.Abs(_uRowVal[kk]);
                            }

                            _sMax[k] = lMaxabs;
                        }

                        lMaxabs *= threshold;

                        if (R.Abs(x) > lMaxabs)
                        {
                            mkwtz = j;
                            rw = k;
                            ii = ll;

                            if (j <= count + 1)
                                break;
                        }
                    }
                }
            }
            else
            {
                ++count;
                continue;
            }

            Debug.Assert(cl >= 0);

            PRemove(PivotCol(cl));
            PInit(PivotCol(cl));

            if (ii >= 0)
            {
                // Insert element (rw, cl) in sorted pivot list.
                int pr;
                int prw = PivotRow(rw);
                _pr[prw].Pos = ii - _uRowStart[rw];
                _pr[prw].Mkwtz = mkwtz = (mkwtz - 1) * (count - 1); // ??? mkwtz originally was long,
                // maybe to avoid an overflow in this instruction?

                for (pr = _pr[_pPivots].Next; _pr[pr].Idx >= 0; pr = _pr[pr].Next)
                {
                    if (_pr[pr].Idx == rw || _pr[pr].Mkwtz >= mkwtz)
                        break;
                }

                pr = _pr[pr].Prev;

                if (_pr[pr].Idx != rw)
                {
                    PRemove(prw);
                    PInit2(prw, pr);
                }

                num++;

                if (num >= candidates)
                    break;
            }
        }

        Debug.Assert(_rowPerm[rw] < 0);
        Debug.Assert(_colPerm[cl] < 0);
    }

    /// <summary>Perform L and update loop for row r</summary>
    private int UpdateRow(int r, int lv, int prow, int pcol, R pval, R eps)
    {
        int fill;
        R x, lx;
        int c, i, j, k, ll, m, n;

        n = _uRowStart[r];
        m = --_uRowLen[r] + n;

        // compute L vector entry and and remove pivot column form row file
        for (j = m; _uRowIdx[j] != pcol; --j)
        {
        }

        lx = _uRowVal[j] / pval;
        _lVal[lv] = lx;
        _lIdx[lv] = r;
        ++lv;

        _uRowIdx[j] = _uRowIdx[m];
        _uRowVal[j] = _uRowVal[m];

        // update loop (I) and computing expected fill
        fill = _uRowLen[prow];

        for (j = m - 1; j >= n; --j)
        {
            c = _uRowIdx[j];

            if (_sMark[c] != 0)
            {
                // count fill elements.
                _sMark[c] = 0;
                --fill;

                // update row values
                x = _uRowVal[j] -= _work[c] * lx;

                if (Spx.IsZero(x, eps))
                {
                    // Eliminate zero from row r
                    --_uRowLen[r];
                    --m;
                    _uRowVal[j] = _uRowVal[m];
                    _uRowIdx[j] = _uRowIdx[m];

                    // Eliminate zero from column c
                    --_sCact[c];
                    k = --_uColLen[c] + _uColStart[c];

                    for (i = k; _uColIdx[i] != r; --i)
                    {
                    }

                    _uColIdx[i] = _uColIdx[k];
                }
            }
        }

        // create space for fill in row file
        ll = _uRowLen[r];

        if (ll + fill > _uRowMax[r])
            RemaxRow(r, ll + fill);

        ll += _uRowStart[r];

        // fill creating update loop (II)
        for (j = _uRowStart[prow], m = j + _uRowLen[prow]; j < m; ++j)
        {
            c = _uRowIdx[j];

            if (_sMark[c] != 0)
            {
                x = -_work[c] * lx;

                if (Spx.IsNotZero(x, eps))
                {
                    // produce fill element in row r
                    _uRowVal[ll] = x;
                    _uRowIdx[ll] = c;
                    ll++;
                    _uRowLen[r]++;

                    // produce fill element in column c
                    if (_uColLen[c] >= _uColMax[c])
                        RemaxCol(c, _uColLen[c] + 1);

                    _uColIdx[_uColStart[c] + _uColLen[c]++] = r;

                    _sCact[c]++;
                }
            }
            else
                _sMark[c] = 1;
        }

        // move row to appropriate list.
        PRemove(PivotRow(r));
        PInit2(PivotRow(r), PivotRowNZ(_uRowLen[r]));
        Debug.Assert(_rowPerm[r] < 0);
        _sMax[r] = Num<R>.MinusOne;

        return lv;
    }

    /// <summary>Eliminate pivot element</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EliminatePivot(int prow, int pos, R eps)
    {
        int i, j, k, m = -1;
        int lv = -1; // This value should never be used.
        int pcol;
        R pval;
        int pbeg = _uRowStart[prow];
        int plen = --_uRowLen[prow];
        int pend = pbeg + plen;

        // extract pivot element
        i = pbeg + pos;
        pcol = _uRowIdx[i];
        pval = _uRowVal[i];
        PRemove(PivotCol(pcol));
        PInit(PivotCol(pcol));

        // remove pivot from pivot row
        _uRowIdx[i] = _uRowIdx[pend];
        _uRowVal[i] = _uRowVal[pend];

        // set pivot element and construct L vector
        SetPivot(_stage++, pcol, prow, pval);

        if (_sCact[pcol] - 1 > 0)
            lv = MakeLvec(_sCact[pcol] - 1, prow);

        // init working vector, remove pivot row from working matrix and remove columns from list.
        for (i = pbeg; i < pend; ++i)
        {
            j = _uRowIdx[i];
            _sMark[j] = 1;
            _work[j] = _uRowVal[i];
            PRemove(PivotCol(j));
            m = _uColStart[j] + _uColLen[j] - _sCact[j];

            for (k = m; _uColIdx[k] != prow; ++k)
            {
            }

            _uColIdx[k] = _uColIdx[m];
            _uColIdx[m] = prow;
            _sCact[j]--;
        }

        // perform L and update loop
        for (i = _uColLen[pcol] - _sCact[pcol]; (m = _uColIdx[_uColStart[pcol] + i]) != prow; ++i)
        {
            Debug.Assert(_rowPerm[m] < 0);
            Debug.Assert(lv >= 0);
            UpdateRow(m, lv++, prow, pcol, pval, eps);
        }

        // skip pivot row
        m = _uColLen[pcol];

        for (++i; i < m; ++i)
        {
            Debug.Assert(lv >= 0);
            UpdateRow(_uColIdx[_uColStart[pcol] + i], lv++, prow, pcol, pval, eps);
        }

        // remove pivot column from column file.
        _uColLen[pcol] -= _sCact[pcol];

        // clear working vector and reinsert columns to lists
        for (i = _uRowStart[prow], pend = i + plen; i < pend; ++i)
        {
            j = _uRowIdx[i];
            _work[j] = R.Zero;
            _sMark[j] = 0;
            PInit2(PivotCol(j), PivotColNZ(_sCact[j]));
            Debug.Assert(_colPerm[j] < 0);
        }
    }

    /// <summary>Factorize nucleus.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EliminateNucleus(R eps, R threshold)
    {
        int r, c;
        int pivot;

        if (_stat == SLinSolverStatus.Singular)
            return;

        _pr[_pPivots].Mkwtz = -1;
        _pr[_pPivots].Idx = -1;
        _pr[_pPivots].Pos = -1;

        while (_stage < _thedim - 1)
        {
#if DEBUG
            for (int i = 0; i < _thedim; ++i)
                if (_colPerm[i] < 0)
                    Debug.Assert(_sMark[i] == 0);
#endif

            if (_pr[PivotRowNZ(1)].Next != PivotRowNZ(1)) // row singleton available
                EliminateRowSingletons();
            else if (_pr[PivotColNZ(1)].Next != PivotColNZ(1)) // column singleton available
                EliminateColSingletons();
            else
            {
                PInit(_pPivots);
                SelectPivots(threshold);

                Debug.Assert(_pr[_pPivots].Next != _pPivots, "ERROR: no pivot element selected");

                for (pivot = _pr[_pPivots].Next; pivot != _pPivots; pivot = _pr[pivot].Next)
                    EliminatePivot(_pr[pivot].Idx, _pr[pivot].Pos, eps);
            }

            if (_pr[PivotRowNZ(0)].Next != PivotRowNZ(0) || _pr[PivotColNZ(0)].Next != PivotColNZ(0))
            {
                _stat = SLinSolverStatus.Singular;
                return;
            }
        }

        if (_stage < _thedim)
        {
            // Eliminate remaining element. Note, that this must be both, column and row singleton.
            Debug.Assert(_pr[PivotRowNZ(1)].Next != PivotRowNZ(1), "ERROR: one row must be left");
            Debug.Assert(_pr[PivotColNZ(1)].Next != PivotColNZ(1), "ERROR: one col must be left");
            r = _pr[_pr[PivotRowNZ(1)].Next].Idx;
            c = _pr[_pr[PivotColNZ(1)].Next].Idx;
            _uRowLen[r] = 0;
            _uColLen[c]--;
            SetPivot(_stage, c, r, _uRowVal[_uRowStart[r]]);
        }
    }

    /// <summary>Setup the column values from the row file</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int SetupColVals()
    {
        int i;
        int n = _thedim;

        // (re)allocate column values filled with zeros
        if (_uColVal.Length != _uColSize)
            _uColVal = new R[_uColSize];
        else
            Array.Clear(_uColVal);

        for (i = 0; i < _thedim; i++)
            _uColLen[i] = 0;

        _maxabs = R.Zero;

        for (i = 0; i < _thedim; i++)
        {
            int k = _uRowStart[i];
            int len = _uRowLen[i];

            n += len;

            for (int p = k; p < k + len; p++)
            {
                int ci = _uRowIdx[p];
                R v = _uRowVal[p];
                Debug.Assert(ci >= 0 && ci < _thedim);
                int kk = _uColStart[ci] + _uColLen[ci];
                Debug.Assert(kk >= 0 && kk < _uColSize);
                _uColLen[ci]++;
                Debug.Assert(_uColLen[ci] <= _uColMax[ci]);

                _uColIdx[kk] = i;
                _uColVal[kk] = v;

                if (R.Abs(v) > _maxabs)
                    _maxabs = R.Abs(v);
            }
        }

        return n;
    }

    /// <summary>Setup the row representation of L (SOPLEX_WITH_L_ROWS)</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SetupRowVals()
    {
        int i, j, k, m;
        int vecs, mem;

        vecs = _lFirstUpdate;
        int[] lRowArr = _lRow;
        int[] idx = _lIdx;
        R[] val = _lVal;
        int[] beg = _lStart;
        mem = beg[vecs];

        _lRval = new R[mem];
        _lRidx = new int[mem];
        _lRbeg = new int[_thedim + 1];
        _lRorig = new int[_thedim];
        _lRperm = new int[_thedim];

        int[] lRidx = _lRidx;
        R[] lRval = _lRval;
        int[] lRbeg = _lRbeg;

        Array.Copy(_rowOrig, _lRorig, _thedim);
        Array.Copy(_rowPerm, _lRperm, _thedim);
        // l.rbeg[0..thedim] = 0 (fresh array)

        // count entries per row (l_rbeg is shifted by one)
        int ip = 0;
        for (i = mem; i-- > 0;)
            lRbeg[1 + idx[ip++]]++;

        ip = 0;

        for (m = 0, i = 0; i < _thedim; i++)
        {
            j = lRbeg[1 + i];
            lRbeg[1 + i] = m;
            m += j;
        }

        Debug.Assert(m == mem);

        for (i = j = 0; i < vecs; ++i)
        {
            m = lRowArr[i];
            Debug.Assert(ip == _lStart[i]);

            for (; j < beg[i + 1]; j++)
            {
                k = lRbeg[1 + idx[ip++]]++;
                Debug.Assert(k < mem);
                lRidx[k] = m;
                lRval[k] = val[j];
            }
        }

        Debug.Assert(_lRbeg[_thedim] == mem);
        Debug.Assert(_lRbeg[0] == 0);
    }

    /// <summary>Factorize the matrix given by the column vectors.</summary>
    protected void Factor(SVectorBase<R>[] vec, R threshold, R eps)
    {
        _factorTime.Start();

        _stat = SLinSolverStatus.OK;

        _lStart[0] = 0;
        _lFirstUpdate = 0;
        _lFirstUnused = 0;

        TempInit(_thedim);
        InitPerm();

        InitFactorMatrix(vec, eps);

        if (_stat != SLinSolverStatus.OK)
            goto Terminate;

        ColSingletons();

        if (_stat != SLinSolverStatus.OK)
            goto Terminate;

        RowSingletons();

        if (_stat != SLinSolverStatus.OK)
            goto Terminate;

        if (_stage < _thedim)
        {
            InitFactorRings();
            EliminateNucleus(eps, threshold);
            FreeFactorRings();
        }

    Terminate:

        _lFirstUpdate = _lFirstUnused;

        if (_stat == SLinSolverStatus.OK)
        {
            SetupRowVals();
            _nzCnt = SetupColVals();
        }

        _factorTime.Stop();

        _factorCount++;
    }

    /// <summary>Dump the factorization (debugging).</summary>
    public void Dump()
    {
        int i, j, k;
        OStream os = OStream.Cout;

        // Dump regular factorization
        for (i = 0; i < _thedim; ++i)
        {
            if (_rowPerm[i] >= 0)
                os.Write("DCLUFA01 diag[").Write(i).Write("]: [").Write(_colOrig[_rowPerm[i]]).Write("] = ").Write(_diag[i]).Endl();

            for (j = 0; j < _uRowLen[i]; ++j)
                os.Write("DCLUFA02   u[").Write(i).Write("]: [").Write(_uRowIdx[_uRowStart[i] + j]).Write("] = ")
                  .Write(_uRowVal[_uRowStart[i] + j]).Endl();
        }

        // Dump L factorization
        for (i = 0; i < _thedim; ++i)
        {
            for (j = 0; j < _lFirstUnused; ++j)
            {
                if (_colOrig[_rowPerm[_lRow[j]]] == i)
                {
                    os.Write("DCLUFA03 l[").Write(i).Write("]").Endl();

                    for (k = _lStart[j]; k < _lStart[j + 1]; ++k)
                        os.Write("DCLUFA04   l[").Write(k - _lStart[j]).Write("]:  [").Write(_lIdx[k]).Write("] = ").Write(_lVal[k]).Endl();

                    break;
                }
            }
        }
    }

    // -------------------------------------------------------------------------------------------
    // Memory management
    // -------------------------------------------------------------------------------------------

    /// <summary>Ensure that row memory is at least size.</summary>
    private void MinRowMem(int size)
    {
        if (_uRowSize < size)
        {
            _uRowSize = size;
            Array.Resize(ref _uRowVal, size);
            Array.Resize(ref _uRowIdx, size);
        }
    }

    /// <summary>Ensure that column memory is at least size.</summary>
    private void MinColMem(int size)
    {
        if (_uColSize < size)
        {
            _uColSize = size;
            Array.Resize(ref _uColIdx, size);
        }
    }

    /// <summary>Ensure that column memory (indices and values) is at least size.</summary>
    private void ForestMinColMem(int size)
    {
        if (_uColSize < size)
        {
            _uColSize = size;
            Array.Resize(ref _uColIdx, size);
            Array.Resize(ref _uColVal, size);
        }
    }

    /// <summary>Ensure that L memory is at least size.</summary>
    private void MinLMem(int size)
    {
        if (size > _lSize)
        {
            _lSize = (int)(0.2 * _lSize + size);
            Array.Resize(ref _lVal, _lSize);
            Array.Resize(ref _lIdx, _lSize);
        }
    }

    /// <summary>Make a new L vector of length p_len for row p_row; returns the start position.</summary>
    protected int MakeLvec(int pLen, int pRow)
    {
        if (_lFirstUnused >= _lStartSize)
        {
            _lStartSize += 100;
            Array.Resize(ref _lStart, _lStartSize);
            // C++ only grows l.start (l.row may overflow); grow l.row too
            Array.Resize(ref _lRow, _lStartSize);
        }

        int first = _lStart[_lFirstUnused];

        Debug.Assert(pLen > 0, "ERROR: no empty columns allowed in L vectors");

        MinLMem(first + pLen);
        _lRow[_lFirstUnused] = pRow;
        _lStart[++_lFirstUnused] = first + pLen;

        Debug.Assert(_lStart[_lFirstUnused] <= _lSize);
        Debug.Assert(_lFirstUnused <= _lStartSize);
        return first;
    }

    /// <summary>Consistency check.</summary>
    protected bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        if (_stat != SLinSolverStatus.OK)
            return true;
        if (_tolerances == null)
            return false;

        int i = 0;
        int ring;
        for (ring = _uColNext[_thedim]; ring != _thedim; ring = _uColNext[ring])
        {
            Debug.Assert(ring >= 0 && ring < _thedim);
            Debug.Assert(_uColNext[_uColPrev[ring]] == ring);
            if (ring != _uColNext[_thedim])
                Debug.Assert(_uColStart[_uColPrev[ring]] + _uColMax[_uColPrev[ring]] == _uColStart[ring]);
            ++i;
        }
        Debug.Assert(i == _thedim);
        Debug.Assert(_uColStart[_uColPrev[ring]] + _uColMax[_uColPrev[ring]] == _uColUsed);

        i = 0;
        for (ring = _uRowNext[_thedim]; ring != _thedim; ring = _uRowNext[ring])
        {
            Debug.Assert(ring >= 0 && ring < _thedim);
            Debug.Assert(_uRowNext[_uRowPrev[ring]] == ring);
            Debug.Assert(_uRowStart[_uRowPrev[ring]] + _uRowMax[_uRowPrev[ring]] == _uRowStart[ring]);
            ++i;
        }
        Debug.Assert(i == _thedim);
        Debug.Assert(_uRowStart[_uRowPrev[ring]] + _uRowMax[_uRowPrev[ring]] == _uRowUsed);

        for (i = 0; i < _thedim; ++i)
        {
            Debug.Assert(_uRowMax[i] >= _uRowLen[i]);
            Debug.Assert(_uColMax[i] >= _uColLen[i]);
        }
#endif
        return true;
    }
}

/// <summary>status flags of the SLinSolver class.</summary>
public enum SLinSolverStatus
{
    /// <summary>The loaded matrix allows for a factorization (it has been factorized successfully).</summary>
    OK = 0,
    /// <summary>The factorization is unstable.</summary>
    Instable = 1,
    /// <summary>The loaded matrix is singular.</summary>
    Singular = 2,
    /// <summary>No matrix has yet been loaded.</summary>
    Unloaded = 4,
    /// <summary>An error has occurred.</summary>
    Error = 8,
    /// <summary>The time limit has been hit (rational LU only).</summary>
    Time = 16,
}
