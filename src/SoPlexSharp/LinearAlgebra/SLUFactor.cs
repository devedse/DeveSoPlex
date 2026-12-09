// Port of slufactor.h / slufactor.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Text;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Implementation of Sparse Linear Solver (LU factorization with ETA or Forest-Tomlin updates).</summary>
public class SLUFactor<R> : CLUFactor<R>, ISLinSolver<R> where R : struct, INumber<R>
{
    public const int MaxUpdates = 1000;
    private static readonly R MinStabilityConst = Num<R>.From(4e-2);

    /// <summary>Specifies how to perform change method.</summary>
    public enum UpdateType
    {
        /// <summary>Use ETA update.</summary>
        Eta = 0,
        /// <summary>Use Forest-Tomlin update.</summary>
        ForestTomlin = 1,
    }

    /// <summary>Temporary vector (its value array is also the CLUFactor work array).</summary>
    private readonly VectorBase<R> _vec;
    /// <summary>Temporary semi-sparse vector</summary>
    private readonly SSVectorBase<R> _ssvec;

    /// <summary>TRUE iff update vector has been setup</summary>
    protected bool _usetup;
    /// <summary>the current UpdateType.</summary>
    protected UpdateType _uptype;
    /// <summary>ETA vector</summary>
    protected readonly SSVectorBase<R> _eta;
    /// <summary>?? Update VectorBase set up by solveRight4update() and solve2right4update()</summary>
    protected readonly SSVectorBase<R> _forest;
    /// <summary>pivoting threshold of last factorization</summary>
    protected R _lastThreshold;
    /// <summary>minimum threshold to use.</summary>
    protected R _minThreshold;
    /// <summary>minimum stability to achieve by setting threshold.</summary>
    protected R _minStability;
    /// <summary>Time spent in solves</summary>
    protected Timer _solveTime;
    /// <summary>type of timer (user or wallclock)</summary>
    protected Timer.TimerType _timerType;
    /// <summary>Number of solves</summary>
    protected int _solveCount;

    public SPxOut? Spxout { get; set; }

    public SLUFactor()
    {
        _vec = new VectorBase<R>(1);
        _ssvec = new SSVectorBase<R>(1);
        _usetup = false;
        _uptype = UpdateType.ForestTomlin;
        _eta = new SSVectorBase<R>(1);
        _forest = new SSVectorBase<R>(1);
        _minThreshold = Num<R>.From(0.01);
        _timerType = Timer.TimerType.UserTime;

        _nzCnt = 0;
        _thedim = 0;

        _solveTime = TimerFactory.CreateTimer(_timerType);
        _factorTime = TimerFactory.CreateTimer(_timerType);
        _rowPerm = new int[_thedim];
        _rowOrig = new int[_thedim];
        _colPerm = new int[_thedim];
        _colOrig = new int[_thedim];
        _diag = new R[_thedim];

        _work = _vec.Values;

        _uRowSize = 1;
        _uRowUsed = 0;
        _uRowNext = new int[_thedim + 1];
        _uRowPrev = new int[_thedim + 1];
        _uRowVal = new R[_uRowSize];
        _uRowIdx = new int[_uRowSize];
        _uRowStart = new int[_thedim + 1];
        _uRowLen = new int[_thedim + 1];
        _uRowMax = new int[_thedim + 1];

        _uColSize = 1;
        _uColUsed = 0;
        _uColNext = new int[_thedim + 1];
        _uColPrev = new int[_thedim + 1];
        _uColIdx = new int[_uColSize];
        _uColStart = new int[_thedim + 1];
        _uColLen = new int[_thedim + 1];
        _uColMax = new int[_thedim + 1];

        _lSize = 1;
        _lVal = new R[_lSize];
        _lIdx = new int[_lSize];
        _lStartSize = 1;
        _lFirstUpdate = 0;
        _lFirstUnused = 0;
        _lStart = new int[_lStartSize];
        _lRow = new int[_lStartSize];

        Clear();

        _factorCount = 0;
        _hugeValues = 0;
        _solveCount = 0;
    }

    /// <summary>copy constructor.</summary>
    public SLUFactor(SLUFactor<R> old)
    {
        _vec = new VectorBase<R>(1);
        _ssvec = new SSVectorBase<R>(1);
        _usetup = old._usetup;
        _eta = new SSVectorBase<R>(old._eta);
        _forest = new SSVectorBase<R>(old._forest);
        _timerType = old._timerType;
        _solveCount = 0;
        _solveTime = new NoTimer();
        AssignFrom(old);
    }

    public ISLinSolver<R> Clone() => new SLUFactor<R>(this);

    /// <summary>assignment operator.</summary>
    public SLUFactor<R> Assign(SLUFactor<R> old)
    {
        if (!ReferenceEquals(this, old))
        {
            // we don't need to copy them, because they are temporary vectors
            _vec.Clear();
            _ssvec.Clear();

            _eta.Assign(old._eta);
            _forest.Assign(old._forest);

            _timerType = old._timerType;

            AssignFrom(old);
        }
        return this;
    }

    /// <summary>used to implement the assignment operator</summary>
    private void AssignFrom(SLUFactor<R> old)
    {
        Spxout = old.Spxout;

        _solveTime = TimerFactory.CreateTimer(old._solveTime.Type);
        _factorTime = TimerFactory.CreateTimer(old._factorTime.Type);

        // slufactor
        _uptype = old._uptype;
        _minThreshold = old._minThreshold;
        _minStability = old._minStability;
        _lastThreshold = old._lastThreshold;

        // clufactor
        _stat = old._stat;
        _thedim = old._thedim;
        _nzCnt = old._nzCnt;
        _initMaxabs = old._initMaxabs;
        _maxabs = old._maxabs;
        _rowMemMult = old._rowMemMult;
        _colMemMult = old._colMemMult;
        _lMemMult = old._lMemMult;
        _tolerances = old._tolerances;

        _rowPerm = (int[])old._rowPerm.Clone();
        _rowOrig = (int[])old._rowOrig.Clone();
        _colPerm = (int[])old._colPerm.Clone();
        _colOrig = (int[])old._colOrig.Clone();
        _diag = (R[])old._diag.Clone();

        _work = _vec.Values;

        // setup U
        _uRowSize = old._uRowSize;
        _uRowUsed = old._uRowUsed;
        _uRowVal = (R[])old._uRowVal.Clone();
        _uRowIdx = (int[])old._uRowIdx.Clone();
        _uRowStart = (int[])old._uRowStart.Clone();
        _uRowLen = (int[])old._uRowLen.Clone();
        _uRowMax = (int[])old._uRowMax.Clone();
        _uRowNext = (int[])old._uRowNext.Clone();
        _uRowPrev = (int[])old._uRowPrev.Clone();

        _uColSize = old._uColSize;
        _uColUsed = old._uColUsed;
        _uColIdx = (int[])old._uColIdx.Clone();
        _uColVal = (R[])old._uColVal.Clone();
        _uColStart = (int[])old._uColStart.Clone();
        _uColLen = (int[])old._uColLen.Clone();
        _uColMax = (int[])old._uColMax.Clone();
        _uColNext = (int[])old._uColNext.Clone();
        _uColPrev = (int[])old._uColPrev.Clone();

        // setup L
        _lSize = old._lSize;
        _lStartSize = old._lStartSize;
        _lFirstUpdate = old._lFirstUpdate;
        _lFirstUnused = old._lFirstUnused;
        _lUpdateType = old._lUpdateType;

        _lVal = (R[])old._lVal.Clone();
        _lIdx = (int[])old._lIdx.Clone();
        _lStart = (int[])old._lStart.Clone();
        _lRow = (int[])old._lRow.Clone();

        _lRval = (R[])old._lRval.Clone();
        _lRidx = (int[])old._lRidx.Clone();
        _lRbeg = (int[])old._lRbeg.Clone();
        _lRorig = (int[])old._lRorig.Clone();
        _lRperm = (int[])old._lRperm.Clone();
    }

    /// <summary>returns the current update type.</summary>
    public UpdateType Utype() => _uptype;

    /// <summary>sets update type (only effective after the next load()).</summary>
    public void SetUtype(UpdateType tp) => _uptype = tp;

    /// <summary>sets minimum Markowitz threshold.</summary>
    public void SetMarkowitz(R m)
    {
        if (m < Num<R>.From(0.0001))
            m = Num<R>.From(0.0001);

        if (m > Num<R>.From(0.9999))
            m = Num<R>.From(0.9999);

        _minThreshold = m;
        _lastThreshold = m;
    }

    /// <summary>returns Markowitz threshold.</summary>
    public R Markowitz() => _lastThreshold;

    public void Clear()
    {
        _rowMemMult = Num<R>.From(5);
        _colMemMult = Num<R>.From(5);
        _lMemMult = Num<R>.From(1);

        _lFirstUpdate = 0;
        _lFirstUnused = 0;
        _thedim = 0;

        _usetup = false;
        _maxabs = R.One;
        _initMaxabs = R.One;
        _lastThreshold = _minThreshold;
        _minStability = MinStabilityConst;
        _stat = SLinSolverStatus.Unloaded;

        _vec.Clear();
        _eta.Clear();
        _ssvec.Clear();
        _forest.Clear();

        _uRowSize = 100;
        _uColSize = 100;
        _lSize = 100;
        _lStartSize = 100;

        _lRidx = [];
        _lRbeg = [];
        _lRorig = [];
        _lRperm = [];

        _uRowVal = new R[_uRowSize];
        _uRowIdx = new int[_uRowSize];
        _uColIdx = new int[_uColSize];
        _lVal = new R[_lSize];
        _lIdx = new int[_lSize];
        _lStart = new int[_lStartSize];
        _lRow = new int[_lStartSize];
    }

    public int Dim() => _thedim;

    /// <summary>Returns the number of nonzeros of the L and U factors.</summary>
    public int Memory() => _nzCnt + _lStart[_lFirstUnused];

    public string GetName() => _uptype == UpdateType.Eta ? "SLU-Eta" : "SLU-Forest-Tomlin";

    public SLinSolverStatus Status() => _stat;

    public R Stability()
    {
        if (Status() != SLinSolverStatus.OK)
            return R.Zero;

        if (_maxabs < _initMaxabs)
            return R.One;

        Debug.Assert(_maxabs != R.Zero);
        return _initMaxabs / _maxabs;
    }

    public R MatrixMetric(int type = 0)
    {
        R result = R.Zero;

        // catch corner case of empty matrix
        if (Dim() == 0)
            return R.One;

        switch (type)
        {
            // compute condition estimate by ratio of max/min of elements on the diagonal
            case 0:
            {
                R mindiag = R.Abs(_diag[0]);
                R maxdiag = R.Abs(_diag[0]);

                for (int i = 1; i < Dim(); ++i)
                {
                    R absdiag = R.Abs(_diag[i]);

                    if (absdiag < mindiag)
                        mindiag = absdiag;
                    else if (absdiag > maxdiag)
                        maxdiag = absdiag;
                }

                result = maxdiag / mindiag;
                break;
            }

            // compute sum of inverses of the diagonal
            case 1:
                result = R.Zero;

                for (int i = 0; i < Dim(); ++i)
                    result += R.One / _diag[i];

                break;

            // compute determinant (product of diagonal entries)
            case 2:
                result = R.One;

                for (int i = 0; i < Dim(); ++i)
                    result *= _diag[i];

                result = R.One / result;
                break;
        }

        return result;
    }

    public string Statistics()
    {
        var sb = new StringBuilder();
        var s = OStream.ForString(sb);
        s.Write("Factorizations     : ").SetW(10).Write(GetFactorCount()).Write('\n')
         .Write("  Time spent       : ").SetW(10).Fixed().SetPrecision(2).Write(GetFactorTime()).Write('\n')
         .Write("Solves             : ").SetW(10).Write(GetSolveCount()).Write('\n')
         .Write("  Time spent       : ").SetW(10).Write(GetSolveTime()).Write('\n');
        return sb.ToString();
    }

    private R Eps => Num<R>.From(_tolerances!.Epsilon);

    // -------------------------------------------------------------------------------------------
    // Solves
    // -------------------------------------------------------------------------------------------

    public void SolveRight(VectorBase<R> x, VectorBase<R> b)
    {
        _solveTime.Start();

        _vec.Assign(b);
        x.Clear();
        base.SolveRight(x.Values, _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    public void SolveRight(SSVectorBase<R> x, SSVectorBase<R> b)
    {
        x.UnSetup();
        SolveRight((VectorBase<R>)x, (VectorBase<R>)b);
    }

    public void SolveRight(SSVectorBase<R> x, SVectorBase<R> b)
    {
        _solveTime.Start();

        _vec.AssignValues(b);
        x.Clear();
        base.SolveRight(x.AltValues(), _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    public void SolveRight4update(SSVectorBase<R> x, SVectorBase<R> b)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;

        x.Clear();
        _ssvec.Assign(b);
        n = _ssvec.Size;

        R epsilon = Eps;

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            m = VSolveRight4update(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.AltValues(), _ssvec.AltIndexMem(), n, null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            m = VSolveRight4update(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.AltValues(), _ssvec.AltIndexMem(), n,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            _forest.SetSize(f);
            _forest.ForceSetup();
            x.SetSize(m);
            x.ForceSetup();
        }

        _usetup = true;
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount++;
        _solveTime.Stop();
    }

    public void Solve2right4update(SSVectorBase<R> x, VectorBase<R> y, SVectorBase<R> b, SSVectorBase<R> rhs)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            m = VSolveRight4update2(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, n, y.Values,
                epsilon, rhs.AltValues(), ridx, rsize, null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            m = VSolveRight4update2(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, n, y.Values,
                epsilon, rhs.AltValues(), ridx, rsize,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(m);
            x.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        rhs.SetSize(0);
        rhs.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 2;
        _solveTime.Stop();
    }

    public void Solve2right4update(SSVectorBase<R> x, SSVectorBase<R> y, SVectorBase<R> b, SSVectorBase<R> rhs)
    {
        _solveTime.Start();

        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            VSolveRight4update2sparse(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, ref n,
                epsilon, y.AltValues(), y.AltIndexMem(),
                rhs.AltValues(), ridx, ref rsize,
                null, ref f, null);
            x.SetSize(n);
            x.ForceSetup();
            y.SetSize(rsize);
            y.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            VSolveRight4update2sparse(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, ref n,
                epsilon, y.AltValues(), y.AltIndexMem(),
                rhs.AltValues(), ridx, ref rsize,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(n);
            x.ForceSetup();
            y.SetSize(rsize);
            y.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        rhs.SetSize(0);
        rhs.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 2;
        _solveTime.Stop();
    }

    public void Solve3right4update(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> y2, SVectorBase<R> b,
        SSVectorBase<R> rhs, SSVectorBase<R> rhs2)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();
        int rsize2 = rhs2.Size;
        int[] ridx2 = rhs2.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        y2.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            m = VSolveRight4update3(epsilon,
                x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n,
                y.Values, epsilon, rhs.AltValues(), ridx, rsize,
                y2.Values, epsilon, rhs2.AltValues(), ridx2, rsize2,
                null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            m = VSolveRight4update3(epsilon,
                x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n,
                y.Values, epsilon, rhs.AltValues(), ridx, rsize,
                y2.Values, epsilon, rhs2.AltValues(), ridx2, rsize2,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(m);
            x.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        rhs.SetSize(0);
        rhs.ForceSetup();
        rhs2.SetSize(0);
        rhs2.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 3;
        _solveTime.Stop();
    }

    public void Solve3right4update(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> y2, SVectorBase<R> b,
        SSVectorBase<R> rhs, SSVectorBase<R> rhs2)
    {
        _solveTime.Start();

        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();
        int rsize2 = rhs2.Size;
        int[] ridx2 = rhs2.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        y2.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            VSolveRight4update3sparse(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, ref n,
                epsilon, y.AltValues(), y.AltIndexMem(),
                rhs.AltValues(), ridx, ref rsize,
                epsilon, y2.AltValues(), y2.AltIndexMem(),
                rhs2.AltValues(), ridx2, ref rsize2,
                null, ref f, null);
            x.SetSize(n);
            x.ForceSetup();
            y.SetSize(rsize);
            y.ForceSetup();
            y2.SetSize(rsize2);
            y2.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            VSolveRight4update3sparse(epsilon, x.AltValues(), x.AltIndexMem(),
                _ssvec.Values, sidx, ref n,
                epsilon, y.AltValues(), y.AltIndexMem(),
                rhs.AltValues(), ridx, ref rsize,
                epsilon, y2.AltValues(), y2.AltIndexMem(),
                rhs2.AltValues(), ridx2, ref rsize2,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(n);
            x.ForceSetup();
            y.SetSize(rsize);
            y.ForceSetup();
            y2.SetSize(rsize2);
            y2.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        rhs.SetSize(0);
        rhs.ForceSetup();
        rhs2.SetSize(0);
        rhs2.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 3;
        _solveTime.Stop();
    }

    public void SolveLeft(VectorBase<R> x, VectorBase<R> b)
    {
        _solveTime.Start();

        _vec.Assign(b);
        x.Clear();
        base.SolveLeft(x.Values, _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    public void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> b)
    {
        x.UnSetup();
        SolveLeft((VectorBase<R>)x, (VectorBase<R>)b);
    }

    public void SolveLeft(SSVectorBase<R> x, SVectorBase<R> b)
    {
        R epsilon = Eps;
        _solveTime.Start();

        _ssvec.AssignValues(b);

        x.Clear();
        int sz = _ssvec.Size; // see .altValues()
        int n = VSolveLeft(epsilon, x.AltValues(), x.AltIndexMem(),
            _ssvec.AltValues(), _ssvec.AltIndexMem(), sz);

        x.SetSize(n);
        x.ForceSetup();

        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount++;
        _solveTime.Stop();
    }

    public void SolveLeft(SSVectorBase<R> x, VectorBase<R> y, SVectorBase<R> rhs1, SSVectorBase<R> rhs2)
    {
        _solveTime.Start();

        int n;
        R[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();
        int rn = rhs2.Size;
        int[] ridx = rhs2.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        _ssvec.AssignValues(rhs1);
        n = _ssvec.Size; // see altValues();
        n = VSolveLeft2(epsilon, x.AltValues(), x.AltIndexMem(), svec, sidx, n,
            y.Values, rhs2.AltValues(), ridx, rn);

        x.SetSize(n);
        x.ForceSetup();

        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 2;
        _solveTime.Stop();
    }

    public void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> y, SVectorBase<R> rhs1, SSVectorBase<R> rhs2)
    {
        _solveTime.Start();

        int n1, n2;
        R[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        _ssvec.AssignValues(rhs1);
        n1 = _ssvec.Size; // see altValues();
        n2 = rhs2.Size;

        if (n2 < 10)
        {
            VSolveLeft2sparse(epsilon,
                x.AltValues(), x.AltIndexMem(),
                svec, sidx, ref n1,
                y.AltValues(), y.AltIndexMem(),
                rhs2.AltValues(), rhs2.AltIndexMem(), ref n2);
            y.SetSize(n2);
            y.ForceSetup();
        }
        else
        {
            n1 = VSolveLeft2(epsilon, x.AltValues(), x.AltIndexMem(), svec, sidx, n1,
                y.AltValues(), rhs2.AltValues(), rhs2.AltIndexMem(), n2);
        }

        x.SetSize(n1);
        x.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 2;
        _solveTime.Stop();
    }

    public void SolveLeft(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> z, SVectorBase<R> rhs1,
        SSVectorBase<R> rhs2, SSVectorBase<R> rhs3)
    {
        _solveTime.Start();

        int n, n2, n3;
        R[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        z.Clear();
        _ssvec.AssignValues(rhs1);
        n = _ssvec.Size; // see altValues();
        n2 = rhs2.Size;
        n3 = rhs3.Size;

        n = VSolveLeft3(epsilon, x.AltValues(), x.AltIndexMem(), svec, sidx, n,
            y.Values, rhs2.AltValues(), rhs2.AltIndexMem(), n2,
            z.Values, rhs3.AltValues(), rhs3.AltIndexMem(), n3);

        x.SetSize(n);
        x.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 3;
        _solveTime.Stop();
    }

    public void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> z, SVectorBase<R> rhs1,
        SSVectorBase<R> rhs2, SSVectorBase<R> rhs3)
    {
        _solveTime.Start();

        int n1, n2, n3;
        R[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();
        R epsilon = Eps;

        x.Clear();
        y.Clear();
        z.Clear();
        _ssvec.AssignValues(rhs1);
        n1 = _ssvec.Size; // see altValues();
        n2 = rhs2.Size;
        n3 = rhs3.Size;

        VSolveLeft3sparse(epsilon,
            x.AltValues(), x.AltIndexMem(),
            svec, sidx, ref n1,
            y.AltValues(), y.AltIndexMem(),
            rhs2.AltValues(), rhs2.AltIndexMem(), ref n2,
            z.AltValues(), z.AltIndexMem(),
            rhs3.AltValues(), rhs3.AltIndexMem(), ref n3);

        x.SetSize(n1);
        x.ForceSetup();
        y.SetSize(n2);
        y.ForceSetup();
        z.SetSize(n3);
        z.ForceSetup();
        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount += 3;
        _solveTime.Stop();
    }

    // -------------------------------------------------------------------------------------------
    // Modification
    // -------------------------------------------------------------------------------------------

    protected void ChangeEta(int idx, SSVectorBase<R> et)
    {
        int es = et.Size; // see altValues()
        Update(idx, et.AltValues(), et.AltIndexMem(), es);
        et.SetSize(0);
        et.ForceSetup();
    }

    public SLinSolverStatus Change(int idx, SVectorBase<R> subst, SSVectorBase<R>? e = null)
    {
        // BH 2005-08-23: The boolean usetup indicates that an "update vector" has been set up.
        if (_usetup)
        {
            if (_lUpdateType == (int)UpdateType.ForestTomlin) // FOREST_TOMLIN
            {
                // ugly fix for memory problems of the forest update
                int fsize = _forest.Size; // see altValues()
                ForestUpdate(idx, _forest.AltValues(), fsize, _forest.AltIndexMem());
                _forest.SetSize(0);
                _forest.ForceSetup();
            }
            else
            {
                Debug.Assert(_lUpdateType == (int)UpdateType.Eta);
                ChangeEta(idx, _eta);
            }
        }
        else if (e != null) // ETA updates
        {
            _lUpdateType = (int)UpdateType.Eta;
            UpdateNoClear(idx, e.ValuesArray, e.IndexMem, e.Size);
            _lUpdateType = (int)_uptype;
        }
        else if (_lUpdateType == (int)UpdateType.ForestTomlin) // FOREST_TOMLIN
        {
            Debug.Fail("forest update without setup");
            _forest.Assign(subst);
            SolveLright(_forest.AltValues());
            ForestUpdate(idx, _forest.AltValues(), 0, null);
            _forest.SetSize(0);
            _forest.ForceSetup();
        }
        else // ETA
        {
            Debug.Assert(_lUpdateType == (int)UpdateType.Eta);
            _vec.Assign(subst);
            _eta.Clear();
            base.SolveRight(_eta.AltValues(), _vec.Values);
            ChangeEta(idx, _eta);
        }

        _usetup = false;

        return Status();
    }

    // -------------------------------------------------------------------------------------------
    // Timers / counters
    // -------------------------------------------------------------------------------------------

    /// <summary>time spent in factorizations</summary>
    public double GetFactorTime() => _factorTime.Time();

    /// <summary>reset FactorTime</summary>
    public void ResetFactorTime() => _factorTime.Reset();

    /// <summary>number of factorizations performed</summary>
    public int GetFactorCount() => _factorCount;

    /// <summary>time spent in solves</summary>
    public double GetSolveTime() => _solveTime.Time();

    /// <summary>reset SolveTime</summary>
    public void ResetSolveTime() => _solveTime.Reset();

    /// <summary>number of solves performed</summary>
    public int GetSolveCount() => _solveCount;

    /// <summary>reset timers and counters</summary>
    public void ResetCounters()
    {
        _factorTime.Reset();
        _solveTime.Reset();
        _factorCount = 0;
        _hugeValues = 0;
        _solveCount = 0;
    }

    /// <summary>change timer type</summary>
    public void ChangeTimer(Timer.TimerType ttype)
    {
        _solveTime = TimerFactory.SwitchTimer(_solveTime, ttype);
        _factorTime = TimerFactory.SwitchTimer(_factorTime, ttype);
        _timerType = ttype;
    }

    public override void SetTolerances(Tolerances? tolerances)
    {
        _tolerances = tolerances;
        _eta.SetTolerances(tolerances);
        _forest.SetTolerances(tolerances);
        _ssvec.SetTolerances(tolerances);
    }

    public new bool IsConsistent() => base.IsConsistent();

    // -------------------------------------------------------------------------------------------
    // Load
    // -------------------------------------------------------------------------------------------

    private static R BetterThreshold(R th, double epsilon)
    {
        Debug.Assert(th < R.One);

        if (Spx.LT(th, Num<R>.From(0.1), Num<R>.From(1e-15)))
            th *= Num<R>.From(10.0);
        else if (Spx.LT(th, Num<R>.From(0.9), Num<R>.From(epsilon)))
            th = (th + R.One) / Num<R>.From(2.0);
        else if (Spx.LT(th, Num<R>.From(0.999), Num<R>.From(epsilon)))
            th = Num<R>.From(0.99999);

        Debug.Assert(th < R.One);

        return th;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SLinSolverStatus Load(SVectorBase<R>[] matrix, int dm)
    {
        Debug.Assert(dm >= 0);

        R lastStability = Stability();

        // initDR(u.row.list), initDR(u.col.list): done below (head = thedim)
        _usetup = false;
        _lUpdateType = (int)_uptype;
        _lFirstUpdate = 0;
        _lFirstUnused = 0;

        if (dm != _thedim)
        {
            Clear();

            _thedim = dm;
            _vec.ReDim(_thedim);
            _ssvec.ReDim(_thedim);
            _eta.ReDim(_thedim);
            _forest.ReDim(_thedim);
            _work = _vec.Values;

            Array.Resize(ref _rowPerm, _thedim);
            Array.Resize(ref _rowOrig, _thedim);
            Array.Resize(ref _colPerm, _thedim);
            Array.Resize(ref _colOrig, _thedim);
            Array.Resize(ref _diag, _thedim);

            Array.Resize(ref _uRowNext, _thedim + 1);
            Array.Resize(ref _uRowPrev, _thedim + 1);
            Array.Resize(ref _uRowLen, _thedim + 1);
            Array.Resize(ref _uRowMax, _thedim + 1);
            Array.Resize(ref _uRowStart, _thedim + 1);

            Array.Resize(ref _uColNext, _thedim + 1);
            Array.Resize(ref _uColPrev, _thedim + 1);
            Array.Resize(ref _uColLen, _thedim + 1);
            Array.Resize(ref _uColMax, _thedim + 1);
            Array.Resize(ref _uColStart, _thedim + 1);

            _lStartSize = _thedim + MaxUpdates;

            Array.Resize(ref _lRow, _lStartSize);
            Array.Resize(ref _lStart, _lStartSize);
        }
        // the last factorization was reasonably stable, so we decrease the Markowitz threshold (stored in lastThreshold) in
        // order to favour sparsity
        else if (lastStability > Num<R>.From(2.0) * _minStability)
        {
            // we reset lastThreshold to its previous value in the sequence minThreshold, betterThreshold(minThreshold),
            // betterThreshold(betterThreshold(minThreshold)), ...
            R last = _minThreshold;
            R better = BetterThreshold(last, _tolerances!.Epsilon);

            while (better < _lastThreshold)
            {
                last = better;
                better = BetterThreshold(last, _tolerances.Epsilon);
            }

            _lastThreshold = last;

            // we reset the minimum stability (which might have been decreased below) to ensure that the increased sparsity
            // does not hurt the stability
            _minStability = Num<R>.From(2.0) * MinStabilityConst;
        }

        // initDR on the list heads
        _uRowNext[_thedim] = _uRowPrev[_thedim] = _thedim;
        _uColNext[_thedim] = _uColPrev[_thedim] = _thedim;

        _uRowStart[_thedim] = 0;
        _uRowMax[_thedim] = 0;
        _uRowLen[_thedim] = 0;

        _uColStart[_thedim] = 0;
        _uColMax[_thedim] = 0;
        _uColLen[_thedim] = 0;

        for (;;)
        {
            _stat = SLinSolverStatus.OK;
            Factor(matrix, _lastThreshold, Num<R>.From(_tolerances!.EpsilonFactorization));

            // finish if the factorization is stable
            if (Stability() >= _minStability)
                break;

            // otherwise, we increase the Markowitz threshold
            R x = _lastThreshold;

            _lastThreshold = BetterThreshold(_lastThreshold, _tolerances.Epsilon);

            // until it doesn't change anymore at its maximum value
            if (Spx.EQ(x, _lastThreshold, Num<R>.From(_tolerances.Epsilon)))
                break;

            // we relax the stability requirement
            _minStability /= Num<R>.From(2.0);

            if (Spxout != null && Spxout.Begin(SPxOut.Verbosity.Info3, out var old))
            {
                Spxout.Out.Write("ISLUFA01 refactorizing with increased Markowitz threshold: ").Write(_lastThreshold).Endl();
                Spxout.End(old);
            }
        }

        Debug.Assert(IsConsistent());
        return _stat;
    }

    /// <summary>prints the LU factorization to stdout.</summary>
    public new void Dump() => base.Dump();
}
