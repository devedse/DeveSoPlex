// Port of slinsolver_rational.h, slufactor_rational.h and slufactor_rational.hpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Text;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Implementation of the exact rational sparse LU factorization (SLUFactorRational): a wrapper around
/// <see cref="CLUFactorRational"/> implementing the SLinSolverRational interface.</summary>
public sealed class SLUFactorRational : CLUFactorRational
{
    /// <summary>maximum number of updates (C++ SOPLEX_MAXUPDATES)</summary>
    private const int MaxUpdates = 1000;

    /// <summary>minimum stability (C++ SOPLEX_MINSTABILITYRAT)</summary>
    private static readonly Rational MinStabilityRat = new(4e-2);

    /// <summary>Specifies how to perform change method.</summary>
    public enum UpdateType
    {
        /// <summary>ETA updates</summary>
        Eta = 0,
        /// <summary>Forest-Tomlin updates</summary>
        ForestTomlin = 1,
    }

    /// <summary>Temporary vector (its value array is also the CLUFactorRational work array).</summary>
    private readonly VectorBase<Rational> _vec;
    /// <summary>Temporary semi-sparse vector</summary>
    private readonly SSVectorBase<Rational> _ssvec;

    /// <summary>TRUE iff update vector has been setup</summary>
    private bool _usetup;
    /// <summary>the current UpdateType.</summary>
    private UpdateType _uptype;
    private readonly SSVectorBase<Rational> _eta;
    /// <summary>Update vector set up by solveRight4update() and solve2right4update()</summary>
    private readonly SSVectorBase<Rational> _forest;
    /// <summary>pivoting threshold of last factorization</summary>
    private Rational _lastThreshold;
    /// <summary>minimum threshold to use.</summary>
    private Rational _minThreshold;
    /// <summary>minimum stability to achieve by setting threshold.</summary>
    private Rational _minStability;
    /// <summary>Time spent in solves</summary>
    private Timer _solveTime;
    /// <summary>type of timer (user or wallclock)</summary>
    private readonly Timer.TimerType _timerType;
    /// <summary>Number of solves</summary>
    private int _solveCount;

    /// <summary>message handler</summary>
    public SPxOut? Spxout { get; set; }

    public SLUFactorRational()
    {
        _vec = new VectorBase<Rational>(1);
        _ssvec = new SSVectorBase<Rational>(1);
        _usetup = false;
        _uptype = UpdateType.ForestTomlin;
        _eta = new SSVectorBase<Rational>(1);
        _forest = new SSVectorBase<Rational>(1);
        _minThreshold = new Rational(0.01);
        _timerType = Timer.TimerType.UserTime;

        _nzCnt = 0;
        _thedim = 0;

        _solveTime = TimerFactory.CreateTimer(_timerType);
        _factorTime = TimerFactory.CreateTimer(_timerType);
        _rowPerm = new int[_thedim];
        _rowOrig = new int[_thedim];
        _colPerm = new int[_thedim];
        _colOrig = new int[_thedim];
        _diag = new Rational[_thedim];

        _work = _vec.Values;

        _uRowSize = 1;
        _uRowUsed = 0;
        _uRowNext = new int[_thedim + 1];
        _uRowPrev = new int[_thedim + 1];
        _uRowVal = new Rational[_uRowSize];
        _uRowIdx = new int[_uRowSize];
        _uRowStart = new int[_thedim + 1];
        _uRowLen = new int[_thedim + 1];
        _uRowMax = new int[_thedim + 1];

        _uColSize = 1;
        _uColUsed = 0;
        _uColNext = new int[_thedim + 1];
        _uColPrev = new int[_thedim + 1];
        _uColIdx = new int[_uColSize];
        _uColVal = [];
        _uColStart = new int[_thedim + 1];
        _uColLen = new int[_thedim + 1];
        _uColMax = new int[_thedim + 1];

        _lSize = 1;
        _lVal = new Rational[_lSize];
        _lIdx = new int[_lSize];
        _lStartSize = 1;
        _lFirstUpdate = 0;
        _lFirstUnused = 0;
        _lStart = new int[_lStartSize];
        _lRow = new int[_lStartSize];

        _lRval = [];
        _lRidx = [];
        _lRbeg = [];
        _lRorig = [];
        _lRperm = [];

        Init();

        _factorCount = 0;
        _timeLimit = -1.0;
        _solveCount = 0;
    }

    /// <summary>copy constructor.</summary>
    public SLUFactorRational(SLUFactorRational old)
    {
        _vec = new VectorBase<Rational>(1);
        _ssvec = new SSVectorBase<Rational>(1);
        _usetup = old._usetup;
        _eta = new SSVectorBase<Rational>(old._eta);
        _forest = new SSVectorBase<Rational>(old._forest);
        _timerType = old._timerType;
        _solveCount = 0;
        _solveTime = TimerFactory.CreateTimer(_timerType);
        _factorTime = TimerFactory.CreateTimer(_timerType);
        AssignFrom(old);
    }

    /// <summary>clone function for polymorphism</summary>
    public SLUFactorRational Clone() => new(this);

    /// <summary>assignment operator.</summary>
    public SLUFactorRational Assign(SLUFactorRational old)
    {
        if (!ReferenceEquals(this, old))
        {
            // we don't need to copy them, because they are temporary vectors
            _vec.Clear();
            _ssvec.Clear();

            _eta.Assign(old._eta);
            _forest.Assign(old._forest);

            AssignFrom(old);
        }

        return this;
    }

    /// <summary>used to implement the assignment operator</summary>
    private void AssignFrom(SLUFactorRational old)
    {
        Spxout = old.Spxout;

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
        _factorCount = old._factorCount;
        _factorTime = TimerFactory.CreateTimer(old._factorTime.Type);
        _solveTime = TimerFactory.CreateTimer(old._solveTime.Type);
        _timeLimit = old._timeLimit;

        _rowPerm = (int[])old._rowPerm.Clone();
        _rowOrig = (int[])old._rowOrig.Clone();
        _colPerm = (int[])old._colPerm.Clone();
        _colOrig = (int[])old._colOrig.Clone();
        _diag = (Rational[])old._diag.Clone();

        _work = _vec.Values;

        // setup U
        _uRowSize = old._uRowSize;
        _uRowUsed = old._uRowUsed;
        _uRowVal = (Rational[])old._uRowVal.Clone();
        _uRowIdx = (int[])old._uRowIdx.Clone();
        _uRowStart = (int[])old._uRowStart.Clone();
        _uRowLen = (int[])old._uRowLen.Clone();
        _uRowMax = (int[])old._uRowMax.Clone();
        _uRowNext = (int[])old._uRowNext.Clone();
        _uRowPrev = (int[])old._uRowPrev.Clone();

        _uColSize = old._uColSize;
        _uColUsed = old._uColUsed;
        _uColIdx = (int[])old._uColIdx.Clone();
        _uColVal = (Rational[])old._uColVal.Clone();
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

        _lVal = (Rational[])old._lVal.Clone();
        _lIdx = (int[])old._lIdx.Clone();
        _lStart = (int[])old._lStart.Clone();
        _lRow = (int[])old._lRow.Clone();

        _lRval = (Rational[])old._lRval.Clone();
        _lRidx = (int[])old._lRidx.Clone();
        _lRbeg = (int[])old._lRbeg.Clone();
        _lRorig = (int[])old._lRorig.Clone();
        _lRperm = (int[])old._lRperm.Clone();
    }

    // -------------------------------------------------------------------------------------------
    // Access
    // -------------------------------------------------------------------------------------------

    /// <summary>returns the current update type uptype.</summary>
    public UpdateType Utype() => _uptype;

    /// <summary>sets update type (only effective after the next load()).</summary>
    public void SetUtype(UpdateType tp) => _uptype = tp;

    /// <summary>sets minimum Markowitz threshold.</summary>
    public void SetMarkowitz(Rational m)
    {
        if (m < 0.01)
        {
            _minThreshold = new Rational(0.01);
            _lastThreshold = new Rational(0.01);
        }
        else if (m > 0.99)
        {
            _minThreshold = new Rational(0.99);
            _lastThreshold = new Rational(0.99);
        }
        else
        {
            _minThreshold = m;
            _lastThreshold = m;
        }
    }

    /// <summary>returns Markowitz threshold.</summary>
    public Rational Markowitz() => _lastThreshold;

    /// <summary>unloads any matrix.</summary>
    public void Clear()
    {
        if (_stat != SLinSolverStatus.Unloaded)
            Init();
    }

    /// <summary>returns dimension of loaded matrix.</summary>
    public int Dim() => _thedim;

    /// <summary>returns current memory consumption.</summary>
    public int Memory() => _nzCnt + _lStart[_lFirstUnused];

    /// <summary>returns the name of the solver.</summary>
    public string GetName() => _uptype == UpdateType.Eta ? "SLU-Eta" : "SLU-Forest-Tomlin";

    /// <summary>returns the status of the solver.</summary>
    public SLinSolverStatus Status() => _stat;

    /// <summary>returns a stability number (0: singularity, 1: perfect stability).</summary>
    public Rational Stability()
    {
        if (Status() != SLinSolverStatus.OK)
            return Rational.Zero;

        if (_maxabs < _initMaxabs)
            return Rational.One;

        return _initMaxabs / _maxabs;
    }

    /// <summary>returns statistical information in form of a string.</summary>
    public string Statistics()
    {
        var sb = new StringBuilder();
        var s = OStream.ForString(sb);
        s.Write("Factorizations     : ").SetW(10).Write(GetFactorCount()).Endl()
         .Write("  Time spent       : ").SetW(10).Fixed().SetPrecision(2).Write(GetFactorTime()).Endl()
         .Write("Solves             : ").SetW(10).Write(GetSolveCount()).Endl()
         .Write("  Time spent       : ").SetW(10).Write(GetSolveTime()).Endl();
        return sb.ToString();
    }

    // -------------------------------------------------------------------------------------------
    // Solving
    // -------------------------------------------------------------------------------------------

    /// <summary>Solves Ax = b.</summary>
    public void SolveRight(VectorBase<Rational> x, VectorBase<Rational> b)
    {
        _solveTime.Start();

        _vec.Assign(b);
        base.SolveRight(x.Values, _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves Ax = b.</summary>
    public void SolveRight(SSVectorBase<Rational> x, SVectorBase<Rational> b)
    {
        _solveTime.Start();

        _vec.AssignValues(b);
        x.Clear();
        base.SolveRight(x.AltValues(), _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves Ax = b (and prepares the update).</summary>
    public void SolveRight4update(SSVectorBase<Rational> x, SVectorBase<Rational> b)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;

        x.Clear();
        _ssvec.Assign(b);
        n = _ssvec.Size;

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            m = VSolveRight4update(x.AltValues(), x.AltIndexMem(), _ssvec.AltValues(), _ssvec.AltIndexMem(), n,
                null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            m = VSolveRight4update(x.AltValues(), x.AltIndexMem(), _ssvec.AltValues(), _ssvec.AltIndexMem(), n,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            _forest.SetSize(f);
            _forest.ForceSetup();
            x.SetSize(m);
            x.ForceSetup();
        }

        _usetup = true;

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves Ax = b and Ay = d (and prepares the update).</summary>
    public void Solve2right4update(SSVectorBase<Rational> x, VectorBase<Rational> y, SVectorBase<Rational> b,
        SSVectorBase<Rational> rhs)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();

        x.Clear();
        y.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            m = VSolveRight4update2(x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n, y.Values,
                rhs.AltValues(), ridx, rsize, null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            m = VSolveRight4update2(x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n, y.Values,
                rhs.AltValues(), ridx, rsize, _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(m);
            x.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves Ax = b, Ay = d and Az = e (and prepares the update).</summary>
    public void Solve3right4update(SSVectorBase<Rational> x, VectorBase<Rational> y, VectorBase<Rational> y2,
        SVectorBase<Rational> b, SSVectorBase<Rational> rhs, SSVectorBase<Rational> rhs2)
    {
        _solveTime.Start();

        int m;
        int n;
        int f = 0;
        int[] sidx = _ssvec.AltIndexMem();
        int rsize = rhs.Size;
        int[] ridx = rhs.AltIndexMem();
        int rsize2 = rhs2.Size;
        int[] ridx2 = rhs2.AltIndexMem();

        x.Clear();
        y.Clear();
        y2.Clear();
        _usetup = true;
        _ssvec.Assign(b);

        if (_lUpdateType == (int)UpdateType.Eta)
        {
            n = _ssvec.Size;
            m = VSolveRight4update3(x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n,
                y.Values, rhs.AltValues(), ridx, rsize,
                y2.Values, rhs2.AltValues(), ridx2, rsize2,
                null, ref f, null);
            x.SetSize(m);
            x.ForceSetup();
            _eta.SetupAndAssign(x);
        }
        else
        {
            _forest.Clear();
            n = _ssvec.Size;
            m = VSolveRight4update3(x.AltValues(), x.AltIndexMem(), _ssvec.Values, sidx, n,
                y.Values, rhs.AltValues(), ridx, rsize,
                y2.Values, rhs2.AltValues(), ridx2, rsize2,
                _forest.AltValues(), ref f, _forest.AltIndexMem());
            x.SetSize(m);
            x.ForceSetup();
            _forest.SetSize(f);
            _forest.ForceSetup();
        }

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves x^T A = b^T.</summary>
    public void SolveLeft(VectorBase<Rational> x, VectorBase<Rational> b)
    {
        _solveTime.Start();

        _vec.Assign(b);
        x.Clear();
        base.SolveLeft(x.Values, _vec.Values);

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves x^T A = b^T.</summary>
    public void SolveLeft(SSVectorBase<Rational> x, SVectorBase<Rational> b)
    {
        _solveTime.Start();

        _ssvec.AssignValues(b);

        x.Clear();
        int sz = _ssvec.Size; // see .altValues()
        int n = VSolveLeft(x.AltValues(), x.AltIndexMem(), _ssvec.AltValues(), _ssvec.AltIndexMem(), sz);

        x.SetSize(n);
        x.ForceSetup();

        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves x^T A = rhs1^T and y^T A = rhs2^T.</summary>
    public void SolveLeft(SSVectorBase<Rational> x, VectorBase<Rational> y, SVectorBase<Rational> rhs1, SSVectorBase<Rational> rhs2)
    {
        _solveTime.Start();

        int n;
        Rational[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();
        int rn = rhs2.Size;
        int[] ridx = rhs2.AltIndexMem();

        x.Clear();
        y.Clear();
        _ssvec.AssignValues(rhs1);
        n = _ssvec.Size; // see altValues();
        n = VSolveLeft2(x.AltValues(), x.AltIndexMem(), svec, sidx, n, y.Values, rhs2.AltValues(), ridx, rn);

        x.SetSize(n);
        x.ForceSetup();

        rhs2.SetSize(0);
        rhs2.ForceSetup();

        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount++;
        _solveTime.Stop();
    }

    /// <summary>Solves x^T A = rhs1^T, y^T A = rhs2^T and z^T A = rhs3^T.</summary>
    public void SolveLeft(SSVectorBase<Rational> x, VectorBase<Rational> y, VectorBase<Rational> z,
        SVectorBase<Rational> rhs1, SSVectorBase<Rational> rhs2, SSVectorBase<Rational> rhs3)
    {
        _solveTime.Start();

        int n;
        Rational[] svec = _ssvec.AltValues();
        int[] sidx = _ssvec.AltIndexMem();

        x.Clear();
        y.Clear();
        z.Clear();
        _ssvec.AssignValues(rhs1);
        n = _ssvec.Size; // see altValues();
        n = VSolveLeft3(x.AltValues(), x.AltIndexMem(), svec, sidx, n,
            y.Values, rhs2.AltValues(), rhs2.AltIndexMem(), rhs2.Size,
            z.Values, rhs3.AltValues(), rhs3.AltIndexMem(), rhs3.Size);

        x.SetSize(n);
        x.ForceSetup();

        _ssvec.SetSize(0);
        _ssvec.ForceSetup();

        _solveCount++;
        _solveTime.Stop();
    }

    // -------------------------------------------------------------------------------------------
    // Modification
    // -------------------------------------------------------------------------------------------

    private void ChangeEta(int idx, SSVectorBase<Rational> et)
    {
        int es = et.Size; // see altValues()
        Update(idx, et.AltValues(), et.AltIndexMem(), es);
        et.SetSize(0);
        et.ForceSetup();
    }

    /// <summary>Substitute column idx with subst.</summary>
    public SLinSolverStatus Change(int idx, SVectorBase<Rational> subst, SSVectorBase<Rational>? e = null)
    {
        // BH 2005-08-23: The boolean usetup indicates that an "update vector" has been set up.
        if (_usetup)
        {
            if (_lUpdateType == (int)UpdateType.ForestTomlin) // FOREST_TOMLIN updates
            {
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
        else if (_lUpdateType == (int)UpdateType.ForestTomlin) // FOREST_TOMLIN updates
        {
            Debug.Fail("probably this part is never called");
            _forest.Assign(subst);
            SolveLright(_forest.AltValues());
            ForestUpdate(idx, _forest.AltValues(), 0, null);
            _forest.SetSize(0);
            _forest.ForceSetup();
        }
        else // ETA updates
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
    // Initialization and loading
    // -------------------------------------------------------------------------------------------

    private void Init()
    {
        _rowMemMult = 5; // factor of minimum Memory * #of nonzeros
        _colMemMult = 5; // factor of minimum Memory * #of nonzeros
        _lMemMult = 1; // factor of minimum Memory * #of nonzeros

        _lFirstUpdate = 0;
        _lFirstUnused = 0;
        _thedim = 0;

        _usetup = false;
        _maxabs = Rational.One;
        _initMaxabs = Rational.One;
        _lastThreshold = _minThreshold;
        _minStability = MinStabilityRat;
        _stat = SLinSolverStatus.Unloaded;

        _vec.Clear();
        _eta.Clear();
        _ssvec.Clear();
        _forest.Clear();

        _uColSize = 100;
        _lStartSize = 100;

        _lRval = [];
        _lRidx = [];
        _lRbeg = [];
        _lRorig = [];
        _lRperm = [];

        _uRowSize = 100;
        _uRowVal = new Rational[_uRowSize];
        _uRowIdx = new int[_uRowSize];
        _uColIdx = new int[_uColSize];
        _lSize = 100;
        _lVal = new Rational[_lSize];
        _lIdx = new int[_lSize];
        _lStart = new int[_lStartSize];
        _lRow = new int[_lStartSize];
    }

    private static Rational BetterThreshold(Rational th)
    {
        Debug.Assert(th < 1);

        if (10 * th < 1)
            th *= 10;
        else if (10 * th < 8)
            th = (th + 1) / 2;
        else if (th < 0.999)
            th = new Rational(0.99999);

        Debug.Assert(th < 1);

        return th;
    }

    /// <summary>loads dim column vectors matrix into the solver; the factorization is computed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SLinSolverStatus Load(SVectorBase<Rational>[] matrix, int dm)
    {
        Debug.Assert(dm >= 0);

        Rational lastStability = Stability();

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
        // the last factorization was reasonably stable, so we decrease the Markowitz threshold (stored in
        // lastThreshold) in order to favour sparsity
        else if (lastStability > 2 * MinStabilityRat)
        {
            // we reset lastThreshold to its previous value in the sequence minThreshold,
            // betterThreshold(minThreshold), betterThreshold(betterThreshold(minThreshold)), ...
            Rational last = _minThreshold;
            Rational better = BetterThreshold(last);

            while (better < _lastThreshold)
            {
                last = better;
                better = BetterThreshold(last);
            }

            _lastThreshold = last;

            // we reset the minimum stability (which might have been decreased below) to ensure that the increased
            // sparsity does not hurt the stability
            _minStability = 2 * MinStabilityRat;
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

        _stat = SLinSolverStatus.OK;
        Factor(matrix, _lastThreshold);

        Debug.Assert(IsConsistent());

        return _stat;
    }

    // -------------------------------------------------------------------------------------------
    // Timers / counters
    // -------------------------------------------------------------------------------------------

    /// <summary>time spent in factorizations</summary>
    public double GetFactorTime() => _factorTime.Time();

    /// <summary>set time limit on factorization</summary>
    public void SetTimeLimit(double limit) => _timeLimit = limit;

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
        _solveCount = 0;
    }

    /// <summary>consistency check.</summary>
    public new bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        return base.IsConsistent();
#else
        return true;
#endif
    }
}
