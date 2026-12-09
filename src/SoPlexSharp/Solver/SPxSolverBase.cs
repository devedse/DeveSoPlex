// Port of spxsolver.h / spxsolver.hpp (SoPlex 9.0.0): sequential object-oriented simPlex solver.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// Sequential object-oriented SimPlex: the primal and dual simplex algorithm in both entering and leaving form
/// and in row and column representation. In C++ this class inherits from SPxLPBase and SPxBasisBase; here the
/// basis is owned (<see cref="Basis"/>).
/// </summary>
public partial class SPxSolverBase<R> : SPxLPBase<R> where R : struct, INumber<R>
{
    // C++ defines
    public const int HyperPricingThreshold = 5000;
    private const int HyperPricingSize = 100;
    private const double SparsityFactor = 0.6;
    private const int DenseRounds = 5;
    public const double SparsityTradeoff = 0.8;
    private const int MaxNClckSkips = 32;
    private const double SafetyFactor = 1e-2;
    private const int NInitCalls = 200;

    /// <summary>The basis (C++ base class SPxBasisBase); overrides factorize() to call the solver's factorize().</summary>
    private sealed class SolverBasis : SPxBasisBase<R>
    {
        private readonly SPxSolverBase<R> _solver;

        public SolverBasis(SPxSolverBase<R> solver, Timer.TimerType ttype) : base(ttype) => _solver = solver;

        protected internal override void Factorize() => _solver.Factorize();
    }

    internal readonly SPxBasisBase<R> _basis;

    // -------------------------------------------------------------------------------------------
    // Private data
    // -------------------------------------------------------------------------------------------
    private SimplexType _theType;
    private Pricing _thePricing;
    private Representation _theRep;
    internal SolutionPolish _polishObj;
    private Timer _theTime;
    private Timer.TimerType _timerType;
    private double _theCumulativeTime;
    private int _maxIters;
    private double _maxTime;
    private int _nClckSkipsLeft;
    private long _nCallsToTimelim;
    private R _objLimit;
    private bool _useTerminationValue;
    private SPxSolverStatus _mStatus;
    private R _mNonbasicValue;
    private bool _mNonbasicValueUpToDate;
    private R _mPricingViol;
    private bool _mPricingViolUpToDate;
    private R _mPricingViolCo;
    private bool _mPricingViolCoUpToDate;
    private int _mNumViol;
    private R _entertolscale;
    private R _leavetolscale;
    internal R _theShift;
    private R _lastShift;
    private int _mMaxCycle;
    private int _mNumCycle;
    private bool _initialized;
    private SSVectorBase<R>? _solveVector2;
    private SSVectorBase<R>? _solveVector2rhs;
    private SSVectorBase<R>? _solveVector3;
    private SSVectorBase<R>? _solveVector3rhs;
    private SSVectorBase<R>? _coSolveVector2;
    private SSVectorBase<R>? _coSolveVector2rhs;
    private SSVectorBase<R>? _coSolveVector3;
    private SSVectorBase<R>? _coSolveVector3rhs;
    internal int _instableLeaveNum;
    internal bool _instableLeave;
    internal R _instableLeaveVal;
    internal SPxId _instableEnterId;
    internal bool _instableEnter;
    internal R _instableEnterVal;
    private bool _recomputedVectors;
    private int _displayLine;
    private int _displayFreq;
    private R _sparsePricingFactor;
    private readonly DataArray<VarStatus> _oldBasisStatusRows;
    private readonly DataArray<VarStatus> _oldBasisStatusCols;
    private bool _solvingForBoosted;
    private int _storeBasisSimplexFreq;
    private bool _fullPerturbation;
    private int _printBasisMetric;

    // -------------------------------------------------------------------------------------------
    // Protected data
    // -------------------------------------------------------------------------------------------
    /// <summary>array of unit vectors</summary>
    protected UnitVectorBase<R>[] _unitVecs;
    /// <summary>the LP vectors according to representation</summary>
    protected SVSetBase<R> _thevectors;
    /// <summary>the LP coVectors according to representation</summary>
    protected SVSetBase<R> _thecovectors;

    /// <summary>rhs vector for computing the primal vector</summary>
    protected readonly VectorBase<R> _primRhs;
    /// <summary>primal vector</summary>
    protected readonly UpdateVector<R> _primVec;
    /// <summary>rhs vector for computing the dual vector</summary>
    protected readonly VectorBase<R> _dualRhs;
    /// <summary>dual vector</summary>
    protected readonly UpdateVector<R> _dualVec;
    /// <summary>additional vector</summary>
    protected readonly UpdateVector<R> _addVec;

    /// <summary>Upper Row Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theURbound;
    /// <summary>Lower Row Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theLRbound;
    /// <summary>Upper Column Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theUCbound;
    /// <summary>Lower Column Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theLCbound;

    /// <summary>Upper Basic Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theUBbound;
    /// <summary>Lower Basic Feasibility bound</summary>
    protected internal readonly VectorBase<R> _theLBbound;

    /// <summary>feasibility vector rhs</summary>
    protected internal VectorBase<R> _theFrhs = null!;
    /// <summary>feasibility vector</summary>
    protected UpdateVector<R> _theFvec = null!;
    protected internal VectorBase<R> _theCoPrhs = null!;
    protected UpdateVector<R> _theCoPvec = null!;
    protected UpdateVector<R> _thePvec = null!;
    /// <summary>row pricing vector</summary>
    protected UpdateVector<R> _theRPvec = null!;
    /// <summary>column pricing vector</summary>
    protected UpdateVector<R> _theCPvec = null!;

    /// <summary>Upper bound for vars</summary>
    protected internal VectorBase<R> _theUbound = null!;
    /// <summary>Lower bound for vars</summary>
    protected internal VectorBase<R> _theLbound = null!;
    /// <summary>Upper bound for covars</summary>
    protected internal VectorBase<R> _theCoUbound = null!;
    /// <summary>Lower bound for covars</summary>
    protected internal VectorBase<R> _theCoLbound = null!;

    /// <summary>violations of coPvec</summary>
    protected readonly VectorBase<R> _theCoTest;
    /// <summary>violations of pVec</summary>
    protected readonly VectorBase<R> _theTest;

    /// <summary>stores primal ray in case of unboundedness</summary>
    protected readonly DSVectorBase<R> _primalRay;
    /// <summary>stores dual farkas proof in case of infeasibility</summary>
    protected readonly DSVectorBase<R> _dualFarkas;

    /// <summary>number of LEAVE iterations</summary>
    protected internal int _leaveCount;
    /// <summary>number of ENTER iterations</summary>
    protected internal int _enterCount;
    /// <summary>number of primal iterations</summary>
    protected int _primalCount;
    /// <summary>number of solution polishing iterations</summary>
    protected int _polishCount;

    /// <summary>number of performed bound flips</summary>
    protected internal int _boundflips;
    /// <summary>total number of bound flips</summary>
    protected int _totalboundflips;

    /// <summary>the number of degenerate steps during the entering algorithm</summary>
    protected int _enterCycles;
    /// <summary>the number of degenerate steps during the leaving algorithm</summary>
    protected int _leaveCycles;
    /// <summary>the number of degenerate candidates in the entering algorithm</summary>
    protected internal int _enterDegenCand;
    /// <summary>the number of degenerate candidates in the leaving algorithm</summary>
    protected internal int _leaveDegenCand;
    /// <summary>the sum of the primal degeneracy percentage</summary>
    protected R _primalDegenSum;
    /// <summary>the sum of the dual degeneracy percentage</summary>
    protected R _dualDegenSum;

    protected SPxPricer<R>? _thepricer;
    protected SPxRatioTester<R>? _theratiotester;
    protected SPxStarter<R>? _thestarter;

    /// <summary>absolute range of all bounds in the problem</summary>
    protected R _boundrange;
    /// <summary>absolute range of all side in the problem</summary>
    protected R _siderange;
    /// <summary>absolute range of all objective coefficients in the problem</summary>
    protected R _objrange;

    // -------------------------------------------------------------------------------------------
    // Public data (C++ public members)
    // -------------------------------------------------------------------------------------------
    /// <summary>The random number generator used throughout the whole computation.</summary>
    public readonly Random Random = new();

    /// <summary>store indices of infeasible basic variables</summary>
    public readonly DIdxSet Infeasibilities;
    /// <summary>store indices of infeasible basic variables (co)</summary>
    public readonly DIdxSet InfeasibilitiesCo;
    /// <summary>store indices that were changed in the last iteration and must be checked in hyper pricing</summary>
    public readonly DIdxSet UpdateViols;
    public readonly DIdxSet UpdateViolsCo;
    /// <summary>0: index not violated, 1: index violated, 2: index violated and among candidate list</summary>
    public readonly DataArray<int> IsInfeasible;
    public readonly DataArray<int> IsInfeasibleCo;
    /// <summary>These values control the sparse pricing.</summary>
    public bool SparsePricingLeave;
    public bool SparsePricingEnter;
    public bool SparsePricingEnterCo;
    /// <summary>true if hyper sparse pricing is turned on in the leaving Simplex</summary>
    public bool HyperPricingLeave;
    /// <summary>true if hyper sparse pricing is turned on in the entering Simplex</summary>
    public bool HyperPricingEnter;
    /// <summary>number of dense rounds/refactorizations until sparsePricing is enabled again</summary>
    public int RemainingRoundsLeave;
    public int RemainingRoundsEnter;
    public int RemainingRoundsEnterCo;

    /// <summary>dual pricing norms</summary>
    public readonly VectorBase<R> Weights;
    public readonly VectorBase<R> CoWeights;
    /// <summary>are the dual norms already set up?</summary>
    public bool WeightsAreSetup;

    /// <summary>time spent in setupPupdate(), sparse computation</summary>
    public Timer MultTimeSparse;
    /// <summary>time spent in setupPupdate(), full computation</summary>
    public Timer MultTimeFull;
    /// <summary>time spent in setupPupdate(), columnwise computation</summary>
    public Timer MultTimeColwise;
    /// <summary>time spent in setupPupdate() w/o sparsity information</summary>
    public Timer MultTimeUnsetup;
    /// <summary>number of products with sparse SPxVector</summary>
    public int MultSparseCalls;
    /// <summary>number of products with dense SPxVector</summary>
    public int MultFullCalls;
    /// <summary>number of products columnwise</summary>
    public int MultColwiseCalls;
    /// <summary>number of products w/o sparsity information</summary>
    public int MultUnsetupCalls;

    /// <summary>supplementary variable information, 0: continous variable, 1: integer variable</summary>
    public readonly DataArray<int> IntegerVariables;

    /// <summary>message handler (C++ public member spxout; shadows the LP's)</summary>
    public new SPxOut? spxout;

    // -------------------------------------------------------------------------------------------
    // Construction
    // -------------------------------------------------------------------------------------------

    public SPxSolverBase(SimplexType pType = SimplexType.Leave, Representation pRep = Representation.Row,
        Timer.TimerType ttype = Timer.TimerType.UserTime)
    {
        _theType = pType;
        _thePricing = Pricing.Full;
        _theRep = pRep;
        _polishObj = SolutionPolish.Off;
        _timerType = ttype;
        _theCumulativeTime = 0.0;
        _maxIters = -1;
        _maxTime = Spx.Infinity;
        _nClckSkipsLeft = 0;
        _nCallsToTimelim = 0;
        _objLimit = Num<R>.Infinity;
        _useTerminationValue = true;
        _mStatus = SPxSolverStatus.Unknown;
        _mNonbasicValue = R.Zero;
        _mNonbasicValueUpToDate = false;
        _mPricingViol = R.Zero;
        _mPricingViolUpToDate = false;
        _mPricingViolCo = R.Zero;
        _mPricingViolCoUpToDate = false;
        _mNumViol = 0;
        _entertolscale = R.One;
        _leavetolscale = R.One;
        _theShift = R.Zero;
        _mMaxCycle = 100;
        _mNumCycle = 0;
        _initialized = false;
        _displayLine = 0;
        _displayFreq = 200;
        _sparsePricingFactor = Num<R>.From(SparsityFactor);
        _fullPerturbation = false;
        _printBasisMetric = 0;
        _oldBasisStatusRows = new DataArray<VarStatus>();
        _oldBasisStatusCols = new DataArray<VarStatus>();
        _unitVecs = [];
        _primRhs = new VectorBase<R>(0);
        _primVec = new UpdateVector<R>(0);
        _dualRhs = new VectorBase<R>(0);
        _dualVec = new UpdateVector<R>(0);
        _addVec = new UpdateVector<R>(0);
        _theURbound = new VectorBase<R>(0);
        _theLRbound = new VectorBase<R>(0);
        _theUCbound = new VectorBase<R>(0);
        _theLCbound = new VectorBase<R>(0);
        _theUBbound = new VectorBase<R>(0);
        _theLBbound = new VectorBase<R>(0);
        _theCoTest = new VectorBase<R>(0);
        _theTest = new VectorBase<R>(0);
        _primalRay = new DSVectorBase<R>();
        _dualFarkas = new DSVectorBase<R>();
        _thepricer = null;
        _theratiotester = null;
        _thestarter = null;
        _boundrange = R.Zero;
        _siderange = R.Zero;
        _objrange = R.Zero;
        Infeasibilities = new DIdxSet(0);
        InfeasibilitiesCo = new DIdxSet(0);
        UpdateViols = new DIdxSet();
        UpdateViolsCo = new DIdxSet();
        IsInfeasible = new DataArray<int>(0);
        IsInfeasibleCo = new DataArray<int>(0);
        SparsePricingLeave = false;
        SparsePricingEnter = false;
        SparsePricingEnterCo = false;
        HyperPricingLeave = true;
        HyperPricingEnter = true;
        RemainingRoundsLeave = 0;
        RemainingRoundsEnter = 0;
        RemainingRoundsEnterCo = 0;
        Weights = new VectorBase<R>(0);
        CoWeights = new VectorBase<R>(0);
        WeightsAreSetup = false;
        MultSparseCalls = 0;
        MultFullCalls = 0;
        MultColwiseCalls = 0;
        MultUnsetupCalls = 0;
        IntegerVariables = new DataArray<int>(0);

        _basis = new SolverBasis(this, ttype);

        _theTime = TimerFactory.CreateTimer(_timerType);
        MultTimeSparse = TimerFactory.CreateTimer(_timerType);
        MultTimeFull = TimerFactory.CreateTimer(_timerType);
        MultTimeColwise = TimerFactory.CreateTimer(_timerType);
        MultTimeUnsetup = TimerFactory.CreateTimer(_timerType);

        _thevectors = _cols;
        _thecovectors = _rows;

        _basis._theLP = this;
        InitRep(pRep);
    }

    // -------------------------------------------------------------------------------------------
    // Basic access
    // -------------------------------------------------------------------------------------------

    /// <summary>set display output (also for the LP part).</summary>
    public new void SetOutstream(SPxOut newOutstream)
    {
        spxout = newOutstream;
        base.spxout = newOutstream;
    }

    /// <summary>set the tolerances to be used by the solver.</summary>
    public override void SetTolerances(Tolerances? newTolerances) => _tolerances = newTolerances;

    /// <summary>set refactor threshold for nonzeros in last factorized basis matrix compared to updated basis matrix</summary>
    public void SetNonzeroFactor(R f) => _basis._nonzeroFactor = f;

    /// <summary>set refactor threshold for fill-in in current factor update compared to fill-in in last factorization</summary>
    public void SetFillFactor(R f) => _basis._fillFactor = f;

    /// <summary>set refactor threshold for memory growth in current factor update compared to the last factorization</summary>
    public void SetMemFactor(R f) => _basis._memFactor = f;

    public int Version => Spx.Version;
    public int Subversion => 0;

    /// <summary>return the current basis representation.</summary>
    public Representation Rep
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _theRep;
    }

    /// <summary>return current Type.</summary>
    public SimplexType Type
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _theType;
    }

    /// <summary>return current Pricing.</summary>
    public Pricing Pricing => _thePricing;

    /// <summary>return current starter.</summary>
    public SPxStarter<R>? Starter => _thestarter;

    /// <summary>the basis (C++ basis()).</summary>
    public SPxBasisBase<R> Basis => _basis;

    /// <summary>return loaded SPxPricer.</summary>
    public SPxPricer<R>? GetPricer() => _thepricer;

    /// <summary>return loaded SLinSolver.</summary>
    public ISLinSolver<R>? SlinSolver() => _basis._factor;

    /// <summary>return loaded SPxRatioTester.</summary>
    public SPxRatioTester<R>? RatioTester() => _theratiotester;

    // -------------------------------------------------------------------------------------------
    // Setup (spxsolver.hpp)
    // -------------------------------------------------------------------------------------------

    /// <summary>read LP from input stream.</summary>
    public override bool Read(TextReader input, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null)
    {
        if (_initialized)
        {
            Clear();
            UnInit();

            _thepricer?.Clear();
            _theratiotester?.Clear();
        }

        _basis.UnLoad();

        if (!base.Read(input, rowNames, colNames, intVars))
            return false;

        _basis._theLP = this;

        return true;
    }

    /// <summary>reload LP.</summary>
    public virtual void ReLoad()
    {
        ForceRecompNonbasicValue();
        UnInit();
        _basis.UnLoad();
        _basis._theLP = this;
        _mStatus = SPxSolverStatus.Unknown;

        _thepricer?.Clear();
        _theratiotester?.Clear();
    }

    /// <summary>copy LP.</summary>
    public virtual void LoadLP(SPxLPBase<R> lp, bool initSlackBasis = true)
    {
        Clear();
        UnInit();
        _basis.UnLoad();
        ResetClockStats();

        _thepricer?.Clear();
        _theratiotester?.Clear();

        Assign(lp);
        ReDim();
        _basis.Load(this, initSlackBasis);
    }

    /// <summary>setup linear solver to use.</summary>
    public virtual void SetBasisSolver(ISLinSolver<R> slu, bool destroy = false)
    {
        slu.Spxout = spxout;
        _basis.LoadBasisSolver(slu, destroy);
    }

    /// <summary>set a start basis.</summary>
    public virtual void LoadBasis(BasisDesc pDesc)
    {
        UnInit();

        if (_basis.Status == SPxBasisStatus.NoProblem)
            _basis.Load(this, false);

        SetBasisStatus(SPxBasisStatus.Regular);
        _basis.LoadDesc(pDesc);
    }

    /// <summary>setup pricer to use.</summary>
    public virtual void SetPricer(SPxPricer<R>? x, bool destroy = false)
    {
        if (x != null && x != _thepricer)
        {
            SetPricing(Pricing.Full);

            if (IsInitialized)
                x.Load(this);
            else
                x.Clear();
        }

        if (_thepricer != null && _thepricer != x)
            _thepricer.Clear();

        _thepricer = x;

        _thepricer?.SetTolerances(_tolerances);
    }

    /// <summary>setup ratio-tester to use.</summary>
    public virtual void SetTester(SPxRatioTester<R>? x, bool destroy = false)
    {
        _theratiotester = x;

        // set the solver pointer inside the ratiotester
        if (_theratiotester != null)
        {
            if (IsInitialized)
                _theratiotester.Load(this);
            else
                _theratiotester.Clear();

            _theratiotester.SetTolerances(_tolerances);
        }
    }

    /// <summary>setup starting basis generator to use.</summary>
    public virtual void SetStarter(SPxStarter<R>? x, bool destroy = false)
    {
        _thestarter = x;
        _thestarter?.SetTolerances(_tolerances);
    }

    /// <summary>set LEAVE or ENTER algorithm.</summary>
    public void SetType(SimplexType tp)
    {
        if (_theType != tp)
        {
            _theType = tp;

            ForceRecompNonbasicValue();

            UnInit();
            RemainingRoundsLeave = 0;
            RemainingRoundsEnter = 0;
            RemainingRoundsEnterCo = 0;

            spxout?.Msg(SPxOut.Verbosity.Info3, "Switching to " + (tp == SimplexType.Leave ? "leaving" : "entering") + " algorithm\n");
        }
    }

    /// <summary>initialize ROW or COLUMN representation.</summary>
    public void InitRep(Representation pRep)
    {
        _theRep = pRep;

        if (_theRep == Representation.Column)
        {
            _thevectors = _cols;
            _thecovectors = _rows;
            _theFrhs = _primRhs;
            _theFvec = _primVec;
            _theCoPrhs = _dualRhs;
            _theCoPvec = _dualVec;
            _thePvec = _addVec;
            _theRPvec = _theCoPvec;
            _theCPvec = _thePvec;
            _theUbound = _theUCbound;
            _theLbound = _theLCbound;
            _theCoUbound = _theURbound;
            _theCoLbound = _theLRbound;
        }
        else
        {
            Debug.Assert(_theRep == Representation.Row);

            _thevectors = _rows;
            _thecovectors = _cols;
            _theFrhs = _dualRhs;
            _theFvec = _dualVec;
            _theCoPrhs = _primRhs;
            _theCoPvec = _primVec;
            _thePvec = _addVec;
            _theRPvec = _thePvec;
            _theCPvec = _theCoPvec;
            _theUbound = _theURbound;
            _theLbound = _theLRbound;
            _theCoUbound = _theUCbound;
            _theCoLbound = _theLCbound;
        }

        UnInit();
        ReDim();

        ForceRecompNonbasicValue();

        _basis.SetRep();

        if (_basis.Status > SPxBasisStatus.NoProblem)
            _basis.LoadDesc(_basis.Desc);

        if (_thepricer != null && _thepricer.Solver() == this)
            _thepricer.SetRep(pRep);
    }

    /// <summary>switch to ROW or COLUMN representation if not already used.</summary>
    public void SetRep(Representation pRep)
    {
        if (pRep != _theRep)
        {
            InitRep(pRep);
            RemainingRoundsLeave = 0;
            RemainingRoundsEnter = 0;
            RemainingRoundsEnterCo = 0;
        }
    }

    /// <summary>setup all vecs fresh</summary>
    protected virtual void ReinitializeVecs()
    {
        _initialized = true;

        if (Type == SimplexType.Enter)
        {
            if (Rep == Representation.Column)
                SetPrimalBounds();
            else
                SetDualRowBounds();

            SetEnterBounds();
            ComputeEnterCoPrhs();
        }
        else
        {
            if (Rep == Representation.Row)
                SetPrimalBounds();
            else
                SetDualColBounds();

            SetLeaveBounds();
            ComputeLeaveCoPrhs();
        }

        _basis.CoSolve(_theCoPvec, _theCoPrhs);
        ComputePvec();
        ComputeFrhs();
        _basis.Solve(_theFvec, _theFrhs);

        _theShift = R.Zero;
        _lastShift = R.Zero;

        if (Type == SimplexType.Enter)
        {
            ComputeCoTest();
            ComputeTest();
        }
        else
        {
            ComputeFtest();
        }

        Debug.Assert(TestBoundsOk());
    }

    private bool TestBoundsOk()
    {
        TestBounds();
        return true;
    }

    /// <summary>reset timers and counters</summary>
    protected void ResetClockStats()
    {
        _nClckSkipsLeft = 0;
        _nCallsToTimelim = 0;
        _theCumulativeTime = 0.0;
    }

    /// <summary>intialize data structures.</summary>
    public virtual void Init()
    {
        Debug.Assert(_thepricer != null);
        Debug.Assert(_theratiotester != null);

        if (!_initialized)
        {
            _initialized = true;
            ClearUpdateVecs();
            ReDim();

            if (_basis.Status <= SPxBasisStatus.NoProblem || _basis.Solver() != this)
                _basis.Load(this);

            _initialized = false;
        }

        if (!_basis._matrixIsSetup)
            _basis.LoadDesc(_basis.Desc);

        // Inna/Tobi: don't "upgrade" a singular basis to a regular one
        if (_basis.Status == SPxBasisStatus.Singular)
            return;

        // catch pathological case for LPs with zero constraints
        if (Dim() == 0)
            _basis._factorized = true;

        // we better factorize explicitly before solving
        if (!_basis._factorized)
        {
            try
            {
                _basis.FactorizeBase();
            }
            catch (SPxException)
            {
                // try to repair singular basis
                Debug.Assert(_basis.Status <= SPxBasisStatus.Singular);
                _basis.RestoreInitialBasis();
                _basis.FactorizeBase();
                Debug.Assert(_basis._factorized);
            }
        }

        _mNumCycle = 0;

        if (Type == SimplexType.Enter)
        {
            if (Rep == Representation.Column)
            {
                SetPrimalBounds();
                SetBasisStatus(SPxBasisStatus.Primal);
            }
            else
            {
                SetDualRowBounds();
                SetBasisStatus(SPxBasisStatus.Dual);
            }

            SetEnterBounds();
            ComputeEnterCoPrhs();
            // prepare support vectors for sparse pricing
            Infeasibilities.SetMax(Dim());
            InfeasibilitiesCo.SetMax(CoDim());
            IsInfeasible.ReSize(Dim());
            IsInfeasibleCo.ReSize(CoDim());
            _theratiotester!.SetDelta(EnterTol());
        }
        else
        {
            if (Rep == Representation.Row)
            {
                SetPrimalBounds();
                SetBasisStatus(SPxBasisStatus.Primal);
            }
            else
            {
                SetDualColBounds();
                SetBasisStatus(SPxBasisStatus.Dual);
            }

            SetLeaveBounds();
            ComputeLeaveCoPrhs();
            // prepare support vectors for sparse pricing
            Infeasibilities.SetMax(Dim());
            IsInfeasible.ReSize(Dim());
            _theratiotester!.SetDelta(LeaveTol());
        }

        _basis.CoSolve(_theCoPvec, _theCoPrhs);
        ComputePvec();

        ComputeFrhs();
        _basis.Solve(_theFvec, _theFrhs);

        _theShift = R.Zero;

        if (Type == SimplexType.Enter)
        {
            ShiftFvec();
            _lastShift = _theShift + EnterTol();

            ComputeCoTest();
            ComputeTest();
        }
        else
        {
            ShiftPvec();
            _lastShift = _theShift + LeaveTol();

            ComputeFtest();
        }

        if (!_initialized)
        {
            _thepricer!.Load(this);
            _theratiotester.Load(this);
            _initialized = true;
        }
    }

    /// <summary>set FULL or PARTIAL pricing.</summary>
    public void SetPricing(Pricing pr)
    {
        _thePricing = pr;

        if (_initialized && Type == SimplexType.Enter)
        {
            ComputePvec();
            ComputeCoTest();
            ComputeTest();
        }
    }

    /// <summary>reset dimensions of vectors according to loaded LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void ReDim()
    {
        int newsize = NCols > NRows ? NCols : NRows;

        if (newsize > _unitVecs.Length)
        {
            var nu = new UnitVectorBase<R>[newsize];
            Array.Copy(_unitVecs, nu, _unitVecs.Length);
            _unitVecs = nu;

            while (newsize-- > 0)
                _unitVecs[newsize] = new UnitVectorBase<R>(newsize);
        }

        if (IsInitialized)
        {
            _theFrhs.ReDim(Dim());
            _theFvec.ReDim(Dim());
            _thePvec.ReDim(CoDim());

            _theCoPrhs.ReDim(Dim());
            _theCoPvec.ReDim(Dim());

            _theTest.ReDim(CoDim());
            _theCoTest.ReDim(Dim());

            _theURbound.ReDim(NRows);
            _theLRbound.ReDim(NRows);
            _theUCbound.ReDim(NCols);
            _theLCbound.ReDim(NCols);
            _theUBbound.ReDim(Dim());
            _theLBbound.ReDim(Dim());
        }
    }

    /// <summary>clear all data in solver.</summary>
    public override void Clear()
    {
        _unitVecs = [];

        _dualRhs.Clear();
        _dualVec.Clear();
        _primRhs.Clear();
        _primVec.Clear();
        _addVec.Clear();
        _theURbound.Clear();
        _theLRbound.Clear();
        _theUCbound.Clear();
        _theLCbound.Clear();
        _theTest.Clear();
        _theCoTest.Clear();

        ForceRecompNonbasicValue();
        UnInit();
        base.Clear();
        SetBasisStatus(SPxBasisStatus.NoProblem);

        // clear the basis only if theLP is present, because LP data (nrows, ncols) is used in reDim()
        if (_basis._theLP != null)
            _basis.ReDim();

        Infeasibilities.Clear();
        InfeasibilitiesCo.Clear();
        IsInfeasible.Clear();
        IsInfeasibleCo.Clear();
    }

    /// <summary>unscales the LP and reloads the basis</summary>
    public void UnscaleLPandReloadBasis()
    {
        UnscaleLP();
        InvalidateBasis();
    }

    /// <summary>invalidates the basis, triggers refactorization</summary>
    public void InvalidateBasis()
    {
        UnInit();
        _basis.Invalidate();
    }

    /// <summary>reset the update vectors</summary>
    protected virtual void ClearUpdateVecs()
    {
        _theFvec.ClearUpdate();
        _thePvec.ClearUpdate();
        _theCoPvec.ClearUpdate();
        _solveVector2 = null;
        _solveVector3 = null;
        _coSolveVector2 = null;
        _coSolveVector3 = null;
    }

    /// <summary>Factorize basis matrix (overrides the basis' factorize()).</summary>
    public virtual void Factorize()
    {
        spxout?.Msg(SPxOut.Verbosity.Info3, " --- refactorizing basis matrix\n");

        try
        {
            _basis.FactorizeBase();
        }
        catch (SPxStatusException)
        {
            Debug.Assert(_basis.Status == SPxBasisStatus.Singular);
            _mStatus = SPxSolverStatus.Singular;
            var s = new StringBuilder();
            var os = OStream.ForString(s);
            os.Write("Basis is singular (numerical troubles, feastol = ").Write(_tolerances!.FloatingPointFeastol)
              .Write(", opttol = ").Write(_tolerances.FloatingPointOpttol).Write(")");
            throw new SPxStatusException(s.ToString());
        }

        if (!_initialized)
        {
            Init(); // not sure if init() is neccessary here
            // we must not go on here because not all vectors would be set up correctly
            return;
        }

        if (_basis.Status >= SPxBasisStatus.Regular)
        {
            if (Type == SimplexType.Leave)
            {
                ComputeFrhs();
                _basis.Solve(_theFvec, _theFrhs);
                _basis.CoSolve(_theCoPvec, _theCoPrhs);
                ComputeFtest();
            }
            else
            {
                Debug.Assert(Type == SimplexType.Enter);

                _basis.CoSolve(_theCoPvec, _theCoPrhs);
                ComputeCoTest();

                if (Pricing == Pricing.Full)
                {
                    // only compute the test vector if the pricing violations are not yet small enough
                    if (Rep == Representation.Row && _mPricingViolCo < EnterTol() && _mPricingViol < EnterTol())
                        ComputePvec();

                    ComputeTest();
                }
            }
        }
    }

    /// <summary>maximal infeasibility of basis</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual R MaxInfeas()
    {
        R inf = R.Zero;

        if (Type == SimplexType.Enter)
        {
            for (int i = 0; i < Dim(); i++)
            {
                if (_theFvec[i] > _theUBbound[i])
                    inf = Spx.Max(inf, _theFvec[i] - _theUBbound[i]);
                else if (_theFvec[i] < _theLBbound[i])
                    inf = Spx.Max(inf, _theLBbound[i] - _theFvec[i]);
            }
        }
        else
        {
            Debug.Assert(Type == SimplexType.Leave);

            for (int i = 0; i < Dim(); i++)
            {
                if (_theCoPvec[i] > _theCoUbound[i])
                    inf = Spx.Max(inf, _theCoPvec[i] - _theCoUbound[i]);
                else if (_theCoPvec[i] < _theCoLbound[i])
                    inf = Spx.Max(inf, _theCoLbound[i] - _theCoPvec[i]);
            }

            for (int i = 0; i < CoDim(); i++)
            {
                if (_thePvec[i] > _theUbound[i])
                    inf = Spx.Max(inf, _thePvec[i] - _theUbound[i]);
                else if (_thePvec[i] < _theLbound[i])
                    inf = Spx.Max(inf, _theLbound[i] - _thePvec[i]);
            }
        }

        return inf;
    }

    /// <summary>maximal infeasibility of basis</summary>
    public virtual R MaxSubopt()
    {
        R sub = R.Zero;

        if (_mPricingViolUpToDate)
            sub = Spx.Max(sub, _mPricingViol);

        if (_mPricingViolCoUpToDate)
            sub = Spx.Max(sub, _mPricingViolCo);

        return sub;
    }

    /// <summary>check for violations above tol and immediately return false w/o checking the remaining values</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual bool NoViols(R tol)
    {
        Debug.Assert(tol >= R.Zero);

        if (Type == SimplexType.Enter)
        {
            for (int i = 0; i < Dim(); i++)
            {
                if (_theFvec[i] - _theUBbound[i] > tol)
                    return false;

                if (_theLBbound[i] - _theFvec[i] > tol)
                    return false;
            }
        }
        else
        {
            Debug.Assert(Type == SimplexType.Leave);

            for (int i = 0; i < Dim(); i++)
            {
                if (_theCoPvec[i] - _theCoUbound[i] > tol)
                    return false;

                if (_theCoLbound[i] - _theCoPvec[i] > tol)
                    return false;
            }

            for (int i = 0; i < CoDim(); i++)
            {
                if (_thePvec[i] - _theUbound[i] > tol)
                    return false;

                if (_theLbound[i] - _thePvec[i] > tol)
                    return false;
            }
        }

        return true;
    }

    /// <summary>Compute part of objective value. This method is called from value() in order to compute the part
    /// of the objective value resulting from nonbasic variables for COLUMN Representation.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected R NonbasicValue()
    {
        int i;
        var val = new StableSum<R>();
        BasisDesc ds = _basis.Desc;

        if (_mNonbasicValueUpToDate)
            return _mNonbasicValue;

        if (Rep == Representation.Column)
        {
            if (Type == SimplexType.Leave)
            {
                for (i = NCols - 1; i >= 0; --i)
                {
                    switch (ds.ColStatus(i))
                    {
                        case DescStatus.POnUpper:
                            val.Add(_theUCbound[i] * Upper(i));
                            break;
                        case DescStatus.POnLower:
                            val.Add(_theLCbound[i] * Lower(i));
                            break;
                        case DescStatus.PFixed:
                            Debug.Assert(Spx.EQ(Lower(i), Upper(i), Num<R>.From(Epsilon())));
                            val.Add(MaxObj(i) * Lower(i));
                            break;
                        default:
                            break;
                    }
                }

                for (i = NRows - 1; i >= 0; --i)
                {
                    switch (ds.RowStatus(i))
                    {
                        case DescStatus.POnUpper:
                            val.Add(_theLRbound[i] * Rhs(i));
                            break;
                        case DescStatus.POnLower:
                            val.Add(_theURbound[i] * Lhs(i));
                            break;
                        case DescStatus.PFixed:
                            Debug.Assert(Spx.EQ(Lhs(i), Rhs(i), Num<R>.From(Epsilon())));
                            val.Add(MaxRowObj(i) * Lhs(i));
                            break;
                        default:
                            break;
                    }
                }
            }
            else
            {
                Debug.Assert(Type == SimplexType.Enter);

                for (i = NCols - 1; i >= 0; --i)
                {
                    switch (ds.ColStatus(i))
                    {
                        case DescStatus.POnUpper:
                            val.Add(MaxObj(i) * _theUCbound[i]);
                            break;
                        case DescStatus.POnLower:
                            val.Add(MaxObj(i) * _theLCbound[i]);
                            break;
                        case DescStatus.PFixed:
                            Debug.Assert(Spx.EQ(_theLCbound[i], _theUCbound[i], Num<R>.From(Epsilon())));
                            val.Add(MaxObj(i) * _theLCbound[i]);
                            break;
                        default:
                            break;
                    }
                }

                for (i = NRows - 1; i >= 0; --i)
                {
                    switch (ds.RowStatus(i))
                    {
                        case DescStatus.POnUpper:
                            val.Add(MaxRowObj(i) * _theLRbound[i]);
                            break;
                        case DescStatus.POnLower:
                            val.Add(MaxRowObj(i) * _theURbound[i]);
                            break;
                        case DescStatus.PFixed:
                            Debug.Assert(Spx.EQ(_theLRbound[i], _theURbound[i], Num<R>.From(Epsilon())));
                            val.Add(MaxRowObj(i) * _theURbound[i]);
                            break;
                        default:
                            break;
                    }
                }
            }
        }
        else
        {
            Debug.Assert(Rep == Representation.Row);
            Debug.Assert(Type == SimplexType.Enter);

            for (i = NCols - 1; i >= 0; --i)
            {
                switch (ds.ColStatus(i))
                {
                    case DescStatus.DOnUpper:
                        val.Add(_theUCbound[i] * Lower(i));
                        break;
                    case DescStatus.DOnLower:
                        val.Add(_theLCbound[i] * Upper(i));
                        break;
                    case DescStatus.DOnBoth:
                        val.Add(_theLCbound[i] * Upper(i));
                        val.Add(_theUCbound[i] * Lower(i));
                        break;
                    default:
                        break;
                }
            }

            for (i = NRows - 1; i >= 0; --i)
            {
                switch (ds.RowStatus(i))
                {
                    case DescStatus.DOnUpper:
                        val.Add(_theURbound[i] * Lhs(i));
                        break;
                    case DescStatus.DOnLower:
                        val.Add(_theLRbound[i] * Rhs(i));
                        break;
                    case DescStatus.DOnBoth:
                        val.Add(_theLRbound[i] * Rhs(i));
                        val.Add(_theURbound[i] * Lhs(i));
                        break;
                    default:
                        break;
                }
            }
        }

        if (!_mNonbasicValueUpToDate)
        {
            _mNonbasicValue = val.Value;
            _mNonbasicValueUpToDate = true;
        }

        return val.Value;
    }

    /// <summary>current objective value.</summary>
    public virtual R Value()
    {
        Debug.Assert(IsInitialized);

        R x;

        // calling value() without having a suitable status is an error.
        if (!IsInitialized)
            return Num<R>.Infinity;

        if (Rep == Representation.Row)
        {
            if (Type == SimplexType.Leave)
                x = R.CreateTruncating((int)SpxSense()) * (CoPvec() * FRhs()); // the contribution of maxRowObj() is missing
            else
                x = R.CreateTruncating((int)SpxSense()) * (NonbasicValue() + (CoPvec() * FRhs()));
        }
        else
            x = R.CreateTruncating((int)SpxSense()) * (NonbasicValue() + FVec() * CoPrhs());

        return x + ObjOffset();
    }

    /// <summary>helper method to update the nonbasic value (returns whether the value is up to date).</summary>
    public bool UpdateNonbasicValue(R objChange)
    {
        if (_mNonbasicValueUpToDate)
            _mNonbasicValue += objChange;

        return _mNonbasicValueUpToDate;
    }

    /// <summary>force recomputation of nonbasic value</summary>
    public void ForceRecompNonbasicValue()
    {
        _mNonbasicValue = R.Zero;
        _mNonbasicValueUpToDate = false;
    }

    /// <summary>Factorize basis matrix and recompute vectors.</summary>
    public virtual void FactorizeAndRecompute()
    {
        if (_basis.LastUpdate() > 0)
            Factorize();

        ComputeFrhs();
        _basis.Solve(_theFvec, _theFrhs);

        if (Type == SimplexType.Leave)
            ComputeLeaveCoPrhs();
        else
            ComputeEnterCoPrhs();

        _basis.CoSolve(_theCoPvec, _theCoPrhs);
        ComputePvec();

        ForceRecompNonbasicValue();

        spxout?.Msg(SPxOut.Verbosity.Info2, " --- checking feasibility and optimality\n");

        if (Type == SimplexType.Leave)
            ComputeFtest();
        else
        {
            ComputeCoTest();
            ComputeTest();
        }
    }

    /// <summary>enable or disable hyper sparse pricing</summary>
    public void HyperPricing(bool h)
    {
        HyperPricingEnter = h;
        HyperPricingLeave = h;

        if (h)
        {
            UpdateViols.SetMax(Dim());
            UpdateViolsCo.SetMax(CoDim());
        }
    }

    // -------------------------------------------------------------------------------------------
    // Tolerances and parameters
    // -------------------------------------------------------------------------------------------

    /// <summary>values |x| &lt; epsilon are considered to be 0.</summary>
    public double Epsilon() => _tolerances!.Epsilon;

    /// <summary>feasibility tolerance maintained by ratio test during ENTER algorithm.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R EnterTol()
    {
        if (_theRep == Representation.Column)
            return Num<R>.From(_tolerances!.FloatingPointFeastol) * _entertolscale;
        return Num<R>.From(_tolerances!.FloatingPointOpttol) * _entertolscale;
    }

    /// <summary>feasibility tolerance maintained by ratio test during LEAVE algorithm.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public R LeaveTol()
    {
        if (_theRep == Representation.Column)
            return Num<R>.From(_tolerances!.FloatingPointOpttol) * _leavetolscale;
        return Num<R>.From(_tolerances!.FloatingPointFeastol) * _leavetolscale;
    }

    public void ScaleEntertol(R d) => _entertolscale = d;

    public void ScaleLeavetol(R d) => _leavetolscale = d;

    public void ScaleTolerances(R d)
    {
        ScaleEntertol(d);
        ScaleLeavetol(d);
    }

    /// <summary>guaranteed primal and dual bound violation for optimal solution, returning the maximum of floatingPointFeastol() and floatingPointOpttol().</summary>
    public R Delta() => Num<R>.From(Spx.Max(_tolerances!.FloatingPointFeastol, _tolerances.FloatingPointOpttol));

    /// <summary>set timing type</summary>
    public void SetTiming(Timer.TimerType ttype)
    {
        _theTime = TimerFactory.SwitchTimer(_theTime, ttype);
        MultTimeSparse = TimerFactory.SwitchTimer(MultTimeSparse, ttype);
        MultTimeFull = TimerFactory.SwitchTimer(MultTimeFull, ttype);
        MultTimeColwise = TimerFactory.SwitchTimer(MultTimeColwise, ttype);
        MultTimeUnsetup = TimerFactory.SwitchTimer(MultTimeUnsetup, ttype);
        _timerType = ttype;
    }

    /// <summary>return timing type</summary>
    public Timer.TimerType GetTiming() => _timerType;

    /// <summary>set display frequency</summary>
    public void SetDisplayFreq(int freq) => _displayFreq = freq;

    /// <summary>get display frequency</summary>
    public int GetDisplayFreq() => _displayFreq;

    /// <summary>print basis metric within the usual output</summary>
    public void SetMetricInformation(int type) => _printBasisMetric = type;

    /// <summary>adjust conditions for (hyper) sparse pricing</summary>
    public void SetSparsePricingFactor(R fac) => _sparsePricingFactor = fac;

    /// <summary>get old basis status rows</summary>
    public DataArray<VarStatus> GetOldBasisStatusRows() => _oldBasisStatusRows;

    /// <summary>get old basis status cols</summary>
    public DataArray<VarStatus> GetOldBasisStatusCols() => _oldBasisStatusCols;

    /// <summary>set the _solvingForBoosted flag</summary>
    public void SetSolvingForBoosted(bool value) => _solvingForBoosted = value;

    /// <summary>set the _storeBasisSimplexFreq parameter</summary>
    public void SetStoreBasisFreqForBoosting(int freq) => _storeBasisSimplexFreq = freq;

    /// <summary>maximum number of degenerate simplex steps before we detect cycling</summary>
    public int MaxCycle() => _mMaxCycle;

    /// <summary>actual number of degenerate simplex steps encountered so far</summary>
    public int NumCycle() => _mNumCycle;

    /// <summary>perturb entire problem or only the bounds relevant to the current pivot</summary>
    public void UseFullPerturbation(bool full) => _fullPerturbation = full;

    public virtual R GetBasisMetric(int type) => _basis.GetMatrixMetric(type);

    /// <summary>solution polishing</summary>
    public void SetSolutionPolishing(SolutionPolish polishObj) => _polishObj = polishObj;

    public SolutionPolish GetSolutionPolishing() => _polishObj;

    /// <summary>true if objective limit should be used in the next solve</summary>
    public bool IsTerminationValueEnabled() => _useTerminationValue;

    /// <summary>toggle objective limit for next solve</summary>
    public void ToggleTerminationValue(bool enable) => _useTerminationValue = enable;

    // -------------------------------------------------------------------------------------------
    // Dimensions and vectors
    // -------------------------------------------------------------------------------------------

    /// <summary>dimension of basis matrix.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int Dim() => _thecovectors.Num;

    /// <summary>codimension.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CoDim() => _thevectors.Num;

    /// <summary>id of i'th vector.</summary>
    public SPxId Id(int i)
    {
        if (Rep == Representation.Row)
            return new SPxId(RId(i));
        return new SPxId(CId(i));
    }

    /// <summary>id of i'th covector.</summary>
    public SPxId CoId(int i)
    {
        if (Rep == Representation.Row)
            return new SPxId(CId(i));
        return new SPxId(RId(i));
    }

    /// <summary>Is p_id an SPxId ?</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsId(SPxId pId) => pId.Info * (int)_theRep > 0;

    /// <summary>Is p_id a CoId.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsCoId(SPxId pId) => pId.Info * (int)_theRep < 0;

    /// <summary>i'th vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SVectorBase<R> Vector(int i) => _thevectors[i];

    /// <summary>vector associated to rid.</summary>
    public SVectorBase<R> Vector(SPxRowId rid)
    {
        Debug.Assert(rid.IsValid);
        return Rep == Representation.Row ? _thevectors[Number(rid)] : _unitVecs[Number(rid)];
    }

    /// <summary>vector associated to cid.</summary>
    public SVectorBase<R> Vector(SPxColId cid)
    {
        Debug.Assert(cid.IsValid);
        return Rep == Representation.Column ? _thevectors[Number(cid)] : _unitVecs[Number(cid)];
    }

    /// <summary>vector associated to p_id.</summary>
    public SVectorBase<R> Vector(SPxId pId)
    {
        Debug.Assert(pId.IsValid);
        return pId.IsSPxRowId ? Vector(new SPxRowId(pId)) : Vector(new SPxColId(pId));
    }

    /// <summary>i'th covector of LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SVectorBase<R> CoVector(int i) => _thecovectors[i];

    /// <summary>covector associated to rid.</summary>
    public SVectorBase<R> CoVector(SPxRowId rid)
    {
        Debug.Assert(rid.IsValid);
        return Rep == Representation.Column ? _thecovectors[Number(rid)] : _unitVecs[Number(rid)];
    }

    /// <summary>covector associated to cid.</summary>
    public SVectorBase<R> CoVector(SPxColId cid)
    {
        Debug.Assert(cid.IsValid);
        return Rep == Representation.Row ? _thecovectors[Number(cid)] : _unitVecs[Number(cid)];
    }

    /// <summary>covector associated to p_id.</summary>
    public SVectorBase<R> CoVector(SPxId pId)
    {
        Debug.Assert(pId.IsValid);
        return pId.IsSPxRowId ? CoVector(new SPxRowId(pId)) : CoVector(new SPxColId(pId));
    }

    /// <summary>return i'th unitvector.</summary>
    public SVectorBase<R> UnitVector(int i) => _unitVecs[i];

    /// <summary>Status of i'th variable.</summary>
    public DescStatus VarStatusOf(int i) => _basis.Desc.Status(i);

    /// <summary>Status of i'th covariable.</summary>
    public DescStatus CovarStatus(int i) => _basis.Desc.CoStatus(i);

    /// <summary>does stat describe a basic index ?</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsBasic(DescStatus stat) => (int)stat * (int)_theRep > 0;

    /// <summary>is the p_id 'th vector basic ?</summary>
    public bool IsBasic(SPxId pId)
    {
        Debug.Assert(pId.IsValid);
        return pId.IsSPxRowId ? IsBasic(new SPxRowId(pId)) : IsBasic(new SPxColId(pId));
    }

    /// <summary>is the rid 'th vector basic ?</summary>
    public bool IsBasic(SPxRowId rid) => IsBasic(_basis.Desc.RowStatus(Number(rid)));

    /// <summary>is the cid 'th vector basic ?</summary>
    public bool IsBasic(SPxColId cid) => IsBasic(_basis.Desc.ColStatus(Number(cid)));

    /// <summary>is the i 'th row vector basic ?</summary>
    public bool IsRowBasic(int i) => IsBasic(_basis.Desc.RowStatus(i));

    /// <summary>is the i 'th column vector basic ?</summary>
    public bool IsColBasic(int i) => IsBasic(_basis.Desc.ColStatus(i));

    /// <summary>is the i 'th vector basic ?</summary>
    public bool IsBasic(int i) => IsBasic(_basis.Desc.Status(i));

    /// <summary>is the i 'th covector basic ?</summary>
    public bool IsCoBasic(int i) => IsBasic(_basis.Desc.CoStatus(i));

    /// <summary>feasibility vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public UpdateVector<R> FVec() => _theFvec;

    /// <summary>right-hand side vector for fVec</summary>
    public VectorBase<R> FRhs() => _theFrhs;

    /// <summary>upper bound for fVec.</summary>
    public VectorBase<R> UbBound() => _theUBbound;

    /// <summary>lower bound for fVec.</summary>
    public VectorBase<R> LbBound() => _theLBbound;

    /// <summary>Violations of fVec (C++ fTest()).</summary>
    public VectorBase<R> FTest()
    {
        Debug.Assert(Type == SimplexType.Leave);
        return _theCoTest;
    }

    /// <summary>copricing vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public UpdateVector<R> CoPvec() => _theCoPvec;

    /// <summary>Right-hand side vector for coPvec.</summary>
    public VectorBase<R> CoPrhs() => _theCoPrhs;

    public VectorBase<R> UcBound()
    {
        Debug.Assert(_theType == SimplexType.Leave);
        return _theCoUbound;
    }

    public VectorBase<R> LcBound()
    {
        Debug.Assert(_theType == SimplexType.Leave);
        return _theCoLbound;
    }

    /// <summary>violations of coPvec.</summary>
    public VectorBase<R> CoTest()
    {
        Debug.Assert(Type == SimplexType.Enter);
        return _theCoTest;
    }

    /// <summary>pricing vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public UpdateVector<R> PVec() => _thePvec;

    public VectorBase<R> UpBound()
    {
        Debug.Assert(_theType == SimplexType.Leave);
        return _theUbound;
    }

    public VectorBase<R> LpBound()
    {
        Debug.Assert(_theType == SimplexType.Leave);
        return _theLbound;
    }

    /// <summary>Violations of pVec.</summary>
    public VectorBase<R> Test()
    {
        Debug.Assert(Type == SimplexType.Enter);
        return _theTest;
    }

    // -------------------------------------------------------------------------------------------
    // Shifting
    // -------------------------------------------------------------------------------------------

    /// <summary>shift i 'th ubBound to to.</summary>
    public void ShiftUBbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Enter);
        // use maximum to not count tightened bounds in case of equality shifts
        _theShift += Spx.Max(to - _theUBbound[i], R.Zero);
        _theUBbound[i] = to;
    }

    /// <summary>shift i 'th lbBound to to.</summary>
    public void ShiftLBbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Enter);
        _theShift += Spx.Max(_theLBbound[i] - to, R.Zero);
        _theLBbound[i] = to;
    }

    /// <summary>shift i 'th upBound to to.</summary>
    public void ShiftUPbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Leave);
        _theShift += Spx.Max(to - _theUbound[i], R.Zero);
        _theUbound[i] = to;
    }

    /// <summary>shift i 'th lpBound to to.</summary>
    public void ShiftLPbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Leave);
        _theShift += Spx.Max(_theLbound[i] - to, R.Zero);
        _theLbound[i] = to;
    }

    /// <summary>shift i 'th ucBound to to.</summary>
    public void ShiftUCbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Leave);
        _theShift += Spx.Max(to - _theCoUbound[i], R.Zero);
        _theCoUbound[i] = to;
    }

    /// <summary>shift i 'th lcBound to to.</summary>
    public void ShiftLCbound(int i, R to)
    {
        Debug.Assert(_theType == SimplexType.Leave);
        _theShift += Spx.Max(_theCoLbound[i] - to, R.Zero);
        _theCoLbound[i] = to;
    }

    /// <summary>total current shift amount.</summary>
    public virtual R Shift() => _theShift;

    // -------------------------------------------------------------------------------------------
    // Solve setup
    // -------------------------------------------------------------------------------------------

    /// <summary>Setup vectors to be solved within Simplex loop.</summary>
    public void Setup4solve(SSVectorBase<R>? pY, SSVectorBase<R>? pRhs)
    {
        Debug.Assert(Type == SimplexType.Leave);
        _solveVector2 = pY;
        _solveVector2rhs = pRhs;
    }

    /// <summary>Setup vectors to be solved within Simplex loop.</summary>
    public void Setup4solve2(SSVectorBase<R>? pY2, SSVectorBase<R>? pRhs2)
    {
        Debug.Assert(Type == SimplexType.Leave);
        _solveVector3 = pY2;
        _solveVector3rhs = pRhs2;
    }

    /// <summary>Setup vectors to be cosolved within Simplex loop.</summary>
    public void Setup4coSolve(SSVectorBase<R>? pY, SSVectorBase<R>? pRhs)
    {
        Debug.Assert(Type == SimplexType.Enter);
        _coSolveVector2 = pY;
        _coSolveVector2rhs = pRhs;
    }

    /// <summary>Setup vectors to be cosolved within Simplex loop.</summary>
    public void Setup4coSolve2(SSVectorBase<R>? pZ, SSVectorBase<R>? pRhs)
    {
        Debug.Assert(Type == SimplexType.Enter);
        _coSolveVector3 = pZ;
        _coSolveVector3rhs = pRhs;
    }

    // -------------------------------------------------------------------------------------------
    // Initialization state
    // -------------------------------------------------------------------------------------------

    /// <summary>has the internal data been initialized?</summary>
    protected bool IsInitialized => _initialized;

    /// <summary>uninitialize data structures.</summary>
    protected virtual void UnInit() => _initialized = false;

    // -------------------------------------------------------------------------------------------
    // Termination criteria
    // -------------------------------------------------------------------------------------------

    /// <summary>set time limit.</summary>
    public void SetTerminationTime() => SetTerminationTime(Spx.Infinity);

    public virtual void SetTerminationTime(double pTime)
    {
        if (pTime < 0.0)
            pTime = 0.0;
        _maxTime = pTime;
    }

    /// <summary>return time limit.</summary>
    public virtual double TerminationTime() => _maxTime;

    /// <summary>set iteration limit.</summary>
    public virtual void SetTerminationIter(int pIteration = -1)
    {
        if (pIteration < 0)
            pIteration = -1;
        _maxIters = pIteration;
    }

    /// <summary>return iteration limit.</summary>
    public virtual int TerminationIter() => _maxIters;

    /// <summary>returns whether current time limit is reached; call to time() may be skipped unless forceCheck is true</summary>
    public bool IsTimeLimitReached(bool forceCheck = false)
    {
        // always update the number of calls, if limit is not infinite
        ++_nCallsToTimelim;

        // check if a time limit is actually set
        if (_maxTime >= Spx.Infinity)
            return false;

        // check if the expensive system call to update the time should be skipped again
        if (forceCheck || _nCallsToTimelim < NInitCalls || _nClckSkipsLeft <= 0)
        {
            double currtime = Time();

            if (currtime >= _maxTime)
                return true;

            // determine the number of times the clock can be skipped again.
            int nClckSkips = MaxNClckSkips;
            double avgtimeinterval = (currtime + CumulativeTime()) / (double)_nCallsToTimelim;

            // it would not be safe to skip the clock so many times since we are approaching the time limit
            if (SafetyFactor * (_maxTime - currtime) / (avgtimeinterval + 1e-6) < nClckSkips)
                nClckSkips = 0;

            _nClckSkipsLeft = nClckSkips;
        }
        else
            --_nClckSkipsLeft;

        return false;
    }

    /// <summary>set objective limit.</summary>
    public virtual void SetTerminationValue(R pValue) => _objLimit = pValue;

    /// <summary>set objective limit to infinity.</summary>
    public void SetTerminationValue() => _objLimit = Num<R>.Infinity;

    /// <summary>return objective limit.</summary>
    public virtual R TerminationValue() => _objLimit;

    /// <summary>get objective value of current solution.</summary>
    public virtual R ObjValue() => Value();

    // -------------------------------------------------------------------------------------------
    // Basis status conversion
    // -------------------------------------------------------------------------------------------

    /// <summary>converts basis status to VarStatus</summary>
    protected VarStatus BasisStatusToVarStatus(DescStatus stat)
    {
        switch (stat)
        {
            case DescStatus.POnLower:
                return VarStatus.OnLower;
            case DescStatus.POnUpper:
                return VarStatus.OnUpper;
            case DescStatus.PFixed:
                return VarStatus.Fixed;
            case DescStatus.PFree:
                return VarStatus.Zero;
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DOnBoth:
            case DescStatus.DUndefined:
            case DescStatus.DFree:
                return VarStatus.Basic;
            default:
                OStream.Cerr.Write("ESOLVE26 ERROR: unknown basis status (").Write((int)stat).Write(")").Endl();
                throw new SPxInternalCodeException("XSOLVE22 This should never happen.");
        }
    }

    /// <summary>converts VarStatus to basis status for rows</summary>
    protected DescStatus VarStatusToBasisStatusRow(int row, VarStatus stat)
    {
        switch (stat)
        {
            case VarStatus.Fixed:
                return DescStatus.PFixed;
            case VarStatus.OnLower:
                return DescStatus.POnLower;
            case VarStatus.OnUpper:
                return DescStatus.POnUpper;
            case VarStatus.Zero:
                return DescStatus.PFree;
            case VarStatus.Basic:
                return _basis.DualRowStatus(row);
            default:
                OStream.Cerr.Write("ESOLVE27 ERROR: unknown VarStatus (").Write((int)stat).Write(")").Endl();
                throw new SPxInternalCodeException("XSOLVE23 This should never happen.");
        }
    }

    /// <summary>converts VarStatus to basis status for columns</summary>
    protected DescStatus VarStatusToBasisStatusCol(int col, VarStatus stat)
    {
        switch (stat)
        {
            case VarStatus.Fixed:
                return DescStatus.PFixed;
            case VarStatus.OnLower:
                return DescStatus.POnLower;
            case VarStatus.OnUpper:
                return DescStatus.POnUpper;
            case VarStatus.Zero:
                return DescStatus.PFree;
            case VarStatus.Basic:
                return _basis.DualColStatus(col);
            default:
                OStream.Cerr.Write("ESOLVE28 ERROR: unknown VarStatus (").Write((int)stat).Write(")").Endl();
                throw new SPxInternalCodeException("XSOLVE24 This should never happen.");
        }
    }

    /// <summary>gets basis status for a single row</summary>
    public VarStatus GetBasisRowStatus(int row)
    {
        Debug.Assert(0 <= row && row < NRows);
        return BasisStatusToVarStatus(_basis.Desc.RowStatus(row));
    }

    /// <summary>gets basis status for a single column</summary>
    public VarStatus GetBasisColStatus(int col)
    {
        Debug.Assert(0 <= col && col < NCols);
        return BasisStatusToVarStatus(_basis.Desc.ColStatus(col));
    }

    /// <summary>get current basis, and return solver status.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SPxSolverStatus GetBasis(Span<VarStatus> rows, Span<VarStatus> cols, int rowsSize = -1, int colsSize = -1)
    {
        BasisDesc d = _basis.Desc;
        int i;

        Debug.Assert(rowsSize < 0 || rowsSize >= NRows);
        Debug.Assert(colsSize < 0 || colsSize >= NCols);

        if (!cols.IsEmpty)
            for (i = NCols - 1; i >= 0; --i)
                cols[i] = BasisStatusToVarStatus(d.ColStatus(i));

        if (!rows.IsEmpty)
            for (i = NRows - 1; i >= 0; --i)
                rows[i] = BasisStatusToVarStatus(d.RowStatus(i));

        return Status();
    }

    /// <summary>gets basis status</summary>
    public SPxBasisStatus GetBasisStatus() => _basis.Status;

    /// <summary>check a given basis for validity.</summary>
    public bool IsBasisValid(DataArray<VarStatus> pRows, DataArray<VarStatus> pCols)
    {
        int basisdim;

        if (pRows.Size != NRows || pCols.Size != NCols)
            return false;

        basisdim = 0;

        for (int row = NRows - 1; row >= 0; --row)
        {
            if (pRows[row] == VarStatus.Undefined)
                return false;
            // row is basic
            else if (pRows[row] == VarStatus.Basic)
                basisdim++;
            // row is nonbasic
            else
            {
                if ((pRows[row] == VarStatus.Fixed && Lhs(row) != Rhs(row))
                    || (pRows[row] == VarStatus.OnUpper && Rhs(row) >= Num<R>.Infinity)
                    || (pRows[row] == VarStatus.OnLower && Lhs(row) <= Num<R>.MinusInfinity))
                    return false;
            }
        }

        for (int col = NCols - 1; col >= 0; --col)
        {
            if (pCols[col] == VarStatus.Undefined)
                return false;
            // col is basic
            else if (pCols[col] == VarStatus.Basic)
                basisdim++;
            // col is nonbasic
            else
            {
                if ((pCols[col] == VarStatus.Fixed && Lower(col) != Upper(col))
                    || (pCols[col] == VarStatus.OnUpper && Upper(col) >= Num<R>.Infinity)
                    || (pCols[col] == VarStatus.OnLower && Lower(col) <= Num<R>.MinusInfinity))
                    return false;
            }
        }

        if (basisdim != Dim())
            return false;

        // basis valid
        return true;
    }

    /// <summary>set the lp solver's basis.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void SetBasis(ReadOnlySpan<VarStatus> pRows, ReadOnlySpan<VarStatus> pCols)
    {
        if (_basis.Status == SPxBasisStatus.NoProblem)
            _basis.Load(this, false);

        var ds = new BasisDesc(_basis.Desc);
        int i;

        for (i = 0; i < NRows; i++)
            ds.RowStatus(i) = VarStatusToBasisStatusRow(i, pRows[i]);

        for (i = 0; i < NCols; i++)
            ds.ColStatus(i) = VarStatusToBasisStatusCol(i, pCols[i]);

        LoadBasis(ds);
        ForceRecompNonbasicValue();
    }

    /// <summary>set the lp solver's basis status.</summary>
    public void SetBasisStatus(SPxBasisStatus stat)
    {
        if (_mStatus == SPxSolverStatus.Optimal)
            _mStatus = SPxSolverStatus.Unknown;

        _basis.SetStatus(stat);
    }

    /// <summary>setting the solver status external from the solve loop.</summary>
    public void SetSolverStatus(SPxSolverStatus stat) => _mStatus = stat;

    /// <summary>get level of dual degeneracy</summary>
    public R GetDegeneracyLevel(VectorBase<R> degenvec)
    {
        int numDegenerate = 0;
        R degeneracyLevel = R.Zero;
        R feastol = Num<R>.From(_tolerances!.FloatingPointFeastol);

        // iterating over all columns in the solver to calculate the degeneracy level
        if (Rep == Representation.Row)
        {
            for (int i = 0; i < NCols; ++i)
            {
                if (Spx.IsZero(degenvec[i], feastol))
                    numDegenerate++;
            }

            if (Type == SimplexType.Enter)
                degeneracyLevel = R.CreateTruncating(numDegenerate) / R.CreateTruncating(NCols);
            else
            {
                Debug.Assert(Type == SimplexType.Leave);
                R degenVars = numDegenerate > (NCols - NRows) ? R.CreateTruncating(numDegenerate - (NCols - NRows)) : R.Zero;
                degeneracyLevel = degenVars / R.CreateTruncating(NRows);
            }
        }
        else
        {
            Debug.Assert(Rep == Representation.Column);

            for (int i = 0; i < NCols; i++)
            {
                if (Type == SimplexType.Leave)
                {
                    if (Spx.IsZero(MaxObj()[i] - degenvec[i], feastol))
                        numDegenerate++;
                }
                else
                {
                    Debug.Assert(Type == SimplexType.Enter);
                    if (Spx.IsZero(degenvec[i], feastol))
                        numDegenerate++;
                }
            }

            if (Type == SimplexType.Leave)
            {
                R degenVars = NRows > numDegenerate ? R.CreateTruncating(NRows - numDegenerate) : R.Zero;
                degeneracyLevel = degenVars / R.CreateTruncating(NCols);
            }
            else
            {
                Debug.Assert(Type == SimplexType.Enter);
                R degenVars = numDegenerate > (NCols - NRows) ? R.CreateTruncating(numDegenerate - (NCols - NRows)) : R.Zero;
                degeneracyLevel = degenVars / R.CreateTruncating(NRows);
            }
        }

        return degeneracyLevel;
    }

    /// <summary>get number of dual norms</summary>
    public void GetNdualNorms(out int nnormsRow, out int nnormsCol)
    {
        nnormsRow = 0;
        nnormsCol = 0;

        if (WeightsAreSetup)
        {
            if (Type == SimplexType.Leave && Rep == Representation.Column)
            {
                nnormsRow = CoWeights.Dim;
                nnormsCol = 0;
                Debug.Assert(nnormsRow == Dim());
            }
            else if (Type == SimplexType.Enter && Rep == Representation.Row)
            {
                nnormsRow = Weights.Dim;
                nnormsCol = CoWeights.Dim;
                Debug.Assert(nnormsRow == CoDim());
                Debug.Assert(nnormsCol == Dim());
            }
        }
    }

    /// <summary>get dual norms</summary>
    public bool GetDualNorms(out int nnormsRow, out int nnormsCol, Span<R> norms)
    {
        nnormsRow = 0;
        nnormsCol = 0;

        if (!WeightsAreSetup)
            return false;

        if (Type == SimplexType.Leave && Rep == Representation.Column)
        {
            nnormsCol = 0;
            nnormsRow = CoWeights.Dim;
            Debug.Assert(nnormsRow == Dim());

            for (int i = 0; i < nnormsRow; ++i)
                norms[i] = CoWeights[i];
        }
        else if (Type == SimplexType.Enter && Rep == Representation.Row)
        {
            nnormsRow = Weights.Dim;
            nnormsCol = CoWeights.Dim;
            Debug.Assert(nnormsCol == Dim());
            Debug.Assert(nnormsRow == CoDim());

            for (int i = 0; i < nnormsRow; ++i)
                norms[i] = Weights[i];

            for (int i = 0; i < nnormsCol; ++i)
                norms[nnormsRow + i] = CoWeights[i];
        }
        else
            return false;

        return true;
    }

    /// <summary>set dual norms</summary>
    public bool SetDualNorms(int nnormsRow, int nnormsCol, ReadOnlySpan<R> norms)
    {
        WeightsAreSetup = false;

        if (Type == SimplexType.Leave && Rep == Representation.Column)
        {
            CoWeights.ReDim(Dim(), false);
            Debug.Assert(CoWeights.Dim >= nnormsRow);

            for (int i = 0; i < nnormsRow; ++i)
                CoWeights[i] = norms[i];

            WeightsAreSetup = true;
        }
        else if (Type == SimplexType.Enter && Rep == Representation.Row)
        {
            Weights.ReDim(CoDim(), false);
            CoWeights.ReDim(Dim(), false);
            Debug.Assert(Weights.Dim >= nnormsRow);
            Debug.Assert(CoWeights.Dim >= nnormsCol);

            for (int i = 0; i < nnormsRow; ++i)
                Weights[i] = norms[i];

            for (int i = 0; i < nnormsCol; ++i)
                CoWeights[i] = norms[nnormsRow + i];

            WeightsAreSetup = true;
        }
        else
            return false;

        return true;
    }

    /// <summary>pass integrality information about the variables to the solver</summary>
    public void SetIntegralityInformation(int ncols, ReadOnlySpan<int> intInfo)
    {
        Debug.Assert(ncols == NCols || (ncols == 0 && intInfo.IsEmpty));

        IntegerVariables.ReSize(ncols);

        for (int i = 0; i < ncols; ++i)
            IntegerVariables[i] = intInfo[i];
    }

    // -------------------------------------------------------------------------------------------
    // Statistics
    // -------------------------------------------------------------------------------------------

    /// <summary>reset cumulative time counter to zero.</summary>
    public void ResetCumulativeTime() => _theCumulativeTime = 0.0;

    /// <summary>get number of bound flips.</summary>
    public int BoundFlips() => _totalboundflips;

    /// <summary>get number of dual degenerate pivots</summary>
    public int DualDegeneratePivots() => Rep == Representation.Row ? _enterCycles : _leaveCycles;

    /// <summary>get number of primal degenerate pivots</summary>
    public int PrimalDegeneratePivots() => Rep == Representation.Row ? _leaveCycles : _enterCycles;

    /// <summary>get the sum of dual degeneracy</summary>
    public R SumDualDegeneracy() => _dualDegenSum;

    /// <summary>get the sum of primal degeneracy</summary>
    public R SumPrimalDegeneracy() => _primalDegenSum;

    /// <summary>get number of iterations of current solution.</summary>
    public int Iterations() => _basis.Iteration();

    /// <summary>return number of iterations done with primal algorithm</summary>
    public int PrimalIterations()
    {
        Debug.Assert(Iterations() == 0 || _primalCount <= Iterations());
        return Iterations() == 0 ? 0 : _primalCount;
    }

    /// <summary>return number of iterations done with dual algorithm</summary>
    public int DualIterations() => Iterations() - PrimalIterations();

    /// <summary>return number of iterations done with primal algorithm</summary>
    public int PolishIterations() => _polishCount;

    /// <summary>time spent in last call to method solve().</summary>
    public double Time() => _theTime.Time();

    /// <summary>the maximum runtime</summary>
    public double GetMaxTime() => _maxTime;

    /// <summary>cumulative time spent in all calls to method solve().</summary>
    public double CumulativeTime() => _theCumulativeTime;

    /// <summary>the maximum number of iterations</summary>
    public int GetMaxIters() => _maxIters;

    /// <summary>return const lp's rows if available.</summary>
    public LPRowSetBase<R> Rows() => LPRowSet;

    /// <summary>return const lp's cols if available.</summary>
    public LPColSetBase<R> Cols() => LPColSet;

    /// <summary>copy lower bound VectorBase&lt;R&gt; to p_low.</summary>
    public void GetLower(VectorBase<R> pLow) => pLow.Assign(Lower());

    /// <summary>copy upper bound VectorBase&lt;R&gt; to p_up.</summary>
    public void GetUpper(VectorBase<R> pUp) => pUp.Assign(Upper());

    /// <summary>copy lhs value VectorBase&lt;R&gt; to p_lhs.</summary>
    public void GetLhs(VectorBase<R> pLhs) => pLhs.Assign(Lhs());

    /// <summary>optimization sense.</summary>
    public SPxSense Sense() => SpxSense();

    /// <summary>returns statistical information in form of a string.</summary>
    public string Statistics()
    {
        var sb = new StringBuilder();
        var s = OStream.ForString(sb);
        s.Write(_basis.Statistics())
         .Write("Solution time      : ").SetW(10).Fixed().SetPrecision(2).Write(Time()).Write('\n')
         .Write("Iterations         : ").SetW(10).Write(Iterations()).Write('\n');
        return sb.ToString();
    }

    /// <summary>RowId of i 'th inequality.</summary>
    public SPxRowId RowId(int i) => RId(i);

    /// <summary>ColId of i 'th column.</summary>
    public SPxColId ColId(int i) => CId(i);

    /// <summary>check consistency.</summary>
    public new bool IsConsistent() => true;
}
