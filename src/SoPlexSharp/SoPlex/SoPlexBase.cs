// Port of soplex.h / soplex.hpp (SoPlex 9.0.0): main class, construction and LP access.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>
/// Preconfigured SoPlex LP-solver: a wrapper around the simplex solver that manages a floating-point LP and an
/// optional exact rational LP, parameters, presolving, scaling, and solution/basis access.
/// </summary>
public partial class SoPlexBase<R> where R : struct, INumber<R>
{
    /// <summary>default setting for LU refactorization interval</summary>
    private const int RefactorInterval = 200;

    /// <summary>maximum length of lines in settings file</summary>
    private const int SetMaxLineLen = 500;

    private enum RangeType
    {
        /// <summary>-infinity &lt; x &lt; infinity</summary>
        Free = 0,
        /// <summary>l &lt;= x &lt; infinity</summary>
        Lower = 1,
        /// <summary>-infinity &lt; x &lt;= u</summary>
        Upper = 2,
        /// <summary>l &lt;= x &lt;= u</summary>
        Boxed = 3,
        /// <summary>l = x = u</summary>
        Fixed = 4,
    }

    /// <summary>message handler</summary>
    public readonly SPxOut spxout = new();

    private SoPlexStatistics<R> _statistics;
    private readonly SoPlexSettings _currentSettings;
    private readonly Tolerances _tolerances;

    private Rational _rationalPosInfty;
    private Rational _rationalNegInfty;
    private Rational _rationalFeastol;
    private Rational _rationalOpttol;
    private Rational _rationalMaxscaleincr;

    internal readonly SPxSolverBase<R> _solver;
    private readonly SLUFactor<R> _slufactor;
    private readonly SPxMainSM<R> _simplifierMainSM;
    private readonly Presol<R> _simplifierPaPILO;
    private readonly SPxEquiliSC<R> _scalerUniequi;
    private readonly SPxEquiliSC<R> _scalerBiequi;
    private readonly SPxGeometSC<R> _scalerGeo1;
    private readonly SPxGeometSC<R> _scalerGeo8;
    private readonly SPxGeometSC<R> _scalerGeoequi;
    private readonly SPxLeastSqSC<R> _scalerLeastsq;
    private readonly SPxWeightST<R> _starterWeight;
    private readonly SPxSumST<R> _starterSum;
    private readonly SPxVectorST<R> _starterVector;
    private readonly SPxAutoPR<R> _pricerAuto;
    private readonly SPxDantzigPR<R> _pricerDantzig;
    private readonly SPxParMultPR<R> _pricerParMult;
    private readonly SPxDevexPR<R> _pricerDevex;
    private readonly SPxSteepPR<R> _pricerQuickSteep;
    private readonly SPxSteepExPR<R> _pricerSteep;
    private readonly SPxDefaultRT<R> _ratiotesterTextbook;
    private readonly SPxHarrisRT<R> _ratiotesterHarris;
    private readonly SPxFastRT<R> _ratiotesterFast;
    private readonly SPxBoundFlippingRT<R> _ratiotesterBoundFlipping;

    private SPxLPBase<R> _realLP;
    private SPxSimplifier<R>? _simplifier;
    private SPxScaler<R>? _scaler;
    private SPxStarter<R>? _starter;

    private bool _isRealLPLoaded;
    private bool _isRealLPScaled;
    private bool _applyPolishing;
    private readonly VectorBase<R> _manualLower = new();
    private readonly VectorBase<R> _manualUpper = new();
    private readonly VectorBase<R> _manualLhs = new();
    private readonly VectorBase<R> _manualRhs = new();
    private readonly VectorBase<R> _manualObj = new();
    private readonly SPxLPBase<R> _manualRealLP = new();

    private SPxLPBase<Rational>? _rationalLP;
    private readonly SLUFactorRational _rationalLUSolver = new();
    private readonly DataArray<int> _rationalLUSolverBind = new();

    private readonly LPColSetBase<Rational> _slackCols = new();
    private readonly VectorBase<Rational> _unboundedLower = new();
    private readonly VectorBase<Rational> _unboundedUpper = new();
    private readonly VectorBase<Rational> _unboundedLhs = new();
    private readonly VectorBase<Rational> _unboundedRhs = new();
    private readonly DSVectorBase<Rational> _tauColVector = new();
    private readonly VectorBase<Rational> _feasObj = new();
    private readonly VectorBase<Rational> _feasLhs = new();
    private readonly VectorBase<Rational> _feasRhs = new();
    private readonly VectorBase<Rational> _feasLower = new();
    private readonly VectorBase<Rational> _feasUpper = new();
    private readonly VectorBase<Rational> _modLower = new();
    private readonly VectorBase<Rational> _modUpper = new();
    private readonly VectorBase<Rational> _modLhs = new();
    private readonly VectorBase<Rational> _modRhs = new();
    private readonly VectorBase<Rational> _modObj = new();
    private readonly DSVectorBase<Rational> _primalDualDiff = new();
    private readonly DataArray<VarStatus> _storedBasisStatusRows = new();
    private readonly DataArray<VarStatus> _storedBasisStatusCols = new();
    private readonly List<UnitVectorBase<Rational>?> _unitMatrixRational = [];
    private bool _storedBasis;
    private int _beforeLiftRows;
    private int _beforeLiftCols;

    private readonly DataArray<RangeType> _colTypes = new();
    private readonly DataArray<RangeType> _rowTypes = new();

    private SPxSolverStatus _status;
    private int _lastSolveMode;

    private readonly DataArray<VarStatus> _basisStatusRows = new();
    private readonly DataArray<VarStatus> _basisStatusCols = new();

    private bool _hasOldBasis;
    private bool _hasOldFeasBasis;
    private bool _hasOldUnbdBasis;
    private readonly DataArray<VarStatus> _oldBasisStatusRows = new();
    private readonly DataArray<VarStatus> _oldBasisStatusCols = new();
    private readonly DataArray<VarStatus> _oldFeasBasisStatusRows = new();
    private readonly DataArray<VarStatus> _oldFeasBasisStatusCols = new();
    private readonly DataArray<VarStatus> _oldUnbdBasisStatusRows = new();
    private readonly DataArray<VarStatus> _oldUnbdBasisStatusCols = new();

    private readonly SolBase<R> _solReal = new();
    private readonly SolBase<Rational> _solRational = new();
    private readonly SolBase<Rational> _workSol = new();

    private bool _hasBasis;
    private bool _hasSolReal;
    private bool _hasSolRational;

    private int _optimizeCalls;
    private int _unscaleCalls;

    private readonly Rational _rationalPosone = new(1);
    private readonly Rational _rationalNegone = new(-1);
    private readonly Rational _rationalZero = new(0);

    /// <summary>default constructor</summary>
    public SoPlexBase()
    {
        _scalerUniequi = new SPxEquiliSC<R>(false);
        _scalerBiequi = new SPxEquiliSC<R>(true);
        _scalerGeo1 = new SPxGeometSC<R>(false, 1);
        _scalerGeo8 = new SPxGeometSC<R>(false, 8);
        _scalerGeoequi = new SPxGeometSC<R>(true);
        _scalerLeastsq = new SPxLeastSqSC<R>();
        _solver = new SPxSolverBase<R>();
        _slufactor = new SLUFactor<R>();
        _simplifierMainSM = new SPxMainSM<R>();
        _simplifierPaPILO = new Presol<R>();
        _starterWeight = new SPxWeightST<R>();
        _starterSum = new SPxSumST<R>();
        _starterVector = new SPxVectorST<R>();
        _pricerAuto = new SPxAutoPR<R>();
        _pricerDantzig = new SPxDantzigPR<R>();
        _pricerParMult = new SPxParMultPR<R>();
        _pricerDevex = new SPxDevexPR<R>();
        _pricerQuickSteep = new SPxSteepPR<R>();
        _pricerSteep = new SPxSteepExPR<R>();
        _ratiotesterTextbook = new SPxDefaultRT<R>();
        _ratiotesterHarris = new SPxHarrisRT<R>();
        _ratiotesterFast = new SPxFastRT<R>();
        _ratiotesterBoundFlipping = new SPxBoundFlippingRT<R>();

        _simplifier = null;
        _scaler = null;
        _starter = null;
        _rationalLP = null;
        _status = SPxSolverStatus.Unknown;
        _hasBasis = false;
        _hasSolReal = false;
        _hasSolRational = false;

        _tolerances = new Tolerances();
        _solver.SetTolerances(_tolerances);
        InitBoostedSolverTolerances();

        // set tolerances for scalers
        _scalerUniequi.SetTolerances(_tolerances);
        _scalerBiequi.SetTolerances(_tolerances);
        _scalerGeo1.SetTolerances(_tolerances);
        _scalerGeo8.SetTolerances(_tolerances);
        _scalerGeoequi.SetTolerances(_tolerances);
        _scalerLeastsq.SetTolerances(_tolerances);

        // set tolerances for ratio testers
        _ratiotesterBoundFlipping.SetTolerances(_tolerances);
        _ratiotesterFast.SetTolerances(_tolerances);
        _ratiotesterHarris.SetTolerances(_tolerances);
        _ratiotesterTextbook.SetTolerances(_tolerances);

        // set tolerances for slufactor
        _slufactor.SetTolerances(_tolerances);

        // transfer message handler
        _solver.SetOutstream(spxout);
        _scalerUniequi.SetOutstream(spxout);
        _scalerBiequi.SetOutstream(spxout);
        _scalerGeo1.SetOutstream(spxout);
        _scalerGeo8.SetOutstream(spxout);
        _scalerGeoequi.SetOutstream(spxout);
        _scalerLeastsq.SetOutstream(spxout);

        // give lu factorization to solver
        _solver.SetBasisSolver(_slufactor);

        // precision boosting: boosted solver, initial precision and state
        InitBoostedSolver();

        // the R LP is initially stored in the solver; the rational LP is constructed, when the parameter SYNCMODE
        // is initialized in setSettings() below
        _realLP = _solver;
        _isRealLPLoaded = true;
        _isRealLPScaled = false;
        _applyPolishing = false;
        _optimizeCalls = 0;
        _unscaleCalls = 0;

        _realLP.SetOutstream(spxout);

        // initialize statistics
        _statistics = new SoPlexStatistics<R>();

        // initialize parameter settings to default
        _currentSettings = new SoPlexSettings();
        SetSettings(_currentSettings, true);

        _lastSolveMode = GetIntParam(IntParam.SolveMode);

        _simplifierPaPILO.SetOutstream(spxout);

        _rationalPosInfty = new Rational(Num<R>.ToDouble(Num<R>.Infinity));
        _rationalNegInfty = -_rationalPosInfty;
        Debug.Assert(IsConsistent());
    }

    // ------------------------------------------------------------------------------------------------------------
    // Access to the real LP
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>returns number of rows</summary>
    public int NumRows => _realLP.NRows;

    /// <summary>returns number of columns</summary>
    public int NumCols => _realLP.NCols;

    /// <summary>returns number of nonzeros</summary>
    public int NumNonzeros => _realLP.NNzos();

    /// <summary>returns number of rows (for SCIP compatibility)</summary>
    public int NumRowsReal() => NumRows;

    /// <summary>returns number of columns (for SCIP compatibility)</summary>
    public int NumColsReal() => NumCols;

    /// <summary>returns smallest non-zero element in absolute value</summary>
    public R MinAbsNonzeroReal() => _realLP.MinAbsNzo();

    /// <summary>returns biggest non-zero element in absolute value</summary>
    public R MaxAbsNonzeroReal() => _realLP.MaxAbsNzo();

    /// <summary>returns (unscaled) coefficient</summary>
    public R CoefReal(int row, int col)
    {
        if (_realLP.IsScaled)
        {
            Debug.Assert(_scaler != null);
            return _scaler!.GetCoefUnscaled(_realLP, row, col);
        }
        else
            return ColVectorRealInternal(col)[row];
    }

    /// <summary>returns vector of row i, ignoring scaling</summary>
    public SVectorBase<R> RowVectorRealInternal(int i) => _realLP.RowVector(i);

    /// <summary>gets vector of row i</summary>
    public void GetRowVectorReal(int i, DSVectorBase<R> row)
    {
        if (_realLP.IsScaled)
        {
            Debug.Assert(_scaler != null);
            row.SetMax(_realLP.RowVector(i).Size);
            _scaler!.GetRowUnscaled(_realLP, i, row);
        }
        else
            row.Assign(_realLP.RowVector(i));
    }

    /// <summary>returns right-hand side vector, ignoring scaling</summary>
    public VectorBase<R> RhsRealInternal() => _realLP.Rhs();

    /// <summary>gets right-hand side vector</summary>
    public void GetRhsReal(VectorBase<R> rhs) => _realLP.GetRhsUnscaled(rhs);

    /// <summary>returns right-hand side of row i</summary>
    public R RhsReal(int i) => _realLP.RhsUnscaled(i);

    /// <summary>returns left-hand side vector, ignoring scaling</summary>
    public VectorBase<R> LhsRealInternal() => _realLP.Lhs();

    /// <summary>gets left-hand side vector</summary>
    public void GetLhsReal(VectorBase<R> lhs) => _realLP.GetLhsUnscaled(lhs);

    /// <summary>returns left-hand side of row i</summary>
    public R LhsReal(int i) => _realLP.LhsUnscaled(i);

    /// <summary>returns inequality type of row i</summary>
    public LPRowType RowTypeReal(int i) => _realLP.RowType(i);

    /// <summary>returns vector of col i, ignoring scaling</summary>
    public SVectorBase<R> ColVectorRealInternal(int i) => _realLP.ColVector(i);

    /// <summary>gets vector of col i</summary>
    public void GetColVectorReal(int i, DSVectorBase<R> col) => _realLP.GetColVectorUnscaled(i, col);

    /// <summary>returns upper bound vector</summary>
    public VectorBase<R> UpperRealInternal() => _realLP.Upper();

    /// <summary>returns upper bound of column i</summary>
    public R UpperReal(int i) => _realLP.UpperUnscaled(i);

    /// <summary>gets upper bound vector</summary>
    public void GetUpperReal(VectorBase<R> upper) => _realLP.GetUpperUnscaled(upper);

    /// <summary>returns lower bound vector</summary>
    public VectorBase<R> LowerRealInternal() => _realLP.Lower();

    /// <summary>returns lower bound of column i</summary>
    public R LowerReal(int i) => _realLP.LowerUnscaled(i);

    /// <summary>gets lower bound vector</summary>
    public void GetLowerReal(VectorBase<R> lower) => _realLP.GetLowerUnscaled(lower);

    /// <summary>gets objective function vector</summary>
    public void GetObjReal(VectorBase<R> obj) => _realLP.GetObjUnscaled(obj);

    /// <summary>returns objective value of column i</summary>
    public R ObjReal(int i) => _realLP.ObjUnscaled(i);

    /// <summary>returns objective function vector after transformation to a maximization problem</summary>
    public VectorBase<R> MaxObjRealInternal() => _realLP.MaxObj();

    /// <summary>returns objective value of column i after transformation to a maximization problem</summary>
    public R MaxObjReal(int i) => _realLP.MaxObjUnscaled(i);

    /// <summary>gets number of available dual norms</summary>
    public void GetNdualNorms(out int nnormsRow, out int nnormsCol) => _solver.GetNdualNorms(out nnormsRow, out nnormsCol);

    /// <summary>gets steepest edge norms and returns false if they are not available</summary>
    public bool GetDualNorms(out int nnormsRow, out int nnormsCol, Span<R> norms)
        => _solver.GetDualNorms(out nnormsRow, out nnormsCol, norms);

    /// <summary>sets steepest edge norms and returns false if that's not possible</summary>
    public bool SetDualNorms(int nnormsRow, int nnormsCol, ReadOnlySpan<R> norms)
        => _solver.SetDualNorms(nnormsRow, nnormsCol, norms);

    /// <summary>pass integrality information about the variables to the solver</summary>
    public void SetIntegralityInformation(int ncols, ReadOnlySpan<int> intInfo)
    {
        Debug.Assert(ncols == _solver.NCols || (ncols == 0 && intInfo.IsEmpty));
        _solver.SetIntegralityInformation(ncols, intInfo);
    }

    // ------------------------------------------------------------------------------------------------------------
    // Access to the rational LP
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>returns number of rows</summary>
    public int NumRowsRational() => _rationalLP!.NRows;

    /// <summary>returns number of columns</summary>
    public int NumColsRational() => _rationalLP!.NCols;

    /// <summary>returns number of nonzeros</summary>
    public int NumNonzerosRational() => _rationalLP!.NNzos();

    /// <summary>returns smallest non-zero element in absolute value</summary>
    public Rational MinAbsNonzeroRational() => _rationalLP!.MinAbsNzo();

    /// <summary>returns biggest non-zero element in absolute value</summary>
    public Rational MaxAbsNonzeroRational() => _rationalLP!.MaxAbsNzo();

    /// <summary>gets row i</summary>
    public void GetRowRational(int i, LPRowBase<Rational> lprow) => _rationalLP!.GetRow(i, lprow);

    /// <summary>gets rows start, ..., end.</summary>
    public void GetRowsRational(int start, int end, LPRowSetBase<Rational> lprowset) => _rationalLP!.GetRows(start, end, lprowset);

    /// <summary>returns vector of row i</summary>
    public SVectorBase<Rational> RowVectorRational(int i) => _rationalLP!.RowVector(i);

    /// <summary>returns right-hand side vector</summary>
    public VectorBase<Rational> RhsRational() => _rationalLP!.Rhs();

    /// <summary>returns right-hand side of row i</summary>
    public Rational RhsRational(int i) => _rationalLP!.Rhs(i);

    /// <summary>returns left-hand side vector</summary>
    public VectorBase<Rational> LhsRational() => _rationalLP!.Lhs();

    /// <summary>returns left-hand side of row i</summary>
    public Rational LhsRational(int i) => _rationalLP!.Lhs(i);

    /// <summary>returns inequality type of row i</summary>
    public LPRowType RowTypeRational(int i) => _rationalLP!.RowType(i);

    /// <summary>gets column i</summary>
    public void GetColRational(int i, LPColBase<Rational> lpcol) => _rationalLP!.GetCol(i, lpcol);

    /// <summary>gets columns start, ..., end</summary>
    public void GetColsRational(int start, int end, LPColSetBase<Rational> lpcolset) => _rationalLP!.GetCols(start, end, lpcolset);

    /// <summary>returns vector of column i</summary>
    public SVectorBase<Rational> ColVectorRational(int i) => _rationalLP!.ColVector(i);

    /// <summary>returns upper bound vector</summary>
    public VectorBase<Rational> UpperRational() => _rationalLP!.Upper();

    /// <summary>returns upper bound of column i</summary>
    public Rational UpperRational(int i) => _rationalLP!.Upper(i);

    /// <summary>returns lower bound vector</summary>
    public VectorBase<Rational> LowerRational() => _rationalLP!.Lower();

    /// <summary>returns lower bound of column i</summary>
    public Rational LowerRational(int i) => _rationalLP!.Lower(i);

    /// <summary>gets objective function vector</summary>
    public void GetObjRational(VectorBase<Rational> obj) => _rationalLP!.GetObj(obj);

    /// <summary>gets objective value of column i</summary>
    public void GetObjRational(int i, out Rational obj)
    {
        obj = MaxObjRational(i);

        if (GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize)
            obj *= -1;
    }

    /// <summary>returns objective value of column i</summary>
    public Rational ObjRational(int i) => _rationalLP!.Obj(i);

    /// <summary>returns objective function vector after transformation to a maximization problem</summary>
    public VectorBase<Rational> MaxObjRational() => _rationalLP!.MaxObj();

    /// <summary>returns objective value of column i after transformation to a maximization problem</summary>
    public Rational MaxObjRational(int i) => _rationalLP!.MaxObj(i);

    /// <summary>returns the tolerances</summary>
    public Tolerances Tolerances => _tolerances;

    /// <summary>returns current parameter settings</summary>
    public SoPlexSettings Settings => _currentSettings;
}

/// <summary>SoPlex with double precision floating-point arithmetic (C++ typedef SoPlexBase&lt;Real&gt; SoPlex).</summary>
public sealed class SoPlex : SoPlexBase<double>
{
}
