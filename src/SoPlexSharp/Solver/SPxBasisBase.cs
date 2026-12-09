// Port of spxbasis.h, spxbasis.hpp and spxchangebasis.hpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// Simplex basis: the basis descriptor, the basis matrix and its factorization. In C++ SPxSolverBase inherits from
/// this class; in C# the solver owns an instance (see <see cref="SPxSolverBase{R}.Basis"/>).
/// </summary>
public class SPxBasisBase<R> where R : struct, INumber<R>
{
    /// <summary>the LP</summary>
    internal SPxSolverBase<R>? _theLP;
    /// <summary>SPxIds of basic vectors.</summary>
    internal readonly DataArray<SPxId> _theBaseId;
    /// <summary>pointers to the vectors of the basis matrix.</summary>
    internal readonly DataArray<SVectorBase<R>?> _matrix;
    /// <summary>true iff the pointers in matrix are set up correctly.</summary>
    internal bool _matrixIsSetup;
    /// <summary>LU factorized basis matrix.</summary>
    internal ISLinSolver<R>? _factor;
    /// <summary>true iff factor = matrix^-1.</summary>
    internal bool _factorized;
    /// <summary>number of updates before refactorization.</summary>
    internal int _maxUpdates;
    /// <summary>allowed increase in relative fill before refactorization</summary>
    internal R _nonzeroFactor;
    /// <summary>allowed increase of relative fill in factorization</summary>
    internal R _fillFactor;
    /// <summary>allowed total increase in memory consumption before refactorization</summary>
    internal R _memFactor;
    /// <summary>number of calls to change() since last manipulation</summary>
    internal int _iterCount;
    /// <summary>update count before last degeneracy check</summary>
    internal int _lastIterCount;
    /// <summary>iteration count at last degeneracy check</summary>
    internal int _iterDegenCheck;
    /// <summary>number of calls to change() since last factorize()</summary>
    internal int _updateCount;
    /// <summary>number of updates</summary>
    internal int _totalUpdateCount;
    /// <summary>number of nonzeros in basis matrix</summary>
    internal int _nzCount;
    /// <summary>memory needed after last fresh factorization</summary>
    internal int _lastMem;
    /// <summary>fill ratio that occurred during last factorization</summary>
    internal R _lastFill;
    /// <summary>number of nonzeros in basis matrix after last fresh factorization</summary>
    internal int _lastNzCount;
    /// <summary>time spent in updates</summary>
    internal Timer _theTime;
    /// <summary>type of timer (user or wallclock)</summary>
    internal Timer.TimerType _timerType;
    /// <summary>lastEntered(): variable entered the base last</summary>
    internal SPxId _lastin;
    /// <summary>lastLeft(): variable left the base last</summary>
    internal SPxId _lastout;
    /// <summary>lastIndex(): basis index where last update was done</summary>
    internal int _lastidx;
    /// <summary>minimum stability</summary>
    internal R _minStab;

    private SPxBasisStatus _thestatus;
    private readonly BasisDesc _thedesc;
    private SPxOut? _spxout;

    public SPxBasisBase(Timer.TimerType ttype = Timer.TimerType.UserTime)
    {
        _theLP = null;
        _theBaseId = new DataArray<SPxId>();
        _matrix = new DataArray<SVectorBase<R>?>();
        _matrixIsSetup = false;
        _factor = null;
        _factorized = false;
        _maxUpdates = 200;
        _nonzeroFactor = Num<R>.From(10.0);
        _fillFactor = Num<R>.From(5.0);
        _memFactor = Num<R>.From(1.5);
        _iterCount = 0;
        _lastIterCount = 0;
        _iterDegenCheck = 0;
        _updateCount = 0;
        _totalUpdateCount = 0;
        _nzCount = 1;
        _lastMem = 0;
        _lastFill = R.Zero;
        _lastNzCount = 0;
        _timerType = ttype;
        _lastin = new SPxId();
        _lastout = new SPxId();
        _lastidx = 0;
        _minStab = R.Zero;
        _thestatus = SPxBasisStatus.NoProblem;
        _thedesc = new BasisDesc();
        _theTime = TimerFactory.CreateTimer(_timerType);
    }

    /// <summary>assignment operator (the factorization is cloned).</summary>
    public SPxBasisBase<R> Assign(SPxBasisBase<R> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            _theLP = rhs._theLP;
            _theBaseId.Assign(rhs._theBaseId);
            _matrix.Assign(rhs._matrix);
            _matrixIsSetup = rhs._matrixIsSetup;
            _factor = rhs._factor!.Clone();
            _factorized = rhs._factorized;
            _maxUpdates = rhs._maxUpdates;
            _nonzeroFactor = rhs._nonzeroFactor;
            _fillFactor = rhs._fillFactor;
            _memFactor = rhs._memFactor;
            _iterCount = rhs._iterCount;
            _nzCount = rhs._nzCount;
            _lastFill = rhs._lastFill;
            _lastNzCount = rhs._lastNzCount;
            _lastin = rhs._lastin;
            _lastout = rhs._lastout;
            _lastidx = rhs._lastidx;
            _minStab = rhs._minStab;
            _thestatus = rhs._thestatus;
            _thedesc.Assign(rhs._thedesc);
        }
        return this;
    }

    // -------------------------------------------------------------------------------------------
    // Status and descriptor
    // -------------------------------------------------------------------------------------------

    /// <summary>returns current SPxStatus.</summary>
    public SPxBasisStatus Status => _thestatus;

    /// <summary>sets basis SPxStatus to <paramref name="stat"/>.</summary>
    public void SetStatus(SPxBasisStatus stat)
    {
        if (_thestatus != stat)
        {
            _thestatus = stat;

            if (stat == SPxBasisStatus.NoProblem)
                Invalidate();
        }
    }

    /// <summary>change maximum number of iterations until a refactorization is performed</summary>
    public void SetMaxUpdates(int maxUp)
    {
        Debug.Assert(maxUp >= 0);
        _maxUpdates = maxUp;
    }

    /// <summary>returns maximum number of updates before a refactorization is performed</summary>
    public int GetMaxUpdates() => _maxUpdates;

    /// <summary>returns current basis Descriptor.</summary>
    public BasisDesc Desc => _thedesc;

    /// <summary>dual status for the column variable with ID <paramref name="id"/>.</summary>
    public DescStatus DualStatus(SPxColId id) => DualColStatus(((SPxLPBase<R>)_theLP!).Number(id));

    /// <summary>dual status for the row variable with ID <paramref name="id"/>.</summary>
    public DescStatus DualStatus(SPxRowId id) => DualRowStatus(((SPxLPBase<R>)_theLP!).Number(id));

    /// <summary>dual status for the variable with ID <paramref name="id"/>.</summary>
    public DescStatus DualStatus(SPxId id) => id.IsSPxRowId ? DualStatus(new SPxRowId(id)) : DualStatus(new SPxColId(id));

    /// <summary>dual Status for the i'th row variable.</summary>
    public DescStatus DualRowStatus(int i)
    {
        SPxSolverBase<R> lp = _theLP!;

        if (lp.Rhs(i) < Num<R>.Infinity)
        {
            if (lp.Lhs(i) > Num<R>.MinusInfinity)
            {
                if (lp.Lhs(i) == lp.Rhs(i))
                    return DescStatus.DFree;
                else
                    return DescStatus.DOnBoth;
            }
            else
                return DescStatus.DOnLower;
        }
        else if (lp.Lhs(i) > Num<R>.MinusInfinity)
            return DescStatus.DOnUpper;
        else
            return DescStatus.DUndefined;
    }

    /// <summary>dual Status for the i'th column variable.</summary>
    public DescStatus DualColStatus(int i)
    {
        SPxLPBase<R> lp = _theLP!;

        if (lp.Upper(i) < Num<R>.Infinity)
        {
            if (lp.Lower(i) > Num<R>.MinusInfinity)
            {
                if (lp.Lower(i) == lp.Upper(i))
                    return DescStatus.DFree;
                else
                    return DescStatus.DOnBoth;
            }
            else
                return DescStatus.DOnLower;
        }
        else if (lp.Lower(i) > Num<R>.MinusInfinity)
            return DescStatus.DOnUpper;
        else
            return DescStatus.DUndefined;
    }

    /// <summary>returns the Id of the i'th basic vector.</summary>
    public ref SPxId BaseId(int i) => ref _theBaseId[i];

    /// <summary>returns the i'th basic vector.</summary>
    public SVectorBase<R> BaseVec(int i)
    {
        Debug.Assert(_matrixIsSetup);
        return _matrix[i]!;
    }

    /// <summary>returns SPxId of last vector included to the basis.</summary>
    public SPxId LastEntered() => _lastin;

    /// <summary>returns SPxId of last vector that left the basis.</summary>
    public SPxId LastLeft() => _lastout;

    /// <summary>returns index in basis where last update was done.</summary>
    public int LastIndex() => _lastidx;

    /// <summary>returns number of basis changes since last refactorization.</summary>
    public int LastUpdate() => _updateCount;

    /// <summary>returns number of basis changes since last load().</summary>
    public int Iteration() => _iterCount;

    /// <summary>returns the number of iterations prior to the last break in execution</summary>
    public int PrevIteration() => _lastIterCount;

    /// <summary>returns the number of iterations since the last degeneracy check</summary>
    public int LastDegenCheck() => _iterDegenCheck;

    /// <summary>returns loaded solver.</summary>
    public SPxSolverBase<R>? Solver() => _theLP;

    // -------------------------------------------------------------------------------------------
    // Linear algebra
    // -------------------------------------------------------------------------------------------

    /// <summary>Basis-vector product: x = B * x.</summary>
    public VectorBase<R> MultBaseWith(VectorBase<R> x)
    {
        Debug.Assert(_thestatus > SPxBasisStatus.Singular);
        Debug.Assert(_theLP!.Dim() == x.Dim);

        var tmp = new VectorBase<R>(x);

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        Debug.Assert(_matrixIsSetup);

        x.Clear();

        for (int i = x.Dim - 1; i >= 0; --i)
        {
            if (tmp[i] != R.Zero)
                x.MultAdd(tmp[i], _matrix[i]!);
        }

        return x;
    }

    /// <summary>Basis-vector product: result = B * x.</summary>
    public void MultBaseWith(SSVectorBase<R> x, SSVectorBase<R> result)
    {
        Debug.Assert(_thestatus > SPxBasisStatus.Singular);
        Debug.Assert(_theLP!.Dim() == x.Dim);
        Debug.Assert(x.Dim == result.Dim);

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        Debug.Assert(_matrixIsSetup);

        result.Clear();

        if (x.IsSetup())
        {
            for (int i = 0; i < x.Size; ++i)
            {
                int idx = x.Index(i);
                result.MultAddSV(x[idx], _matrix[idx]!);
            }
        }
        else
        {
            for (int i = 0; i < x.Dim; ++i)
                result.MultAddSV(x[i], _matrix[i]!);
        }
    }

    /// <summary>Vector-basis product: x = x^T * B.</summary>
    public VectorBase<R> MultWithBase(VectorBase<R> x)
    {
        Debug.Assert(_thestatus > SPxBasisStatus.Singular);
        Debug.Assert(_theLP!.Dim() == x.Dim);

        var tmp = new VectorBase<R>(x);

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        Debug.Assert(_matrixIsSetup);

        for (int i = x.Dim - 1; i >= 0; --i)
            x[i] = _matrix[i]! * tmp;

        return x;
    }

    /// <summary>Vector-basis product: result = x^T * B.</summary>
    public void MultWithBase(SSVectorBase<R> x, SSVectorBase<R> result)
    {
        Debug.Assert(_thestatus > SPxBasisStatus.Singular);
        Debug.Assert(_theLP!.Dim() == x.Dim);
        Debug.Assert(x.Dim == result.Dim);

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        result.Clear();

        Debug.Assert(_matrixIsSetup);

        for (int i = 0; i < x.Dim; ++i)
            result.Add(i, _matrix[i]! * (VectorBase<R>)x);
    }

    /// <summary>Estimate the condition number of the basis matrix using the power method.</summary>
    public R Condition(int maxiters = 10, double tolerance = 1e-6)
    {
        int dimension = _matrix.Size;
        int miniters = 3;
        int i;
        int c;
        R norm;
        R norminv;
        R norm1;
        R norm2;
        R tol = Num<R>.From(tolerance);

        // catch corner case of empty matrix
        if (dimension <= 0)
            return R.One;

        var x = new SSVectorBase<R>(dimension, _theLP!.Tolerances);
        var y = new SSVectorBase<R>(dimension, _theLP.Tolerances);

        // check whether a regular basis matrix is available
        if (_thestatus < SPxBasisStatus.Regular)
            return R.Zero;

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        if (!_factorized)
            Factorize();

        // initialize vectors
        norm1 = R.One / R.CreateTruncating(dimension);

        for (i = 0; i < dimension; i++)
            x.Add(i, norm1);

        y.Assign(x);

        // compute norm of B
        for (c = 0; c < maxiters; ++c)
        {
            norm2 = norm1;

            // y = B*x
            MultBaseWith(x, y);
            norm1 = y.Length();

            // stop if converged
            if (c >= miniters && R.Abs(norm1 - norm2) < tol * norm1)
                break;

            // x = B^T*y and normalize
            MultWithBase(y, x);
            norm2 = R.One / x.Length();
            x.MulAssign(norm2);
        }

        norm = norm1;

        // reinitialize vectors
        x.Clear();
        y.Clear();
        norm1 = R.One / R.CreateTruncating(dimension);

        for (i = 0; i < dimension; i++)
            x.Add(i, norm1);

        y.Assign(x);

        // compute norm of B^-1
        for (c = 0; c < maxiters; ++c)
        {
            norm2 = norm1;

            // x = B^-1*y
            _factor!.SolveRight(x, y);
            x.Setup();
            norm1 = x.Length();

            // stop if converged
            if (c >= miniters && R.Abs(norm1 - norm2) < tol * norm1)
                break;

            // y = B^-T*x and normalize
            _factor.SolveLeft(y, x);
            y.Setup();
            norm2 = R.One / y.Length();
            y.MulAssign(norm2);
        }

        norminv = norm1;

        return norm * norminv;
    }

    /// <summary>returns the estimated condition number</summary>
    public R GetEstimatedCondition() => Condition(20, 1e-6);

    /// <summary>returns the exact condition number</summary>
    public R GetExactCondition() => Condition(1000, 1e-9);

    /// <summary>Returns a quality metric of the basis matrix.</summary>
    public R GetMatrixMetric(int type = 0)
    {
        R metric = Num<R>.Infinity;

        if (_factorized)
            metric = _factor!.MatrixMetric(type);

        return metric;
    }

    /// <summary>returns the stability of the basis matrix.</summary>
    public R Stability() => _factor!.Stability();

    /// <summary>solves linear system with basis matrix: B x = rhs.</summary>
    public void Solve(VectorBase<R> x, VectorBase<R> rhs)
    {
        if (rhs.Dim == 0)
        {
            x.Clear();
            return;
        }

        if (!_factorized)
            FactorizeBase();

        _factor!.SolveRight(x, rhs);
    }

    /// <summary>solves linear system with basis matrix: B x = rhs.</summary>
    public void Solve(SSVectorBase<R> x, SVectorBase<R> rhs)
    {
        if (rhs.Size == 0)
        {
            x.Clear();
            return;
        }

        if (!_factorized)
            FactorizeBase();

        _factor!.SolveRight(x, rhs);
    }

    /// <summary>solves linear system with basis matrix and prepares for an update.</summary>
    public void Solve4update(SSVectorBase<R> x, SVectorBase<R> rhs)
    {
        if (rhs.Size == 0)
        {
            x.Clear();
            return;
        }

        if (!_factorized)
            FactorizeBase();

        _factor!.SolveRight4update(x, rhs);
    }

    /// <summary>solves two systems in one call.</summary>
    public void Solve4update(SSVectorBase<R> x, VectorBase<R> y, SVectorBase<R> rhsx, SSVectorBase<R> rhsy)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.Solve2right4update(x, y, rhsx, rhsy);
    }

    /// <summary>solves two systems in one call using only sparse data structures.</summary>
    public void Solve4update(SSVectorBase<R> x, SSVectorBase<R> y, SVectorBase<R> rhsx, SSVectorBase<R> rhsy)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.Solve2right4update(x, y, rhsx, rhsy);
    }

    /// <summary>solves three systems in one call.</summary>
    public void Solve4update(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> y2, SVectorBase<R> rhsx,
        SSVectorBase<R> rhsy, SSVectorBase<R> rhsy2)
    {
        if (!_factorized)
            FactorizeBase();

        Debug.Assert(rhsy.IsSetup());
        Debug.Assert(rhsy2.IsSetup());
        _factor!.Solve3right4update(x, y, y2, rhsx, rhsy, rhsy2);
    }

    /// <summary>solves three systems in one call using only sparse data structures.</summary>
    public void Solve4update(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> y2, SVectorBase<R> rhsx,
        SSVectorBase<R> rhsy, SSVectorBase<R> rhsy2)
    {
        if (!_factorized)
            FactorizeBase();

        Debug.Assert(rhsy.IsSetup());
        Debug.Assert(rhsy2.IsSetup());
        _factor!.Solve3right4update(x, y, y2, rhsx, rhsy, rhsy2);
    }

    /// <summary>Cosolves linear system with basis matrix: x^T B = rhs^T.</summary>
    public void CoSolve(VectorBase<R> x, VectorBase<R> rhs)
    {
        if (rhs.Dim == 0)
        {
            x.Clear();
            return;
        }

        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, rhs);
    }

    /// <summary>Sparse version of coSolving one system.</summary>
    public void CoSolve(SSVectorBase<R> x, SVectorBase<R> rhs)
    {
        if (rhs.Size == 0)
        {
            x.Clear();
            return;
        }

        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, rhs);
    }

    /// <summary>solves two systems in one call.</summary>
    public void CoSolve(SSVectorBase<R> x, VectorBase<R> y, SVectorBase<R> rhsx, SSVectorBase<R> rhsy)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, y, rhsx, rhsy);
    }

    /// <summary>Sparse version of solving two systems in one call.</summary>
    public void CoSolve(SSVectorBase<R> x, SSVectorBase<R> y, SVectorBase<R> rhsx, SSVectorBase<R> rhsy)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, y, rhsx, rhsy);
    }

    /// <summary>solves three systems in one call.</summary>
    public void CoSolve(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> z, SVectorBase<R> rhsx,
        SSVectorBase<R> rhsy, SSVectorBase<R> rhsz)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, y, z, rhsx, rhsy, rhsz);
    }

    /// <summary>Sparse version of solving three systems in one call.</summary>
    public void CoSolve(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> z, SVectorBase<R> rhsx,
        SSVectorBase<R> rhsy, SSVectorBase<R> rhsz)
    {
        if (!_factorized)
            FactorizeBase();

        _factor!.SolveLeft(x, y, z, rhsx, rhsy, rhsz);
    }

    // -------------------------------------------------------------------------------------------
    // Modification notification (spxchangebasis.hpp)
    // -------------------------------------------------------------------------------------------

    /// <summary>Resets the dimensions of the basis matrix to the LP.</summary>
    internal void ReDim()
    {
        Debug.Assert(_theLP != null);

        _thedesc.ReSize(_theLP!.NRows, _theLP.NCols);

        if (_theLP.Dim() != _matrix.Size)
        {
            _spxout?.Msg(SPxOut.Verbosity.Info3, "ICHBAS02 basis redimensioning invalidates factorization\n");

            _matrix.ReSize(_theLP.Dim());
            _theBaseId.ReSize(_theLP.Dim());
            _matrixIsSetup = false;
            _factorized = false;
        }

        Debug.Assert(_matrix.Size >= _theLP.Dim());
        Debug.Assert(_theBaseId.Size >= _theLP.Dim());
    }

    /// <summary>inform SPxBasisBase, that n new rows had been added.</summary>
    public void AddedRows(int n)
    {
        Debug.Assert(_theLP != null);

        if (n > 0)
        {
            ReDim();

            if (_theLP!.Rep == Representation.Column)
            {
                // after adding rows in column representation, reDim() should set these bools to false.
                Debug.Assert(!_matrixIsSetup && !_factorized);

                for (int i = _theLP.NRows - n; i < _theLP.NRows; ++i)
                {
                    _thedesc.RowStatus(i) = DualRowStatus(i);
                    BaseId(i) = _theLP.RId(i);
                }
            }
            else
            {
                Debug.Assert(_theLP.Rep == Representation.Row);

                for (int i = _theLP.NRows - n; i < _theLP.NRows; ++i)
                    _thedesc.RowStatus(i) = DualRowStatus(i);
            }

            // If matrix was set up, load new basis vectors to the matrix.
            if (Status > SPxBasisStatus.NoProblem && _matrixIsSetup)
                LoadMatrixVecs();

            // update basis status
            switch (Status)
            {
                case SPxBasisStatus.Primal:
                case SPxBasisStatus.Unbounded:
                    SetStatus(SPxBasisStatus.Regular);
                    break;
                case SPxBasisStatus.Optimal:
                case SPxBasisStatus.Infeasible:
                    SetStatus(SPxBasisStatus.Dual);
                    break;
                case SPxBasisStatus.NoProblem:
                case SPxBasisStatus.Singular:
                case SPxBasisStatus.Regular:
                case SPxBasisStatus.Dual:
                    break;
                default:
                    OStream.Cerr.Write("ECHBAS04 Unknown basis status!").Endl();
                    throw new SPxInternalCodeException("XCHBAS01 This should never happen.");
            }
        }
    }

    /// <summary>inform SPxBasisBase that row i had been removed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void RemovedRow(int i)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);

        if (_theLP!.Rep == Representation.Row)
        {
            if (_theLP.IsBasic(_thedesc.RowStatus(i)))
            {
                SetStatus(SPxBasisStatus.NoProblem);
                _factorized = false;
            }
        }
        else
        {
            Debug.Assert(_theLP.Rep == Representation.Column);
            _factorized = false;

            if (!_theLP.IsBasic(_thedesc.RowStatus(i)))
                SetStatus(SPxBasisStatus.NoProblem);
            else if (Status > SPxBasisStatus.NoProblem && _matrixIsSetup)
            {
                for (int j = _theLP.Dim(); j >= 0; --j)
                {
                    SPxId id = BaseId(j);

                    if (id.IsSPxRowId && !_theLP.Has(new SPxRowId(id)))
                    {
                        BaseId(j) = BaseId(_theLP.Dim());

                        if (j < _theLP.Dim())
                            _matrix[j] = _theLP.Vector(BaseId(j));

                        break;
                    }
                }
            }
        }

        _thedesc.RowStatus(i) = _thedesc.RowStatus(_theLP.NRows);
        ReDim();
    }

    /// <summary>inform SPxBasisBase that rows in perm with negative entry were removed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void RemovedRows(ReadOnlySpan<int> perm)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);

        int i;
        int n = _thedesc.NRows;

        if (_theLP!.Rep == Representation.Row)
        {
            for (i = 0; i < n; ++i)
            {
                if (perm[i] != i)
                {
                    if (perm[i] < 0) // row got removed
                    {
                        if (_theLP.IsBasic(_thedesc.RowStatus(i)))
                        {
                            SetStatus(SPxBasisStatus.NoProblem);
                            _factorized = _matrixIsSetup = false;
                        }
                    }
                    else // row was moved
                        _thedesc.RowStatus(perm[i]) = _thedesc.RowStatus(i);
                }
            }
        }
        else
        {
            Debug.Assert(_theLP.Rep == Representation.Column);

            _factorized = false;
            _matrixIsSetup = false;

            for (i = 0; i < n; ++i)
            {
                if (perm[i] != i)
                {
                    if (perm[i] < 0) // row got removed
                    {
                        if (!_theLP.IsBasic(_thedesc.RowStatus(i)))
                            SetStatus(SPxBasisStatus.NoProblem);
                    }
                    else // row was moved
                        _thedesc.RowStatus(perm[i]) = _thedesc.RowStatus(i);
                }
            }
        }

        ReDim();
    }

    private static DescStatus PrimalColStatus(int i, SPxLPBase<R> theLP)
    {
        if (theLP.Upper(i) < Num<R>.Infinity)
        {
            if (theLP.Lower(i) > Num<R>.MinusInfinity)
            {
                if (theLP.Lower(i) == theLP.Upper(i))
                    return DescStatus.PFixed;
                // Shouldn't this depend on the objective function?
                else if (theLP.MaxObj(i) == R.Zero)
                    return (-theLP.Lower(i) < theLP.Upper(i)) ? DescStatus.POnLower : DescStatus.POnUpper;
                else
                    return (theLP.MaxObj(i) < R.Zero) ? DescStatus.POnLower : DescStatus.POnUpper;
            }
            else
                return DescStatus.POnUpper;
        }
        else if (theLP.Lower(i) > Num<R>.MinusInfinity)
            return DescStatus.POnLower;
        else
            return DescStatus.PFree;
    }

    /// <summary>inform SPxBasisBase that n new columns had been added.</summary>
    public void AddedCols(int n)
    {
        Debug.Assert(_theLP != null);

        if (n > 0)
        {
            ReDim();

            if (_theLP!.Rep == Representation.Row)
            {
                // after adding columns in row representation, reDim() should set these bools to false.
                Debug.Assert(!_matrixIsSetup && !_factorized);

                for (int i = _theLP.NCols - n; i < _theLP.NCols; ++i)
                {
                    _thedesc.ColStatus(i) = PrimalColStatus(i, _theLP);
                    BaseId(i) = _theLP.CId(i);
                }
            }
            else
            {
                Debug.Assert(_theLP.Rep == Representation.Column);

                for (int i = _theLP.NCols - n; i < _theLP.NCols; ++i)
                    _thedesc.ColStatus(i) = PrimalColStatus(i, _theLP);
            }

            if (Status > SPxBasisStatus.NoProblem && _matrixIsSetup)
                LoadMatrixVecs();

            switch (Status)
            {
                case SPxBasisStatus.Dual:
                case SPxBasisStatus.Infeasible:
                    SetStatus(SPxBasisStatus.Regular);
                    break;
                case SPxBasisStatus.Optimal:
                case SPxBasisStatus.Unbounded:
                    SetStatus(SPxBasisStatus.Primal);
                    break;
                case SPxBasisStatus.NoProblem:
                case SPxBasisStatus.Singular:
                case SPxBasisStatus.Regular:
                case SPxBasisStatus.Primal:
                    break;
                default:
                    OStream.Cerr.Write("ECHBAS08 Unknown basis status!").Endl();
                    throw new SPxInternalCodeException("XCHBAS02 This should never happen.");
            }
        }
    }

    /// <summary>inform SPxBasisBase that column i had been removed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void RemovedCol(int i)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);

        if (_theLP!.Rep == Representation.Column)
        {
            if (_theLP.IsBasic(_thedesc.ColStatus(i)))
                SetStatus(SPxBasisStatus.NoProblem);
        }
        else
        {
            Debug.Assert(_theLP.Rep == Representation.Row);
            _factorized = false;

            if (!_theLP.IsBasic(_thedesc.ColStatus(i)))
                SetStatus(SPxBasisStatus.NoProblem);
            else if (Status > SPxBasisStatus.NoProblem)
            {
                for (int j = _theLP.Dim(); j >= 0; --j)
                {
                    SPxId id = BaseId(j);

                    if (id.IsSPxColId && !_theLP.Has(new SPxColId(id)))
                    {
                        BaseId(j) = BaseId(_theLP.Dim());

                        if (_matrixIsSetup && j < _theLP.Dim())
                            _matrix[j] = _theLP.Vector(BaseId(j));

                        break;
                    }
                }
            }
        }

        _thedesc.ColStatus(i) = _thedesc.ColStatus(_theLP.NCols);
        ReDim();
    }

    /// <summary>inform SPxBasisBase that columns in perm with negative entry were removed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void RemovedCols(ReadOnlySpan<int> perm)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);

        int i;
        int n = _thedesc.NCols;

        if (_theLP!.Rep == Representation.Column)
        {
            for (i = 0; i < n; ++i)
            {
                if (perm[i] < 0) // column got removed
                {
                    if (_theLP.IsBasic(_thedesc.ColStatus(i)))
                        SetStatus(SPxBasisStatus.NoProblem);
                }
                else // column was potentially moved
                    _thedesc.ColStatus(perm[i]) = _thedesc.ColStatus(i);
            }
        }
        else
        {
            Debug.Assert(_theLP.Rep == Representation.Row);
            _factorized = _matrixIsSetup = false;

            for (i = 0; i < n; ++i)
            {
                if (perm[i] != i)
                {
                    if (perm[i] < 0) // column got removed
                    {
                        if (!_theLP.IsBasic(_thedesc.ColStatus(i)))
                            SetStatus(SPxBasisStatus.NoProblem);
                    }
                    else // column was moved
                        _thedesc.ColStatus(perm[i]) = _thedesc.ColStatus(i);
                }
            }
        }

        ReDim();
    }

    /// <summary>invalidates actual basis.</summary>
    public void Invalidate()
    {
        if (_factorized || _matrixIsSetup)
            _spxout?.Msg(SPxOut.Verbosity.Info3, "ICHBAS09 explicit invalidation of factorization\n");

        _factorized = false;
        _matrixIsSetup = false;
    }

    /// <summary>Restores initial basis (slack basis).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void RestoreInitialBasis()
    {
        Debug.Assert(!_factorized);

        _spxout?.Msg(SPxOut.Verbosity.Info3, "ICHBAS10 setup slack basis\n");

        if (_theLP!.Rep == Representation.Column)
        {
            for (int i = 0; i < _theLP.NRows; ++i)
            {
                _thedesc.RowStatus(i) = DualRowStatus(i);
                BaseId(i) = _theLP.RId(i);
            }

            for (int i = 0; i < _theLP.NCols; ++i)
                _thedesc.ColStatus(i) = PrimalColStatus(i, _theLP);
        }
        else
        {
            Debug.Assert(_theLP.Rep == Representation.Row);

            for (int i = 0; i < _theLP.NRows; ++i)
                _thedesc.RowStatus(i) = DualRowStatus(i);

            for (int i = 0; i < _theLP.NCols; ++i)
            {
                _thedesc.ColStatus(i) = PrimalColStatus(i, _theLP);
                BaseId(i) = _theLP.CId(i);
            }
        }

        // if matrix was set up, load new basis vectors to the matrix
        if (Status > SPxBasisStatus.NoProblem && _matrixIsSetup)
            LoadMatrixVecs();

        // update basis status
        SetStatus(SPxBasisStatus.Regular);
    }

    /// <summary>inform SPxBasisBase that a row had been changed.</summary>
    public void ChangedRow(int row)
    {
        Invalidate();
        RestoreInitialBasis();
    }

    /// <summary>inform SPxBasisBase that a column had been changed.</summary>
    public void ChangedCol(int col)
    {
        Invalidate();
        RestoreInitialBasis();
    }

    /// <summary>inform SPxBasisBase that a matrix entry had been changed.</summary>
    public void ChangedElement(int row, int col)
    {
        Invalidate();
        RestoreInitialBasis();
    }

    // -------------------------------------------------------------------------------------------
    // Basis update and factorization
    // -------------------------------------------------------------------------------------------

    /// <summary>performs basis update: replaces the i'th basis vector by <paramref name="enterVec"/> with id <paramref name="id"/>.</summary>
    public virtual void Change(int i, SPxId id, SVectorBase<R>? enterVec, SSVectorBase<R>? eta = null)
    {
        Debug.Assert(_matrixIsSetup);
        Debug.Assert(!id.IsValid || enterVec != null);
        Debug.Assert(_factor != null);

        _lastidx = i;
        _lastin = id;

        if (id.IsValid && i >= 0)
        {
            Debug.Assert(enterVec != null);

            // update the counter for nonzeros in the basis matrix
            _nzCount = _nzCount - _matrix[i]!.Size + enterVec!.Size;
            // let the new id enter the basis
            _matrix[i] = enterVec;
            _lastout = _theBaseId[i];
            _theBaseId[i] = id;

            ++_iterCount;
            ++_updateCount;

            // check whether we should refactorize
            if (!_factorized)
                Factorize();
            else if (R.CreateTruncating(_factor!.Memory()) > Num<R>.From(1000 + _factor.Dim()) + R.CreateTruncating(_lastMem) * _memFactor)
            {
                if (_spxout != null && _spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                {
                    _spxout.Out.Write("IBASIS04 memory growth factor triggers refactorization")
                        .Write(" memory= ").Write(_factor.Memory())
                        .Write(" lastMem= ").Write(_lastMem)
                        .Write(" memFactor= ").Write(_memFactor).Endl();
                    _spxout.End(old);
                }

                Factorize();
            }
            else if (R.CreateTruncating(_factor.Memory()) > _lastFill * R.CreateTruncating(_nzCount))
            {
                if (_spxout != null && _spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                {
                    _spxout.Out.Write("IBASIS04 fill factor triggers refactorization")
                        .Write(" memory= ").Write(_factor.Memory())
                        .Write(" nzCount= ").Write(_nzCount)
                        .Write(" lastFill= ").Write(_lastFill).Endl();
                    _spxout.End(old);
                }

                Factorize();
            }
            else if (_nzCount > _lastNzCount)
            {
                if (_spxout != null && _spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                {
                    _spxout.Out.Write("IBASIS05 nonzero factor triggers refactorization")
                        .Write(" nzCount= ").Write(_nzCount)
                        .Write(" lastNzCount= ").Write(_lastNzCount)
                        .Write(" nonzeroFactor= ").Write(_nonzeroFactor).Endl();
                    _spxout.End(old);
                }

                Factorize();
            }
            else if (_updateCount >= _maxUpdates)
            {
                if (_spxout != null && _spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                {
                    _spxout.Out.Write("IBASIS06 update count triggers refactorization")
                        .Write(" updateCount= ").Write(_updateCount)
                        .Write(" maxUpdates= ").Write(_maxUpdates).Endl();
                    _spxout.End(old);
                }

                Factorize();
            }
            else
            {
                try
                {
                    _factor.Change(i, enterVec, eta);
                    _totalUpdateCount++;
                }
                catch (Exception)
                {
                    _spxout?.Msg(SPxOut.Verbosity.Info3, "IBASIS13 problems updating factorization; refactorizing basis\n");

                    // singularity was detected in update; we refactorize
                    Factorize();

                    // if factorize() detects singularity, an exception is thrown, hence at this point we have a regular basis
                    Debug.Assert(Status >= SPxBasisStatus.Regular);

                    try
                    {
                        _factor.Change(i, enterVec, eta);
                        _totalUpdateCount++;
                    }
                    catch (SPxException)
                    {
                        _spxout?.Msg(SPxOut.Verbosity.Info3, "IBASIS14 problems updating factorization; invalidating factorization\n");
                        _factorized = false;
                        throw;
                    }
                }

                Debug.Assert(_minStab > R.Zero);

                if (_factor.Status() != SLinSolverStatus.OK || _factor.Stability() < _minStab)
                {
                    if (_spxout != null && _spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                    {
                        _spxout.Out.Write("IBASIS07 stability triggers refactorization")
                            .Write(" stability= ").Write(_factor.Stability())
                            .Write(" minStab= ").Write(_minStab).Endl();
                        _spxout.End(old);
                    }

                    Factorize();
                }
            }
        }
        else
            _lastout = id;
    }

    /// <summary>factorizes the basis matrix (virtual; the solver overrides it).</summary>
    protected internal virtual void Factorize() => FactorizeBase();

    /// <summary>factorizes the basis matrix (C++ SPxBasisBase&lt;R&gt;::factorize()).</summary>
    public void FactorizeBase()
    {
        Debug.Assert(_factor != null);

        if (!_matrixIsSetup)
            LoadDesc(_thedesc);

        Debug.Assert(_matrixIsSetup);

        _updateCount = 0;

        switch (_factor!.Load(_matrix.Data!, _matrix.Size))
        {
            case SLinSolverStatus.OK:
                if (Status == SPxBasisStatus.Singular)
                    SetStatus(SPxBasisStatus.Regular);

                _factorized = true;
                _minStab = _factor.Stability();

                // This seems always to be about 1e-7
                if (_minStab > Num<R>.From(1e-4))
                    _minStab *= Num<R>.From(0.001);

                if (_minStab > Num<R>.From(1e-5))
                    _minStab *= Num<R>.From(0.01);

                if (_minStab > Num<R>.From(1e-6))
                    _minStab *= Num<R>.From(0.1);

                break;

            case SLinSolverStatus.Singular:
                SetStatus(SPxBasisStatus.Singular);
                _factorized = false;
                break;

            default:
                OStream.Cerr.Write("EBASIS08 error: unknown status of factorization.\n");
                _factorized = false;
                throw new SPxInternalCodeException("XBASIS01 This should never happen.");
        }

        // get nonzero count of factorization
        _lastMem = _factor.Memory();
        // compute fill ratio between factorization and basis matrix (multiplied with tolerance)
        _lastFill = _fillFactor * R.CreateTruncating(_lastMem) / R.CreateTruncating(_nzCount > 0 ? _nzCount : 1);
        _lastNzCount = int.CreateTruncating(_nonzeroFactor * R.CreateTruncating(_nzCount > 0 ? _nzCount : 1));

        if (Status == SPxBasisStatus.Singular)
            throw new SPxStatusException("Cannot factorize singular matrix");
    }

    // -------------------------------------------------------------------------------------------
    // Loading
    // -------------------------------------------------------------------------------------------

    /// <summary>loads basis matrix vectors from the LP</summary>
    protected void LoadMatrixVecs()
    {
        Debug.Assert(_theLP != null);
        Debug.Assert(_theLP!.Dim() == _matrix.Size);

        _spxout?.Msg(SPxOut.Verbosity.Info3, "IBASIS01 loadMatrixVecs() invalidates factorization\n");

        int i;
        _nzCount = 0;

        for (i = _theLP.Dim() - 1; i >= 0; --i)
        {
            _matrix[i] = _theLP.Vector(BaseId(i));
            _nzCount += _matrix[i]!.Size;
        }

        _matrixIsSetup = true;
        _factorized = false;

        _factor?.Clear();
    }

    /// <summary>checks if a Descriptor is valid for the current LP w.r.t. its bounds</summary>
    public virtual bool IsDescValid(BasisDesc ds)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);

        int basisdim;

        if (ds.NRows != _theLP!.NRows || ds.NCols != _theLP.NCols)
            return false;

        basisdim = 0;

        for (int row = ds.NRows - 1; row >= 0; --row)
        {
            if (ds._rowstat[row] >= 0)
            {
                if (ds._rowstat[row] != DualRowStatus(row))
                    return false;
            }
            else
            {
                basisdim++;

                if ((ds._rowstat[row] == DescStatus.PFixed && _theLP.Lhs(row) != _theLP.Rhs(row))
                    || (ds._rowstat[row] == DescStatus.POnUpper && _theLP.Rhs(row) >= Num<R>.Infinity)
                    || (ds._rowstat[row] == DescStatus.POnLower && _theLP.Lhs(row) <= Num<R>.MinusInfinity))
                    return false;
            }
        }

        for (int col = ds.NCols - 1; col >= 0; --col)
        {
            if (ds._colstat[col] >= 0)
            {
                if (ds._colstat[col] != DualColStatus(col))
                    return false;
            }
            else
            {
                basisdim++;

                SPxLPBase<R> lp = _theLP;
                if ((ds._colstat[col] == DescStatus.PFixed && lp.Lower(col) != lp.Upper(col))
                    || (ds._colstat[col] == DescStatus.POnUpper && lp.Upper(col) >= Num<R>.Infinity)
                    || (ds._colstat[col] == DescStatus.POnLower && lp.Lower(col) <= Num<R>.MinusInfinity))
                    return false;
            }
        }

        if (basisdim != _theLP.NCols)
            return false;

        return true;
    }

    /// <summary>sets up basis.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void LoadDesc(BasisDesc ds)
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        Debug.Assert(_theLP != null);
        Debug.Assert(ds.NRows == _theLP!.NRows);
        Debug.Assert(ds.NCols == _theLP.NCols);

        SPxId none = new SPxId();
        int i;
        int j;
        bool consistent = true;

        _spxout?.Msg(SPxOut.Verbosity.Info3, "IBASIS02 loading of Basis invalidates factorization\n");

        _lastin = none;
        _lastout = none;
        _lastidx = -1;
        _iterCount = 0;
        _updateCount = 0;

        if (!ReferenceEquals(ds, _thedesc))
        {
            _thedesc.Assign(ds);
            SetRep();
        }

        Debug.Assert(_theLP.Dim() == _matrix.Size);

        _nzCount = 0;
        SPxLPBase<R> lp = _theLP;

        for (j = i = 0; i < _theLP.NRows; ++i)
        {
            // for columns and rows with D_... status, the correct D_... status depends on bounds and sides; if a basis
            // descriptor is loaded after changing bounds or sides, e.g. in the refine() method, we have to correct them
            if (_thedesc.RowStatus(i) >= 0)
                _thedesc.RowStatus(i) = DualRowStatus(i);
            else if (lp.Lhs(i) == lp.Rhs(i))
                _thedesc.RowStatus(i) = DescStatus.PFixed;
            else if (lp.Lhs(i) > Num<R>.MinusInfinity
                     && (lp.Rhs(i) >= Num<R>.Infinity
                         || _thedesc.RowStatus(i) == DescStatus.POnLower
                         || (_thedesc.RowStatus(i) != DescStatus.POnUpper && lp.MaxRowObj(i) <= R.Zero)))
                _thedesc.RowStatus(i) = DescStatus.POnLower;
            else if (lp.Rhs(i) < Num<R>.Infinity)
                _thedesc.RowStatus(i) = DescStatus.POnUpper;
            else
                _thedesc.RowStatus(i) = DescStatus.PFree;

            if (_theLP.IsBasic(_thedesc.RowStatus(i)))
            {
                Debug.Assert(_theLP.Dim() == _matrix.Size);
                Debug.Assert(j <= _matrix.Size);

                if (j == _matrix.Size)
                {
                    // too many basic variables
                    consistent = false;
                    break;
                }

                SPxRowId id = lp.RId(i);
                _theBaseId[j] = id;
                _matrix[j] = _theLP.Vector(id);
                _nzCount += _matrix[j++]!.Size;
            }
        }

        for (i = 0; i < _theLP.NCols; ++i)
        {
            if (_thedesc.ColStatus(i) >= 0)
                _thedesc.ColStatus(i) = DualColStatus(i);
            else if (lp.Lower(i) == lp.Upper(i))
                _thedesc.ColStatus(i) = DescStatus.PFixed;
            else if (lp.Lower(i) > Num<R>.MinusInfinity
                     && (lp.Upper(i) >= Num<R>.Infinity
                         || _thedesc.ColStatus(i) == DescStatus.POnLower
                         || (_thedesc.ColStatus(i) != DescStatus.POnUpper && lp.MaxObj(i) <= R.Zero)))
                _thedesc.ColStatus(i) = DescStatus.POnLower;
            else if (lp.Upper(i) < Num<R>.Infinity)
                _thedesc.ColStatus(i) = DescStatus.POnUpper;
            else
                _thedesc.ColStatus(i) = DescStatus.PFree;

            if (_theLP.IsBasic(_thedesc.ColStatus(i)))
            {
                Debug.Assert(_theLP.Dim() == _matrix.Size);
                Debug.Assert(j <= _matrix.Size);

                if (j == _matrix.Size)
                {
                    // too many basic variables
                    consistent = false;
                    break;
                }

                SPxColId id = lp.CId(i);
                _theBaseId[j] = id;
                _matrix[j] = _theLP.Vector(id);
                _nzCount += _matrix[j++]!.Size;
            }
        }

        if (j < _matrix.Size)
            consistent = false; // not enough basic variables

        // if dimensions are inconsistent, restore slack basis
        // if dimensions are consistent, then we have setup a correct matrix
        if (!consistent)
            RestoreInitialBasis();
        else
            _matrixIsSetup = true;

        Debug.Assert(IsDescValid(_thedesc));

        _factorized = false;

        _factor?.Clear();
    }

    /// <summary>sets the representation (stat/costat pointers of the descriptor).</summary>
    internal void SetRep()
    {
        Debug.Assert(_theLP != null);

        ReDim();
        _minStab = R.Zero;

        _thedesc._statIsRow = _theLP!.Rep == Representation.Row;
    }

    /// <summary>Setup linear solver to use.</summary>
    public virtual void LoadBasisSolver(ISLinSolver<R> pSolver, bool destroy = false)
    {
        if (pSolver.Spxout != null)
            SetOutstream(pSolver.Spxout);

        _spxout?.Msg(SPxOut.Verbosity.Info3, "IBASIS03 loading of Solver invalidates factorization\n");

        _factor = pSolver;
        _factorized = false;
        _factor.Clear();
    }

    /// <summary>loads the LP <paramref name="lp"/> to the basis.</summary>
    public virtual void Load(SPxSolverBase<R> lp, bool initSlackBasis = true)
    {
        _theLP = lp;

        if (_theLP.spxout != null)
            SetOutstream(_theLP.spxout);

        SetRep();

        if (initSlackBasis)
        {
            RestoreInitialBasis();
            LoadDesc(_thedesc);
        }
    }

    /// <summary>unloads the LP from the basis.</summary>
    public virtual void UnLoad()
    {
        Invalidate();
        _theLP = null;
        SetStatus(SPxBasisStatus.NoProblem);
    }

    // -------------------------------------------------------------------------------------------
    // Basis file I/O
    // -------------------------------------------------------------------------------------------

    /// <summary>reads basis from input stream in MPS format.</summary>
    public virtual bool ReadBasis(TextReader input, NameSet? rowNames, NameSet? colNames)
    {
        Debug.Assert(_theLP != null);

        NameSet? rNames = rowNames;
        NameSet? cNames = colNames;

        // in case no names were given, we create names (the C++ stringstream is never cleared, so names accumulate)
        if (colNames == null)
        {
            int nCols = _theLP!.NCols;
            var name = new StringBuilder();
            var pColNames = new NameSet();
            pColNames.ReMax(nCols);

            for (int j = 0; j < nCols; ++j)
            {
                name.Append('x').Append(j);
                pColNames.Add(name.ToString());
            }

            cNames = pColNames;
        }

        if (rNames == null)
        {
            int nRows = _theLP!.NRows;
            var name = new StringBuilder();
            var pRowNames = new NameSet();
            pRowNames.ReMax(nRows);

            for (int i = 0; i < nRows; ++i)
            {
                name.Append('C').Append(i);
                pRowNames.Add(name.ToString());
            }

            rNames = pRowNames;
        }

        if (Status == SPxBasisStatus.NoProblem)
            Load(_theLP!, false);

        // start with a slack basis
        var lDesc = new BasisDesc(_thedesc);
        SPxLPBase<R> lp = _theLP!;

        for (int i = 0; i < lp.NRows; i++)
            lDesc._rowstat[i] = DualRowStatus(i);

        for (int i = 0; i < lp.NCols; i++)
        {
            if (lp.Lower(i) == lp.Upper(i))
                lDesc._colstat[i] = DescStatus.PFixed;
            else if (lp.Lower(i) <= Num<R>.MinusInfinity && lp.Upper(i) >= Num<R>.Infinity)
                lDesc._colstat[i] = DescStatus.PFree;
            else if (lp.Lower(i) <= Num<R>.MinusInfinity)
                lDesc._colstat[i] = DescStatus.POnUpper;
            else
                lDesc._colstat[i] = DescStatus.POnLower;
        }

        var mps = new MPSInput(input);

        if (mps.ReadLine() && mps.Field0 != null && mps.Field0 == "NAME")
        {
            while (mps.ReadLine())
            {
                int c = -1;
                int r = -1;

                if (mps.Field0 != null && mps.Field0 == "ENDATA")
                {
                    mps.SetSection(MPSInput.Section.Endata);
                    break;
                }

                if (mps.Field1 == null || mps.Field2 == null)
                    break;

                if ((c = cNames!.Number(mps.Field2)) < 0)
                    break;

                if (mps.Field1[0] == 'X')
                    if (mps.Field3 == null || (r = rNames!.Number(mps.Field3)) < 0)
                        break;

                if (mps.Field1 == "XU")
                {
                    lDesc._colstat[c] = DualColStatus(c);

                    if (lp._rows.Type(r) == LPRowType.GreaterEqual)
                        lDesc._rowstat[r] = DescStatus.POnLower;
                    else if (lp._rows.Type(r) == LPRowType.Equal)
                        lDesc._rowstat[r] = DescStatus.PFixed;
                    else
                        lDesc._rowstat[r] = DescStatus.POnUpper;
                }
                else if (mps.Field1 == "XL")
                {
                    lDesc._colstat[c] = DualColStatus(c);

                    if (lp._rows.Type(r) == LPRowType.LessEqual)
                        lDesc._rowstat[r] = DescStatus.POnUpper;
                    else if (lp._rows.Type(r) == LPRowType.Equal)
                        lDesc._rowstat[r] = DescStatus.PFixed;
                    else
                        lDesc._rowstat[r] = DescStatus.POnLower;
                }
                else if (mps.Field1 == "UL")
                {
                    lDesc._colstat[c] = DescStatus.POnUpper;
                }
                else if (mps.Field1 == "LL")
                {
                    lDesc._colstat[c] = DescStatus.POnLower;
                }
                else
                {
                    mps.SyntaxError();
                    break;
                }
            }
        }

        if (!mps.HasError)
        {
            if (mps.CurrentSection == MPSInput.Section.Endata)
            {
                // force basis to be different from NO_PROBLEM
                // otherwise the basis will be overwritten at later stages.
                SetStatus(SPxBasisStatus.Regular);
                LoadDesc(lDesc);
            }
            else
                mps.SyntaxError();
        }

        return !mps.HasError;
    }

    private static string GetRowName(SPxLPBase<R> lp, int idx, NameSet? rnames)
    {
        if (rnames != null)
        {
            DataKey key = lp.RId(idx);
            if (rnames.Has(key))
                return rnames[key];
        }
        return "C" + idx;
    }

    private static string GetColName(SPxLPBase<R> lp, int idx, NameSet? cnames)
    {
        if (cnames != null)
        {
            DataKey key = lp.CId(idx);
            if (cnames.Has(key))
                return cnames[key];
        }
        return "x" + idx;
    }

    /// <summary>writes basis to output stream in MPS format.</summary>
    public virtual void WriteBasis(OStream os, NameSet? rownames, NameSet? colnames, bool cpxFormat = false)
    {
        Debug.Assert(_theLP != null);

        os.Left();
        os.Write("NAME  soplex.bas\n");

        // do not write basis if there is none
        if (Status == SPxBasisStatus.NoProblem)
        {
            os.Write("ENDATA").Endl();
            return;
        }

        // start writing
        int row = 0;
        SPxLPBase<R> lp = _theLP!;

        for (int col = 0; col < lp.NCols; col++)
        {
            if (_thedesc.ColStatus(col) > 0)
            {
                // Find non basic row
                for (; row < lp.NRows; row++)
                {
                    if (_thedesc.RowStatus(row) < 0)
                        break;
                }

                Debug.Assert(row != lp.NRows);

                if (_thedesc.RowStatus(row) == DescStatus.POnUpper && (!cpxFormat || lp._rows.Type(row) == LPRowType.Range))
                    os.Write(" XU ");
                else
                    os.Write(" XL ");

                os.SetW(8).Write(GetColName(lp, col, colnames));

                // break in two parts since getRowName() uses the same buffer as getColName()
                os.Write("       ").Write(GetRowName(lp, row, rownames)).Endl();

                row++;
            }
            else
            {
                if (_thedesc.ColStatus(col) == DescStatus.POnUpper)
                    os.Write(" UL ").Write(GetColName(lp, col, colnames)).Endl();
            }
        }

        os.Write("ENDATA").Endl();
    }

    /// <summary>Prints current basis matrix to stdout.</summary>
    public virtual void PrintMatrix()
    {
        Debug.Assert(_matrixIsSetup);

        for (int i = 0; i < _matrix.Size; i++)
            OStream.Cout.Write("C").Write(i).Write("=").Write(_matrix[i]!.ToString()).Endl();
    }

    /// <summary>Prints current basis matrix to a file in MatrixMarket format.</summary>
    public void PrintMatrixMTX(int number)
    {
        int dim = _matrix.Size;
        int nnz = _nzCount;
        string filename = CFmt.Sprintf("basis/basis%d.mtx", number);
        OStream.Cout.Write("printing basis matrix to file ").Write(filename).Write("\n");

        using StreamWriter? basisfile = SpxFileIO.OpenWrite(filename);
        if (basisfile == null)
            return;

        basisfile.Write(CFmt.Sprintf("%%%%MatrixMarket matrix coordinate Real general\n"));
        basisfile.Write(CFmt.Sprintf("%d %d %d\n", dim, dim, nnz));

        for (int i = 0; i < _matrix.Size; ++i)
        {
            for (int j = 0; j < BaseVec(i).Size; ++j)
            {
                int idx = BaseVec(i).Index(j);
                R val = BaseVec(i).Value(j);
                basisfile.Write(CFmt.Sprintf("%d %d %.17g\n", i + 1, idx + 1, double.CreateTruncating(val)));
            }
        }
    }

    /// <summary>Prints the basis entries.</summary>
    public void Dump()
    {
        Debug.Assert(Status > SPxBasisStatus.NoProblem);
        OStream os = OStream.Cout;
        os.Write("DBASIS09 Basis entries:");

        for (int i = 0; i < _theBaseId.Size; ++i)
        {
            if (i % 10 == 0)
                os.Endl().Write("DBASIS10 ");

            os.Write('\t').Write(_theBaseId[i].IsSPxRowId ? 'R' : 'C').Write(_theLP!.Number(_theBaseId[i]));
        }

        os.Endl();
    }

    /// <summary>consistency check.</summary>
    public bool IsConsistent() => true;

    /// <summary>time spent in updates</summary>
    public double GetTotalUpdateTime() => _theTime.Time();

    /// <summary>number of updates performed</summary>
    public int GetTotalUpdateCount() => _totalUpdateCount;

    /// <summary>returns statistical information in form of a string.</summary>
    public string Statistics() => _factor!.Statistics();

    public void SetOutstream(SPxOut newOutstream) => _spxout = newOutstream;

    internal SPxOut? Spxout => _spxout;
}
