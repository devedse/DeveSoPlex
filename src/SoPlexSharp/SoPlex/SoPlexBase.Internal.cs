// Port of soplex.hpp (SoPlex 9.0.0): internal helpers for loading, synchronizing and solving the real LP.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    /// <summary>ensures that the real LP and the basis are loaded in the solver; performs no sync</summary>
    private void EnsureRealLPLoaded()
    {
        if (!_isRealLPLoaded)
        {
            Debug.Assert(!ReferenceEquals(_realLP, _solver));

            _solver.LoadLP(_realLP);
            _realLP = _solver;
            _isRealLPLoaded = true;

            if (_hasBasis)
            {
                // @todo this should not fail even if the basis is invalid (wrong dimension or wrong number of basic
                //       entries); fix either in SPxSolverBase or in SPxBasisBase
                Debug.Assert(_basisStatusRows.Size == NumRows);
                Debug.Assert(_basisStatusCols.Size == NumCols);
                _solver.SetBasis(_basisStatusRows.AsSpan(), _basisStatusCols.AsSpan());
                _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;
            }
        }
    }

    /// <summary>call floating-point solver and update statistics on iterations etc.</summary>
    private void SolveRealLPAndRecordStatistics(Func<bool>? interrupt)
    {
        bool hadBasis = _hasBasis;

        // set time and iteration limit
        if (GetIntParam(IntParam.IterLimit) < GetRealParam(RealParam.Infty))
            _solver.SetTerminationIter(GetIntParam(IntParam.IterLimit) - _statistics.Iterations);
        else
            _solver.SetTerminationIter(-1);

        if (GetRealParam(RealParam.TimeLimit) < GetRealParam(RealParam.Infty))
            _solver.SetTerminationTime(GetRealParam(RealParam.TimeLimit) - _statistics.SolvingTime.Time());
        else
            _solver.SetTerminationTime(GetRealParam(RealParam.Infty));

        // ensure that tolerances are not too small
        double mintol = 1e4 * _solver.Epsilon();

        if (_tolerances.FloatingPointFeastol < mintol)
            _tolerances.FloatingPointFeastol = mintol;

        if (_tolerances.FloatingPointOpttol < mintol)
            _tolerances.FloatingPointOpttol = mintol;

        // set correct representation
        int representation = GetIntParam(IntParam.Representation);
        double repSwitch = GetRealParam(RealParam.RepresentationSwitch);

        if ((representation == SoPlexConst.RepresentationColumn
             || (representation == SoPlexConst.RepresentationAuto
                 && (_solver.NCols + 1) * repSwitch >= _solver.NRows + 1))
            && _solver.Rep != Representation.Column)
        {
            _solver.SetRep(Representation.Column);
        }
        else if ((representation == SoPlexConst.RepresentationRow
                  || (representation == SoPlexConst.RepresentationAuto
                      && (_solver.NCols + 1) * repSwitch < _solver.NRows + 1))
                 && _solver.Rep != Representation.Row)
        {
            _solver.SetRep(Representation.Row);
        }

        // set correct type
        int algorithm = GetIntParam(IntParam.Algorithm);

        if (((algorithm == SoPlexConst.AlgorithmPrimal && _solver.Rep == Representation.Column)
             || (algorithm == SoPlexConst.AlgorithmDual && _solver.Rep == Representation.Row))
            && _solver.Type != SimplexType.Enter)
        {
            _solver.SetType(SimplexType.Enter);
        }
        else if (((algorithm == SoPlexConst.AlgorithmDual && _solver.Rep == Representation.Column)
                  || (algorithm == SoPlexConst.AlgorithmPrimal && _solver.Rep == Representation.Row))
                 && _solver.Type != SimplexType.Leave)
        {
            _solver.SetType(SimplexType.Leave);
        }

        // set pricing modes
        _solver.SetSparsePricingFactor(Num<R>.From(GetRealParam(RealParam.SparsityThreshold)));

        if (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingOn
            || (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingAuto
                && _solver.NRows + _solver.NCols > SPxSolverBase<R>.HyperPricingThreshold))
            _solver.HyperPricing(true);
        else if (GetIntParam(IntParam.HyperPricing) == SoPlexConst.HyperPricingOff)
            _solver.HyperPricing(false);

        _solver.SetNonzeroFactor(Num<R>.From(GetRealParam(RealParam.RefacBasisNnz)));
        _solver.SetFillFactor(Num<R>.From(GetRealParam(RealParam.RefacUpdateFill)));
        _solver.SetMemFactor(Num<R>.From(GetRealParam(RealParam.RefacMemFactor)));

        // call floating-point solver and catch exceptions
        _statistics.SimplexTime.Start();

        try
        {
            _solver.Solve(interrupt);
        }
        catch (SPxException e)
        {
            spxout.Info1("Caught exception <" + e.Message + "> while solving Real LP.\n");
            _status = SPxSolverStatus.Error;
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            spxout.Info1("Caught unknown exception while solving Real LP.\n");
            _status = SPxSolverStatus.Error;
        }

        _statistics.SimplexTime.Stop();

        // invalidate rational factorization of basis if pivots have been performed
        if (_solver.Iterations() > 0)
            _rationalLUSolver.Clear();

        // record statistics
        _statistics.Iterations += _solver.Iterations();
        _statistics.IterationsPrimal += _solver.PrimalIterations();
        _statistics.IterationsFromBasis += hadBasis ? _solver.Iterations() : 0;
        _statistics.IterationsPolish += _solver.PolishIterations();
        _statistics.Boundflips += _solver.BoundFlips();
        _statistics.MultTimeSparse += _solver.MultTimeSparse.Time();
        _statistics.MultTimeFull += _solver.MultTimeFull.Time();
        _statistics.MultTimeColwise += _solver.MultTimeColwise.Time();
        _statistics.MultTimeUnsetup += _solver.MultTimeUnsetup.Time();
        _statistics.MultSparseCalls += _solver.MultSparseCalls;
        _statistics.MultFullCalls += _solver.MultFullCalls;
        _statistics.MultColwiseCalls += _solver.MultColwiseCalls;
        _statistics.MultUnsetupCalls += _solver.MultUnsetupCalls;
        _statistics.LuFactorizationTimeReal += _slufactor.GetFactorTime();
        _statistics.LuSolveTimeReal += _slufactor.GetSolveTime();
        _statistics.LuFactorizationsReal += _slufactor.GetFactorCount();
        _statistics.LuSolvesReal += _slufactor.GetSolveCount();
        _slufactor.ResetCounters();

        _statistics.DegenPivotsPrimal += _solver.PrimalDegeneratePivots();
        _statistics.DegenPivotsDual += _solver.DualDegeneratePivots();

        _statistics.SumDualDegen += _solver.SumDualDegeneracy();
        _statistics.SumPrimalDegen += _solver.SumPrimalDegeneracy();
    }

    /// <summary>reads real LP in LP or MPS format from file and returns true on success; gets row names, column
    /// names, and integer variables if desired</summary>
    private bool ReadFileReal(string filename, NameSet? rowNames, NameSet? colNames, DIdxSet? intVars)
    {
        // clear statistics
        _statistics.ClearAllData();

        // update status
        ClearBasis();
        InvalidateSolution();
        _status = SPxSolverStatus.Unknown;

        // start timing
        _statistics.ReadingTime.Start();

        // read
        bool success = _realLP.ReadFile(filename, rowNames, colNames, intVars);

        // stop timing
        _statistics.ReadingTime.Stop();

        if (success)
        {
            SetIntParam(IntParam.ObjSense,
                        _realLP.SpxSense() == SPxSense.Maximize ? SoPlexConst.ObjSenseMaximize : SoPlexConst.ObjSenseMinimize,
                        true);
            SetRealParam(RealParam.ObjOffset, GetRealParam(RealParam.ObjOffset) + Num<R>.ToDouble(_realLP.ObjOffset()));

            // if sync mode is auto, we have to copy the (rounded) real LP to the rational LP; this is counted to sync
            // time and not to reading time
            if (SyncAuto)
                SyncLPRationalInternal();
        }
        else
            ClearLPReal();

        return success;
    }

    /// <summary>reads rational LP in LP or MPS format from file and returns true on success; gets row names, column
    /// names, and integer variables if desired</summary>
    private bool ReadFileRational(string filename, NameSet? rowNames, NameSet? colNames, DIdxSet? intVars)
    {
        // clear statistics
        _statistics.ClearAllData();

        // start timing
        _statistics.ReadingTime.Start();

        // update status
        ClearBasis();
        InvalidateSolution();
        _status = SPxSolverStatus.Unknown;

        // read
        EnsureRationalLP();
        bool success = _rationalLP!.ReadFile(filename, rowNames, colNames, intVars);

        // stop timing
        _statistics.ReadingTime.Stop();

        if (success)
        {
            SetIntParam(IntParam.ObjSense,
                        _rationalLP.SpxSense() == SPxSense.Maximize ? SoPlexConst.ObjSenseMaximize : SoPlexConst.ObjSenseMinimize,
                        true);
            // TODO: handle rational objoffset
            SetRealParam(RealParam.ObjOffset, GetRealParam(RealParam.ObjOffset) + (double)_rationalLP.ObjOffset());
            RecomputeRangeTypesRational();

            // if sync mode is auto, we have to copy the (rounded) real LP to the rational LP; this is counted to sync
            // time and not to reading time
            if (SyncAuto)
                SyncLPRealInternal();
            // if a rational LP file is read, but only the (rounded) real LP should be kept, we have to free the
            // rational LP
            else if (SyncOnlyReal)
            {
                SyncLPRealInternal();
                _rationalLP = null;
            }
        }
        else
            ClearLPRational();

        return success;
    }

    /// <summary>completes range type arrays after adding columns and/or rows</summary>
    private void CompleteRangeTypesRational()
    {
        // we use one method for both columns and rows, because during column/row addition, rows/columns can be added
        // implicitly
        for (int i = _colTypes.Size; i < NumColsRational(); i++)
            _colTypes.Append(RangeTypeRational(_rationalLP!.Lower(i), _rationalLP.Upper(i)));

        for (int i = _rowTypes.Size; i < NumRowsRational(); i++)
            _rowTypes.Append(RangeTypeRational(_rationalLP!.Lhs(i), _rationalLP.Rhs(i)));
    }

    /// <summary>recomputes range types from scratch using real LP</summary>
    private void RecomputeRangeTypesReal()
    {
        _rowTypes.ReSize(NumRows);

        for (int i = 0; i < NumRows; i++)
            _rowTypes[i] = RangeTypeReal(_realLP.Lhs(i), _realLP.Rhs(i));

        _colTypes.ReSize(NumCols);

        for (int i = 0; i < NumCols; i++)
            _colTypes[i] = RangeTypeReal(_realLP.Lower(i), _realLP.Upper(i));
    }

    /// <summary>recomputes range types from scratch using rational LP</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void RecomputeRangeTypesRational()
    {
        _rowTypes.ReSize(NumRowsRational());

        for (int i = 0; i < NumRowsRational(); i++)
            _rowTypes[i] = RangeTypeRational(_rationalLP!.Lhs(i), _rationalLP.Rhs(i));

        _colTypes.ReSize(NumColsRational());

        for (int i = 0; i < NumColsRational(); i++)
            _colTypes[i] = RangeTypeRational(_rationalLP!.Lower(i), _rationalLP.Upper(i));
    }

    /// <summary>synchronizes real LP with rational LP, i.e., copies (rounded) rational LP into real LP, without
    /// looking at the sync mode</summary>
    private void SyncLPRealInternal(bool time = true)
    {
        // start timing
        if (time)
            _statistics.SyncTime.Start();

        // copy LP
        if (_isRealLPLoaded)
            _solver.LoadLP(SPxLPBase<R>.From(_rationalLP!));
        else
            _realLP.AssignFrom(_rationalLP!);

        // @todo try loading old basis
        _hasBasis = false;
        _rationalLUSolver.Clear();

        // stop timing
        if (time)
            _statistics.SyncTime.Stop();
    }

    /// <summary>synchronizes rational LP with real LP, i.e., copies real LP to rational LP, without looking at the
    /// sync mode</summary>
    private void SyncLPRationalInternal(bool time = true)
    {
        // start timing
        if (time)
            _statistics.SyncTime.Start();

        // copy LP
        EnsureRationalLP();

        if (_realLP.IsScaled)
        {
            // C++ copies a persistently scaled real LP as it is: the rational LP then holds scaled values (wrong exact
            // dual values when switching to exact solving after a floating-point solve) and claims to be scaled
            // without a scaler, so that later calls such as lowerReal() dereference a null scaler. The port syncs the
            // unscaled LP instead (see PORTING.md).
            var origLP = new SPxLPBase<R>(_realLP);
            origLP.UnscaleLP();
            _rationalLP!.AssignFrom(origLP);
        }
        else
            _rationalLP!.AssignFrom(_realLP);

        RecomputeRangeTypesRational();

        // stop timing
        if (time)
            _statistics.SyncTime.Stop();
    }

    /// <summary>synchronizes rational solution with real solution, i.e., copies (rounded) rational solution to real
    /// solution</summary>
    private void SyncRealSolution()
    {
        if (_hasSolRational && !_hasSolReal)
        {
            _solReal.Assign(_solRational);
            _hasSolReal = true;
        }
    }

    /// <summary>synchronizes real solution with rational solution, i.e., copies real solution to rational solution</summary>
    private void SyncRationalSolution()
    {
        if (_hasSolReal && !_hasSolRational)
        {
            _solRational.Assign(_solReal);
            _hasSolRational = true;
        }
    }

    /// <summary>returns a constant unit vector available until destruction of the SoPlexBase class</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private UnitVectorBase<Rational> UnitVectorRational(int i)
    {
        Debug.Assert(i >= 0);

        while (i >= _unitMatrixRational.Count)
            _unitMatrixRational.Add(null);

        return _unitMatrixRational[i] ??= new UnitVectorBase<Rational>(i);
    }
}
