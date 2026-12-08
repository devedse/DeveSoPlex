// Port of soplex.hpp (SoPlex 9.0.0): basis information and basis inverse access.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    /// <summary>is an advanced starting basis available?</summary>
    public bool HasBasis => _hasBasis;

    /// <summary>returns basis status for a single row</summary>
    public VarStatus BasisRowStatus(int row)
    {
        Debug.Assert(row >= 0);
        Debug.Assert(row < NumRows);

        // if no basis is available, return slack basis; if index is out of range, return basic status as for a newly
        // added row
        if (!HasBasis || row < 0 || row >= NumRows)
            return VarStatus.Basic;
        // if the real LP is loaded, ask solver
        else if (_isRealLPLoaded)
            return _solver.GetBasisRowStatus(row);
        // if the real LP is not loaded, the basis is stored in the basis arrays of this class
        else
        {
            Debug.Assert(row < _basisStatusRows.Size);
            return _basisStatusRows[row];
        }
    }

    /// <summary>returns basis status for a single column</summary>
    public VarStatus BasisColStatus(int col)
    {
        Debug.Assert(col >= 0);
        Debug.Assert(col < NumCols);

        // if index is out of range, return nonbasic status as for a newly added unbounded column
        if (col < 0 || col >= NumCols)
            return VarStatus.Zero;
        // if no basis is available, return slack basis
        else if (!HasBasis)
        {
            if (LowerReal(col) > -InftyParam)
                return VarStatus.OnLower;
            else if (UpperReal(col) < InftyParam)
                return VarStatus.OnUpper;
            else
                return VarStatus.Zero;
        }
        // if the real LP is loaded, ask solver
        else if (_isRealLPLoaded)
            return _solver.GetBasisColStatus(col);
        // if the real LP is not loaded, the basis is stored in the basis arrays of this class
        else
        {
            Debug.Assert(col < _basisStatusCols.Size);
            return _basisStatusCols[col];
        }
    }

    /// <summary>gets current basis via arrays of statuses</summary>
    public void GetBasis(Span<VarStatus> rows, Span<VarStatus> cols)
    {
        // if no basis is available, return slack basis
        if (!HasBasis)
        {
            for (int i = NumRows - 1; i >= 0; i--)
                rows[i] = VarStatus.Basic;

            for (int i = NumCols - 1; i >= 0; i--)
            {
                if (LowerReal(i) > -InftyParam)
                    cols[i] = VarStatus.OnLower;
                else if (UpperReal(i) < InftyParam)
                    cols[i] = VarStatus.OnUpper;
                else
                    cols[i] = VarStatus.Zero;
            }
        }
        // if the real LP is loaded, ask solver
        else if (_isRealLPLoaded)
        {
            _solver.GetBasis(rows, cols);
        }
        // if the real LP is not loaded, the basis is stored in the basis arrays of this class
        else
        {
            Debug.Assert(NumRows == _basisStatusRows.Size);
            Debug.Assert(NumCols == _basisStatusCols.Size);

            for (int i = NumRows - 1; i >= 0; i--)
                rows[i] = _basisStatusRows[i];

            for (int i = NumCols - 1; i >= 0; i--)
                cols[i] = _basisStatusCols[i];
        }
    }

    /// <summary>returns the indices of the basic columns and rows; basic column n gives value n, basic row m gives
    /// value -1-m. Note: the order of the indices might not coincide with the actual order when using ROW
    /// representation</summary>
    public void GetBasisInd(Span<int> bind)
    {
        // if no basis is available, return slack basis
        if (!HasBasis)
        {
            for (int i = 0; i < NumRows; ++i)
                bind[i] = -1 - i;
        }
        // if the real LP is not loaded, the basis is stored in the basis arrays of this class
        else if (!_isRealLPLoaded)
        {
            int k = 0;

            Debug.Assert(NumRows == _basisStatusRows.Size);
            Debug.Assert(NumCols == _basisStatusCols.Size);

            for (int i = 0; i < NumRows; ++i)
            {
                if (_basisStatusRows[i] == VarStatus.Basic)
                {
                    bind[k] = -1 - i;
                    k++;
                }
            }

            for (int j = 0; j < NumCols; ++j)
            {
                if (_basisStatusCols[j] == VarStatus.Basic)
                {
                    bind[k] = j;
                    k++;
                }
            }

            Debug.Assert(k == NumRows);
        }
        // if the real LP is loaded, the basis is stored in the solver and we need to distinguish between column and
        // row representation; ask the solver itself which representation it has, since the REPRESENTATION parameter
        // of this class might be set to automatic
        else if (_solver.Rep == Representation.Column)
        {
            for (int i = 0; i < NumRows; ++i)
            {
                SPxId id = _solver.Basis.BaseId(i);
                bind[i] = id.IsSPxColId ? _solver.Number(id) : -1 - _solver.Number(id);
            }
        }
        // for row representation, return the complement of the row basis; for this, we need to loop through all rows
        // and columns
        else
        {
            Debug.Assert(_solver.Rep == Representation.Row);

            int k = 0;

            for (int i = 0; i < NumRows; ++i)
            {
                if (!_solver.IsRowBasic(i))
                {
                    bind[k] = -1 - i;
                    k++;
                }
            }

            for (int j = 0; j < NumCols; ++j)
            {
                if (!_solver.IsColBasic(j))
                {
                    bind[k] = j;
                    k++;
                }
            }

            Debug.Assert(k == NumRows);
        }
    }

    /// <summary>compute one of several matrix metrics based on the diagonal of the LU factorization:
    /// type = 0: max/min ratio; type = 1: trace of U (sum of diagonal elements); type = 2: determinant (product of
    /// diagonal elements)</summary>
    public bool GetBasisMetric(out R condition, int type = 0)
    {
        condition = R.Zero;
        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        if (_solver.Basis.Status == SPxBasisStatus.NoProblem)
            return false;

        condition = _solver.GetBasisMetric(type);
        return true;
    }

    /// <summary>computes an estimated condition number for the current basis matrix using the power method; returns
    /// true on success</summary>
    public bool GetEstimatedCondition(out R condition)
    {
        condition = R.Zero;
        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        if (_solver.Basis.Status == SPxBasisStatus.NoProblem)
            return false;

        condition = _solver.Basis.GetEstimatedCondition();
        return true;
    }

    /// <summary>computes the exact condition number for the current basis matrix using the power method; returns
    /// true on success</summary>
    public bool GetExactCondition(out R condition)
    {
        condition = R.Zero;
        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        if (_solver.Basis.Status == SPxBasisStatus.NoProblem)
            return false;

        condition = _solver.Basis.GetExactCondition();
        return true;
    }

    /// <summary>
    /// computes row r of basis inverse; returns true on success. If <paramref name="inds"/> is given, only the
    /// nonzero entries of <paramref name="coef"/> are written and their indices are returned in inds, and
    /// <paramref name="ninds"/> is set to their number; otherwise ninds is -1 and coef is dense.
    /// For the scaled matrix A' = R A C, B^-1 = C~_B B'^-1 R for the scaled basis B' = R B C~_B with C~ = diag(C, R^-1).
    /// </summary>
    public bool GetBasisInverseRowReal(int r, Span<R> coef, Span<int> inds, out int ninds, bool unscale = true)
    {
        Debug.Assert(r >= 0);
        Debug.Assert(r < NumRows);

        ninds = -1;

        if (!HasBasis || r < 0 || r >= NumRows)
            return false;

        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        // we need to distinguish between column and row representation; ask the solver itself which representation
        // it has, since the REPRESENTATION parameter of this class might be set to automatic
        if (_solver.Rep == Representation.Column)
        {
            // B^(-1) = \tilde{C}_B B'^(-1) R: scale rhs by \tilde{C} of position r, solution by R
            var x = new SSVectorBase<R>(NumRows, _tolerances);

            try
            {
                // unscaling required?
                if (unscale && _solver.IsScaled)
                {
                    int scaleExp;
                    var rhs = new DSVectorBase<R>(_solver.UnitVector(r));

                    if (_solver.Basis.BaseId(r).IsSPxColId)
                        scaleExp = _scaler!.GetColScaleExp(_solver.Number(_solver.Basis.BaseId(r)));
                    else
                        scaleExp = -_scaler!.GetRowScaleExp(_solver.Number(_solver.Basis.BaseId(r)));

                    rhs.MulAssign(Spx.Ldexp(R.One, scaleExp));

                    _solver.Basis.CoSolve(x, rhs);

                    x.Setup();
                    int size = x.Size;

                    for (int i = 0; i < size; i++)
                    {
                        scaleExp = _scaler.GetRowScaleExp(x.Index(i));
                        x.ScaleValue(x.Index(i), scaleExp);
                    }
                }
                else
                {
                    _solver.Basis.CoSolve(x, _solver.UnitVector(r));
                }
            }
            catch (SPxException e)
            {
                spxout.Info1($"Caught exception <{e.Message}> while computing basis inverse row.\n");
                return false;
            }

            // copy sparse data to dense result vector based on coef array
            if (!inds.IsEmpty)
            {
                // during solving SoPlexBase may have destroyed the sparsity structure so we need to restore it
                x.Setup();
                ninds = x.Size;

                for (int i = 0; i < ninds; ++i)
                {
                    int idx = x.Index(i);
                    coef[idx] = x[idx];
                    // set sparsity pattern of coef array
                    inds[i] = idx;
                }
            }
            else
            {
                x.AsSpan().CopyTo(coef);
                ninds = -1;
            }
        }
        else
        {
            Debug.Assert(_solver.Rep == Representation.Row);

            // B^(-1) = \tilde{C}_B B'^(-1) R: scale rhs by \tilde{C} of position r, solution by R
            var rhs = new DSVectorBase<R>(NumCols);
            var y = new SSVectorBase<R>(NumCols, _tolerances);
            var bind = new int[NumRows];

            // get ordering of column basis matrix
            GetBasisInd(bind);

            // get vector corresponding to requested index r
            int index = bind[r];

            // r corresponds to a basic row
            if (index < 0)
            {
                // transform index to actual row index
                index = -index - 1;

                // should be a valid row index and in the column basis matrix, i.e., not basic w.r.t. row representation
                Debug.Assert(index >= 0);
                Debug.Assert(index < NumRows);
                Debug.Assert(!_solver.IsRowBasic(index));

                // get row vector
                rhs.Assign(_solver.RowVector(index));
                rhs.MulAssign(-R.One);

                if (unscale && _solver.IsScaled)
                {
                    for (int i = 0; i < rhs.Size; ++i)
                        rhs.Value(i) = Spx.Ldexp(rhs.Value(i), -_scaler!.GetRowScaleExp(index));
                }
            }
            // r corresponds to a basic column
            else
            {
                // should be a valid column index and in the column basis matrix, i.e., not basic w.r.t. row
                // representation
                Debug.Assert(index < NumCols);
                Debug.Assert(!_solver.IsColBasic(index));

                // get unit vector
                rhs.Assign(new UnitVectorBase<R>(index));

                if (unscale && _solver.IsScaled)
                    rhs.MulAssign(Spx.Ldexp(R.One, _scaler!.GetColScaleExp(index)));
            }

            // solve system with the row basis matrix
            try
            {
                _solver.Basis.Solve(y, rhs);
            }
            catch (SPxException e)
            {
                spxout.Info1($"Caught exception <{e.Message}> while computing basis inverse row.\n");
                return false;
            }

            // initialize result vector x as zero
            for (int i = 0; i < NumRows; i++)
                coef[i] = R.Zero;

            // add nonzero entries
            for (int i = 0; i < NumCols; ++i)
            {
                SPxId id = _solver.Basis.BaseId(i);

                if (id.IsSPxRowId)
                {
                    Debug.Assert(_solver.Number(id) >= 0);
                    Debug.Assert(_solver.Number(id) < NumRows);
                    Debug.Assert(bind[r] >= 0 || _solver.Number(id) != index);

                    int rowindex = _solver.Number(id);

                    if (unscale && _solver.IsScaled)
                        coef[rowindex] = Spx.Ldexp(y[i], _scaler!.GetRowScaleExp(rowindex));
                    else
                        coef[rowindex] = y[i];
                }
            }

            // if r corresponds to a row vector, we have to add a 1 at position r
            if (bind[r] < 0)
            {
                Debug.Assert(coef[index] == R.Zero);
                coef[index] = R.One;
            }

            // @todo implement returning of sparsity information like in column wise case
            ninds = -1;
        }

        return true;
    }

    /// <summary>computes row r of basis inverse as dense vector; returns true on success</summary>
    public bool GetBasisInverseRowReal(int r, Span<R> coef, bool unscale = true)
        => GetBasisInverseRowReal(r, coef, Span<int>.Empty, out _, unscale);

    /// <summary>
    /// computes column c of basis inverse; returns true on success. If <paramref name="inds"/> is given, only the
    /// nonzero entries of <paramref name="coef"/> are written and their indices are returned in inds.
    /// </summary>
    public bool GetBasisInverseColReal(int c, Span<R> coef, Span<int> inds, out int ninds, bool unscale = true)
    {
        Debug.Assert(c >= 0);
        Debug.Assert(c < NumRows);

        ninds = -1;

        if (!HasBasis || c < 0 || c >= NumRows)
            return false;

        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        // we need to distinguish between column and row representation; ask the solver itself which representation
        // it has, since the REPRESENTATION parameter of this class might be set to automatic
        if (_solver.Rep == Representation.Column)
        {
            // B^(-1) = \tilde{C}_B B'^(-1) R: scale rhs by R of row c, solution by \tilde{C}
            int idx;
            var x = new SSVectorBase<R>(NumRows, _tolerances);

            try
            {
                // unscaling required?
                if (unscale && _solver.IsScaled)
                {
                    int scaleExp = _scaler!.GetRowScaleExp(c);
                    var rhs = new DSVectorBase<R>(_solver.UnitVector(c));
                    rhs.MulAssign(Spx.Ldexp(R.One, scaleExp));

                    _solver.Basis.Solve(x, rhs);

                    x.Setup();
                    int size = x.Size;

                    for (int i = 0; i < size; i++)
                    {
                        if (_solver.Basis.BaseId(x.Index(i)).IsSPxColId)
                        {
                            idx = _solver.Number(_solver.Basis.BaseId(x.Index(i)));
                            scaleExp = _scaler.GetColScaleExp(idx);
                            x.ScaleValue(x.Index(i), scaleExp);
                        }
                        else
                        {
                            idx = _solver.Number(_solver.Basis.BaseId(x.Index(i)));
                            scaleExp = -_scaler.GetRowScaleExp(idx);
                            x.ScaleValue(x.Index(i), scaleExp);
                        }
                    }
                }
                else
                {
                    _solver.Basis.Solve(x, _solver.UnitVector(c));
                }
            }
            catch (SPxException e)
            {
                spxout.Info1($"Caught exception <{e.Message}> while computing basis inverse row.\n");
                return false;
            }

            // copy sparse data to dense result vector based on coef array
            if (!inds.IsEmpty)
            {
                // SoPlexBase may have destroyed the sparsity structure so we need to restore it
                x.Setup();
                ninds = x.Size;

                for (int i = 0; i < ninds; ++i)
                {
                    idx = x.Index(i);
                    coef[idx] = x[idx];
                    // set sparsity pattern of coef array
                    inds[i] = idx;
                }
            }
            else
            {
                x.AsSpan().CopyTo(coef);
                ninds = -1;
            }
        }
        else
        {
            Debug.Assert(_solver.Rep == Representation.Row);

            // B^(-1) = \tilde{C}_B B'^(-1) R: scale rhs by R of row c, solution by \tilde{C}
            var bind = new int[NumRows];

            // get ordering of column basis matrix
            GetBasisInd(bind);

            if (!_solver.IsRowBasic(c))
            {
                for (int i = 0; i < NumRows; i++)
                {
                    if (bind[i] < 0 && -bind[i] - 1 == c)
                        coef[i] = R.One;
                    else
                        coef[i] = R.Zero;
                }
            }
            else
            {
                var x = new SSVectorBase<R>(NumCols, _tolerances);
                int index = -1;

                for (int k = 0; k < NumCols; k++)
                {
                    if (c == _solver.Number(_solver.Basis.BaseId(k)) && _solver.Basis.BaseId(k).IsSPxRowId)
                    {
                        index = k;
                        break;
                    }
                }

                Debug.Assert(index >= 0);
                Debug.Assert(index < NumCols);

                var rhs = new DSVectorBase<R>(_solver.UnitVector(index));

                if (unscale && _solver.IsScaled)
                    rhs.MulAssign(Spx.Ldexp(R.One, _scaler!.GetRowScaleExp(c)));

                // solve system with the row basis matrix
                try
                {
                    _solver.Basis.CoSolve(x, rhs);
                }
                catch (SPxException e)
                {
                    spxout.Info1($"Caught exception <{e.Message}> while computing basis inverse column.\n");
                    return false;
                }

                // add nonzero entries into result vector
                for (int i = 0; i < NumRows; i++)
                {
                    int idx = bind[i];

                    if (idx < 0)
                    {
                        // convert to proper row index
                        idx = -idx - 1;

                        // should be a valid row index, basic in the column basis
                        Debug.Assert(idx >= 0);
                        Debug.Assert(idx < NumRows);
                        Debug.Assert(!_solver.IsRowBasic(idx));

                        if (unscale && _solver.IsScaled)
                            coef[i] = Spx.Ldexp(-(_solver.RowVector(idx) * x), -_scaler!.GetRowScaleExp(idx));
                        else
                            coef[i] = -(_solver.RowVector(idx) * x);
                    }
                    else
                    {
                        // should be a valid column index, basic in the column basis
                        Debug.Assert(idx >= 0);
                        Debug.Assert(idx < NumCols);
                        Debug.Assert(!_solver.IsColBasic(idx));

                        if (unscale && _solver.IsScaled)
                            coef[i] = Spx.Ldexp(x[idx], _scaler!.GetColScaleExp(idx));
                        else
                            coef[i] = x[idx];
                    }
                }
            }

            // @todo implement returning of sparsity information like in column wise case
            ninds = -1;
        }

        return true;
    }

    /// <summary>computes column c of basis inverse as dense vector; returns true on success</summary>
    public bool GetBasisInverseColReal(int c, Span<R> coef, bool unscale = true)
        => GetBasisInverseColReal(c, coef, Span<int>.Empty, out _, unscale);

    /// <summary>computes dense solution of basis matrix B * sol = rhs; returns true on success</summary>
    public bool GetBasisInverseTimesVecReal(Span<R> rhs, Span<R> sol, bool unscale = true)
    {
        var v = new VectorBase<R>(NumRows, rhs);
        var x = new VectorBase<R>(NumRows, sol);

        if (!HasBasis)
            return false;

        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        R epsilon = Num<R>.From(_tolerances.Epsilon);

        // we need to distinguish between column and row representation; ask the solver itself which representation
        // it has, since the REPRESENTATION parameter of this class might be set to automatic; in the column case we
        // can use the existing factorization
        if (_solver.Rep == Representation.Column)
        {
            // x = B^(-1) v = \tilde{C}_B B'^(-1) R v: scale v by R, solution by \tilde{C}
            try
            {
                // unscaling required?
                if (unscale && _solver.IsScaled)
                {
                    int scaleExp;
                    int idx;

                    for (int i = 0; i < v.Dim; ++i)
                    {
                        if (Spx.IsNotZero(v[i], epsilon))
                        {
                            scaleExp = _scaler!.GetRowScaleExp(i);
                            v[i] = Spx.Ldexp(v[i], scaleExp);
                        }
                    }

                    _solver.Basis.Solve(x, v);

                    for (int i = 0; i < x.Dim; i++)
                    {
                        if (Spx.IsNotZero(x[i], epsilon))
                        {
                            idx = _solver.Number(_solver.Basis.BaseId(i));

                            if (_solver.Basis.BaseId(i).IsSPxColId)
                                scaleExp = _scaler!.GetColScaleExp(idx);
                            else
                                scaleExp = -_scaler!.GetRowScaleExp(idx);

                            x[i] = Spx.Ldexp(x[i], scaleExp);
                        }
                    }
                }
                else
                {
                    _solver.Basis.Solve(x, v);
                }
            }
            catch (SPxException e)
            {
                spxout.Info1($"Caught exception <{e.Message}> while solving with basis matrix.\n");
                return false;
            }
        }
        else
        {
            Debug.Assert(_solver.Rep == Representation.Row);

            // x = B^(-1) v = \tilde{C}_B B'^(-1) R v: scale v by R, solution by \tilde{C}
            var rowrhs = new DSVectorBase<R>(NumCols);
            var y = new SSVectorBase<R>(NumCols, _tolerances);
            var bind = new int[NumRows];
            bool adaptScaling = unscale && _realLP.IsScaled;
            int idx;

            // get ordering of column basis matrix
            GetBasisInd(bind);

            // fill right-hand side for row-based system
            for (int i = 0; i < NumCols; ++i)
            {
                SPxId id = _solver.Basis.BaseId(i);

                if (id.IsSPxRowId)
                {
                    Debug.Assert(_solver.Number(id) >= 0);
                    Debug.Assert(_solver.Number(id) < NumRows);

                    if (adaptScaling)
                    {
                        idx = _solver.Number(id);
                        rowrhs.Add(i, Spx.Ldexp(v[idx], _scaler!.GetRowScaleExp(idx)));
                    }
                    else
                        rowrhs.Add(i, v[_solver.Number(id)]);
                }
            }

            // solve system with the row basis matrix
            try
            {
                _solver.Basis.CoSolve(y, rowrhs);
            }
            catch (SPxException e)
            {
                spxout.Info1($"Caught exception <{e.Message}> while solving with basis matrix.\n");
                return false;
            }

            var yDense = new VectorBase<R>(NumCols, y.GetPtr());

            // fill result w.r.t. order given by bind
            for (int i = 0; i < NumRows; ++i)
            {
                int index = bind[i];

                if (index < 0)
                {
                    index = -index - 1;

                    // should be a valid row index and in the column basis matrix, i.e., not basic w.r.t. row
                    // representation
                    Debug.Assert(index >= 0);
                    Debug.Assert(index < NumRows);
                    Debug.Assert(!_solver.IsRowBasic(index));

                    // x_i = 2^{-r_i} (2^{r_i} v_i - a'_i y) = v_i - 2^{-r_i} a'_i y for the basic slack i
                    R dot = RowVectorRealInternal(index) * yDense;

                    if (adaptScaling)
                        dot = Spx.Ldexp(dot, -_scaler!.GetRowScaleExp(index));

                    x[i] = v[index] - dot;
                }
                else
                {
                    // should be a valid column index and in the column basis matrix, i.e., not basic w.r.t. row
                    // representation
                    Debug.Assert(index >= 0);
                    Debug.Assert(index < NumCols);
                    Debug.Assert(!_solver.IsColBasic(index));

                    if (adaptScaling)
                        x[i] = Spx.Ldexp(y[index], _scaler!.GetColScaleExp(index));
                    else
                        x[i] = y[index];
                }
            }
        }

        v.AsSpan().CopyTo(rhs);
        x.AsSpan().CopyTo(sol);

        return true;
    }

    /// <summary>multiply with basis matrix; B * vec (inplace)</summary>
    public bool MultBasis(Span<R> vec, bool unscale = true)
    {
        if (!HasBasis)
            return false;

        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        R epsilon = Num<R>.From(_tolerances.Epsilon);

        if (_solver.Rep == Representation.Column)
        {
            int basisdim = NumRows;

            if (unscale && _solver.IsScaled)
            {
                // for information on the unscaling procedure see spxscaler.h
                int scaleExp;

                for (int i = 0; i < basisdim; ++i)
                {
                    if (Spx.IsNotZero(vec[i], epsilon))
                    {
                        if (_solver.Basis.BaseId(i).IsSPxColId)
                            scaleExp = -_scaler!.GetColScaleExp(_solver.Number(_solver.Basis.BaseId(i)));
                        else
                            scaleExp = _scaler!.GetRowScaleExp(_solver.Number(_solver.Basis.BaseId(i)));

                        vec[i] = Spx.Ldexp(vec[i], scaleExp);
                    }
                }

                // create VectorBase<R> from input values
                var x = new VectorBase<R>(basisdim, vec);

                _solver.Basis.MultBaseWith(x);

                x.AsSpan().CopyTo(vec);

                for (int i = 0; i < basisdim; ++i)
                {
                    scaleExp = _scaler!.GetRowScaleExp(i);
                    vec[i] = Spx.Ldexp(vec[i], -scaleExp);
                }
            }
            else
            {
                // create VectorBase<R> from input values
                var x = new VectorBase<R>(basisdim, vec);
                _solver.Basis.MultBaseWith(x);
                x.AsSpan().CopyTo(vec);
            }
        }
        else
        {
            int colbasisdim = NumRows;
            var y = new VectorBase<R>(colbasisdim);

            // create VectorBase<R> from input values
            var x = new VectorBase<R>(colbasisdim, vec);

            var bind = new int[colbasisdim];
            int index;

            // get ordering of column basis matrix
            GetBasisInd(bind);

            // temporarily create the column basis and multiply every column with x
            for (int i = 0; i < colbasisdim; ++i)
            {
                if (Spx.IsNotZero(x[i], epsilon))
                {
                    // get vector corresponding to requested index i
                    index = bind[i];

                    // r corresponds to a row vector
                    if (index < 0)
                    {
                        // transform index to actual row index
                        index = -index - 1;

                        // should be a valid row index and in the column basis matrix, i.e., not basic w.r.t. row
                        // representation
                        Debug.Assert(index >= 0);
                        Debug.Assert(index < NumRows);
                        Debug.Assert(!_solver.IsRowBasic(index));

                        y.MultAdd(x[i], new UnitVectorBase<R>(index));
                    }
                    // r corresponds to a column vector
                    else
                    {
                        // should be a valid column index and in the column basis matrix, i.e., not basic w.r.t. row
                        // representation
                        Debug.Assert(index < NumCols);
                        Debug.Assert(!_solver.IsColBasic(index));

                        if (unscale && _solver.IsScaled)
                        {
                            var col = new DSVectorBase<R>();
                            _solver.GetColVectorUnscaled(index, col);
                            y.MultAdd(x[i], col);
                        }
                        else
                            y.MultAdd(x[i], _solver.ColVector(index));
                    }
                }
            }

            y.AsSpan().CopyTo(vec);
        }

        return true;
    }

    /// <summary>multiply with transpose of basis matrix; vec * B^T (inplace)</summary>
    public bool MultBasisTranspose(Span<R> vec, bool unscale = true)
    {
        if (!HasBasis)
            return false;

        EnsureRealLPLoaded();

        if (!_isRealLPLoaded)
            return false;

        R epsilon = Num<R>.From(_tolerances.Epsilon);

        if (_solver.Rep == Representation.Column)
        {
            int basisdim = NumRows;

            if (unscale && _solver.IsScaled)
            {
                // for information on the unscaling procedure see spxscaler.h
                int scaleExp;

                for (int i = 0; i < basisdim; ++i)
                {
                    if (Spx.IsNotZero(vec[i], epsilon))
                    {
                        scaleExp = -_scaler!.GetRowScaleExp(i);
                        vec[i] = Spx.Ldexp(vec[i], scaleExp);
                    }
                }

                // create VectorBase<R> from input values
                var x = new VectorBase<R>(basisdim, vec);

                _solver.Basis.MultWithBase(x);

                x.AsSpan().CopyTo(vec);

                for (int i = 0; i < basisdim; ++i)
                {
                    if (Spx.IsNotZero(vec[i], epsilon))
                    {
                        if (_solver.Basis.BaseId(i).IsSPxColId)
                            scaleExp = -_scaler!.GetColScaleExp(_solver.Number(_solver.Basis.BaseId(i)));
                        else
                            scaleExp = _scaler!.GetRowScaleExp(_solver.Number(_solver.Basis.BaseId(i)));

                        vec[i] = Spx.Ldexp(vec[i], scaleExp);
                    }
                }
            }
            else
            {
                // create VectorBase<R> from input values
                var x = new VectorBase<R>(basisdim, vec);
                _solver.Basis.MultWithBase(x);
                x.AsSpan().CopyTo(vec);
            }
        }
        else
        {
            int colbasisdim = NumRows;
            var y = new DSVectorBase<R>(colbasisdim);

            // create VectorBase<R> from input values
            var x = new VectorBase<R>(colbasisdim, vec);

            var bind = new int[colbasisdim];
            int index;

            // get ordering of column basis matrix
            GetBasisInd(bind);

            // temporarily create the column basis and multiply every column with x
            for (int i = 0; i < colbasisdim; ++i)
            {
                // get vector corresponding to requested index i
                index = bind[i];

                // r corresponds to a row vector
                if (index < 0)
                {
                    // transform index to actual row index
                    index = -index - 1;

                    // should be a valid row index and in the column basis matrix, i.e., not basic w.r.t. row
                    // representation
                    Debug.Assert(index >= 0);
                    Debug.Assert(index < NumRows);
                    Debug.Assert(!_solver.IsRowBasic(index));

                    y.Add(i, x * new UnitVectorBase<R>(index));
                }
                // r corresponds to a column vector
                else
                {
                    // should be a valid column index and in the column basis matrix, i.e., not basic w.r.t. row
                    // representation
                    Debug.Assert(index < NumCols);
                    Debug.Assert(!_solver.IsColBasic(index));

                    if (unscale && _solver.IsScaled)
                    {
                        var col = new DSVectorBase<R>();
                        _solver.GetColVectorUnscaled(index, col);
                        y.Add(i, x * col);
                    }
                    else
                        y.Add(i, x * _solver.ColVector(index));
                }
            }

            x.Assign(y);
            x.AsSpan().CopyTo(vec);
        }

        return true;
    }

    /// <summary>compute rational basis inverse; returns true on success</summary>
    public bool ComputeBasisInverseRational()
    {
        if (!HasBasis)
        {
            _rationalLUSolver.Clear();
            Debug.Assert(_rationalLUSolver.Status() == SLinSolverStatus.Unloaded);
            return false;
        }

        if (_rationalLUSolver.Status() == SLinSolverStatus.Unloaded
            || _rationalLUSolver.Status() == SLinSolverStatus.Time)
        {
            _rationalLUSolverBind.ReSize(NumRowsRational());
            GetBasisInd(_rationalLUSolverBind.AsSpan());
            ComputeBasisInverseRationalInternal();
        }

        return _rationalLUSolver.Status() == SLinSolverStatus.OK;
    }

    /// <summary>gets an array of indices for the columns of the rational basis matrix; bind[i] &gt;= 0 means that the
    /// i-th column of the basis matrix contains variable bind[i]; bind[i] &lt; 0 means that the i-th column of the
    /// basis matrix contains the slack variable for row -bind[i]-1; performs rational factorization if not available;
    /// returns true on success</summary>
    public bool GetBasisIndRational(DataArray<int> bind)
    {
        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            ComputeBasisInverseRational();

        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            return false;

        bind.Assign(_rationalLUSolverBind);
        Debug.Assert(bind.Size == NumRowsRational());
        return true;
    }

    /// <summary>computes row r of basis inverse; performs rational factorization if not available; returns true on
    /// success</summary>
    public bool GetBasisInverseRowRational(int r, SSVectorBase<Rational> vec)
    {
        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            ComputeBasisInverseRational();

        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            return false;

        try
        {
            vec.ReDim(NumRowsRational());
            _rationalLUSolver.SolveLeft(vec, UnitVectorRational(r));
        }
        catch (SPxException e)
        {
            spxout.Info1($"Caught exception <{e.Message}> while computing rational basis inverse row.\n");
            return false;
        }

        return true;
    }

    /// <summary>computes column c of basis inverse; performs rational factorization if not available; returns true on
    /// success</summary>
    public bool GetBasisInverseColRational(int c, SSVectorBase<Rational> vec)
    {
        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            ComputeBasisInverseRational();

        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            return false;

        try
        {
            vec.ReDim(NumRowsRational());
            _rationalLUSolver.SolveRight(vec, UnitVectorRational(c));
        }
        catch (SPxException e)
        {
            spxout.Info1($"Caught exception <{e.Message}> while computing rational basis inverse column.\n");
            return false;
        }

        return true;
    }

    /// <summary>computes solution of basis matrix B * sol = rhs; performs rational factorization if not available;
    /// returns true on success</summary>
    public bool GetBasisInverseTimesVecRational(SVectorBase<Rational> rhs, SSVectorBase<Rational> sol)
    {
        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            ComputeBasisInverseRational();

        if (_rationalLUSolver.Status() != SLinSolverStatus.OK)
            return false;

        try
        {
            sol.ReDim(NumRowsRational());
            _rationalLUSolver.SolveRight(sol, rhs);
        }
        catch (SPxException e)
        {
            spxout.Info1($"Caught exception <{e.Message}> during right solve with rational basis inverse.\n");
            return false;
        }

        return true;
    }

    /// <summary>sets starting basis via arrays of statuses</summary>
    public void SetBasis(ReadOnlySpan<VarStatus> rows, ReadOnlySpan<VarStatus> cols)
    {
        _rationalLUSolver.Clear();

        if (_isRealLPLoaded)
        {
            Debug.Assert(NumRows == _solver.NRows);
            Debug.Assert(NumCols == _solver.NCols);

            _solver.SetBasis(rows, cols);
            _hasBasis = _solver.Basis.Status > SPxBasisStatus.NoProblem;
        }
        else
        {
            _basisStatusRows.ReSize(NumRows);
            _basisStatusCols.ReSize(NumCols);

            for (int i = NumRows - 1; i >= 0; i--)
                _basisStatusRows[i] = rows[i];

            for (int j = NumCols - 1; j >= 0; j--)
                _basisStatusCols[j] = cols[j];

            _hasBasis = true;
        }
    }

    /// <summary>clears starting basis</summary>
    public void ClearBasis()
    {
        _solver.ReLoad();
        _status = _solver.Status();
        _hasBasis = false;
        _rationalLUSolver.Clear();
    }
}
