// Port of spxbounds.hpp and spxquality.hpp (SoPlex 9.0.0): setup of feasibility bounds, quality checks.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    // ------------------------------------------------------------------------------------------------------------
    // spxbounds.hpp
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// setup feasibility bounds for entering algorithm (primal bounds, depending on representation).
    /// </summary>
    public void SetPrimalBounds()
    {
        _theUCbound.Assign(Upper());
        _theLCbound.Assign(Lower());

        if (Rep == Representation.Row)
        {
            _theURbound.Assign(Rhs());
            _theLRbound.Assign(Lhs());
        }
        else
        {
            _theURbound.Assign(Lhs());
            _theLRbound.Assign(Rhs());
            _theURbound.MulAssign(Num<R>.MinusOne);
            _theLRbound.MulAssign(Num<R>.MinusOne);
        }
    }

    /// <summary>
    /// Within the dual bounds, a basic status (dual feasibility) means nonbasic primal and vice versa: the
    /// dual bound is cleared depending on the status.
    /// </summary>
    private static void ClearDualBounds(DescStatus stat, ref R upp, ref R lw)
    {
        switch (stat)
        {
            case DescStatus.PFixed: // P_ON_UPPER + P_ON_LOWER
            case DescStatus.DFree:
                upp = Num<R>.Infinity;
                lw = Num<R>.MinusInfinity;
                break;

            case DescStatus.POnUpper:
            case DescStatus.DOnLower:
                upp = Num<R>.Infinity;
                break;

            case DescStatus.POnLower:
            case DescStatus.DOnUpper:
                lw = Num<R>.MinusInfinity;
                break;

            default:
                break;
        }
    }

    /// <summary>setup feasibility bounds for dual in column representation.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void SetDualColBounds()
    {
        Debug.Assert(Rep == Representation.Column);

        BasisDesc ds = _basis.Desc;
        int i;

        for (i = 0; i < NRows; ++i)
        {
            _theURbound[i] = MaxRowObj(i);
            _theLRbound[i] = MaxRowObj(i);

            ClearDualBounds(ds.RowStatus(i), ref _theURbound[i], ref _theLRbound[i]);
        }

        for (i = 0; i < NCols; ++i)
        {
            _theUCbound[i] = -MaxObj(i);
            _theLCbound[i] = -MaxObj(i);

            // exchanged ...                 due to definition of slacks!
            ClearDualBounds(ds.ColStatus(i), ref _theLCbound[i], ref _theUCbound[i]);

            _theUCbound[i] *= Num<R>.MinusOne;
            _theLCbound[i] *= Num<R>.MinusOne;
        }
    }

    /// <summary>setup feasibility bounds for dual in row representation.</summary>
    public void SetDualRowBounds()
    {
        Debug.Assert(Rep == Representation.Row);

        int i;

        for (i = 0; i < NRows; ++i)
        {
            _theURbound[i] = R.Zero;
            _theLRbound[i] = R.Zero;

            ClearDualBounds(_basis.DualRowStatus(i), ref _theURbound[i], ref _theLRbound[i]);
        }

        for (i = 0; i < NCols; ++i)
        {
            _theUCbound[i] = R.Zero;
            _theLCbound[i] = R.Zero;

            ClearDualBounds(_basis.DualColStatus(i), ref _theUCbound[i], ref _theLCbound[i]);
        }
    }

    /// <summary>
    /// This sets up the bounds for basic variables for entering simplex algorithms.
    /// It requires, that all upper lower feasibility bounds have allready been setup.
    /// </summary>
    protected void SetEnterBound4Row(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxRowId);
        Debug.Assert(Number(new SPxRowId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.RowStatus(n))
        {
            case DescStatus.POnLower:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = _theURbound[n];
                break;

            case DescStatus.POnUpper:
                _theLBbound[i] = _theLRbound[n];
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFixed:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = Num<R>.Infinity;
                break;

            default:
                _theUBbound[i] = _theURbound[n];
                _theLBbound[i] = _theLRbound[n];
                break;
        }
    }

    protected void SetEnterBound4Col(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxColId);
        Debug.Assert(Number(new SPxColId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.ColStatus(n))
        {
            case DescStatus.POnLower:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = _theUCbound[n];
                break;

            case DescStatus.POnUpper:
                _theLBbound[i] = _theLCbound[n];
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFixed:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = Num<R>.Infinity;
                break;

            default:
                _theUBbound[i] = _theUCbound[n];
                _theLBbound[i] = _theLCbound[n];
                break;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void SetEnterBounds()
    {
        for (int i = 0; i < Dim(); ++i)
        {
            SPxId baseId = _basis.BaseId(i);

            if (baseId.IsSPxRowId)
                SetEnterBound4Row(i, Number(new SPxRowId(baseId)));
            else
                SetEnterBound4Col(i, Number(new SPxColId(baseId)));
        }
    }

    /// <summary>
    /// This sets up the bounds for basic variables for leaving simplex algorithms. While basic variables
    /// may move freely in the entering simplex algorithm, they are restricted to their feasibility bounds
    /// in the leaving one.
    /// </summary>
    protected void SetLeaveBound4Row(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxRowId);
        Debug.Assert(Number(new SPxRowId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.RowStatus(n))
        {
            case DescStatus.POnLower:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = -MaxRowObj(n);
                break;

            case DescStatus.POnUpper:
                _theLBbound[i] = -MaxRowObj(n);
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFixed: // P_ON_UPPER + P_ON_LOWER
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFree:
                _theLBbound[i] = -MaxRowObj(n);
                _theUBbound[i] = -MaxRowObj(n);
                break;

            default:
                Debug.Assert(Rep == Representation.Column);
                _theLBbound[i] = -Rhs(n); // slacks !
                _theUBbound[i] = -Lhs(n); // slacks !
                break;
        }
    }

    protected void SetLeaveBound4Col(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxColId);
        Debug.Assert(Number(new SPxColId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.ColStatus(n))
        {
            case DescStatus.POnLower:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = R.Zero;
                break;

            case DescStatus.POnUpper:
                _theLBbound[i] = R.Zero;
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFixed:
                _theLBbound[i] = Num<R>.MinusInfinity;
                _theUBbound[i] = Num<R>.Infinity;
                break;

            case DescStatus.PFree:
                _theLBbound[i] = _theUBbound[i] = R.Zero;
                break;

            default:
                _theUBbound[i] = Upper(n);
                _theLBbound[i] = Lower(n);
                break;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void SetLeaveBounds()
    {
        for (int i = 0; i < Dim(); ++i)
        {
            SPxId baseId = _basis.BaseId(i);

            if (baseId.IsSPxRowId)
                SetLeaveBound4Row(i, Number(new SPxRowId(baseId)));
            else
                SetLeaveBound4Col(i, Number(new SPxColId(baseId)));
        }
    }

    /// <summary>tests whether the current (primal or dual) vectors respect their bounds (debugging only).</summary>
    public void TestBounds()
    {
        if (Type == SimplexType.Enter)
        {
            R violMax = R.CreateTruncating(1 + _basis._iterCount) * EnterTol();
            int nlinesprinted = 0;
            int m = Dim();

            for (int i = 0; i < m; ++i)
            {
                // Minor bound violations happen frequently, so print these warnings only with verbose level INFO2
                // and higher.
                if (_theFvec[i] > _theUBbound[i] + violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND01 Invalid upper enter bound ").Write(i)
                            .Write(" Fvec: ").Write(_theFvec[i])
                            .Write(" UBbound: ").Write(_theUBbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_theFvec[i] - _theUBbound[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (_theFvec[i] < _theLBbound[i] - violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND02 Invalid lower enter bound ").Write(i)
                            .Write(" Fvec: ").Write(_theFvec[i])
                            .Write(" LBbound: ").Write(_theLBbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_theLBbound[i] - _theFvec[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (nlinesprinted >= 3)
                {
                    spxout?.Msg(SPxOut.Verbosity.Info2, "WBOUND10 suppressing further warnings of type WBOUND{01,02} in this round\n");
                    break;
                }
            }
        }
        else
        {
            R violMax = R.CreateTruncating(1 + _basis._iterCount) * LeaveTol();
            int nlinesprinted = 0;
            int m = Dim();
            int n = CoDim();

            for (int i = 0; i < m; ++i)
            {
                if (_theCoPvec[i] > _theCoUbound[i] + violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND03 Invalid upper cobound ").Write(i)
                            .Write(" CoPvec: ").Write(_theCoPvec[i])
                            .Write(" CoUbound: ").Write(_theCoUbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_theCoPvec[i] - _theCoUbound[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (_theCoPvec[i] < _theCoLbound[i] - violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND04 Invalid lower cobound ").Write(i)
                            .Write(" CoPvec: ").Write(_theCoPvec[i])
                            .Write(" CoLbound: ").Write(_theCoLbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_theCoLbound[i] - _theCoPvec[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (nlinesprinted >= 3)
                {
                    spxout?.Msg(SPxOut.Verbosity.Info2, "WBOUND11 suppressing further warnings of type WBOUND{03,04} in this round\n");
                    break;
                }
            }

            nlinesprinted = 0;

            for (int i = 0; i < n; ++i)
            {
                if (_thePvec[i] > _theUbound[i] + violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND05 Invalid upper bound ").Write(i)
                            .Write(" Pvec: ").Write(_thePvec[i])
                            .Write(" Ubound: ").Write(_theUbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_thePvec[i] - _theUbound[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (_thePvec[i] < _theLbound[i] - violMax)
                {
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                    {
                        spxout.Out.Write("WBOUND06 Invalid lower bound ").Write(i)
                            .Write(" Pvec: ").Write(_thePvec[i])
                            .Write(" Lbound: ").Write(_theLbound[i])
                            .Write(" tolerance: ").Write(violMax)
                            .Write(" violation: ").Write(_theLbound[i] - _thePvec[i]).Endl();
                        spxout.End(old);
                    }

                    nlinesprinted++;
                }

                if (nlinesprinted >= 3)
                {
                    spxout?.Msg(SPxOut.Verbosity.Info2, "WBOUND12 suppressing further warnings of type WBOUND{05,06} in this round\n");
                    break;
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------------
    // spxquality.hpp
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>maximal and sum of constraint violations of the current primal solution.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void QualConstraintViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        var solu = new VectorBase<R>(NCols);

        GetPrimalSol(solu);

        for (int row = 0; row < NRows; ++row)
        {
            SVectorBase<R> rowvec = RowVector(row);

            R val = R.Zero;

            for (int col = 0; col < rowvec.Size; ++col)
                val += rowvec.Value(col) * solu[rowvec.Index(col)];

            R viol = R.Zero;

            Debug.Assert(Lhs(row) <= Rhs(row) + Num<R>.From(1e-9));

            if (val < Lhs(row))
                viol = R.Abs(val - Lhs(row));
            else if (val > Rhs(row))
                viol = R.Abs(val - Rhs(row));

            if (viol > maxviol)
                maxviol = viol;

            sumviol += viol;
        }
    }

    /// <summary>maximal and sum of bound violations of the current primal solution.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void QualBoundViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        var solu = new VectorBase<R>(NCols);

        GetPrimalSol(solu);

        for (int col = 0; col < NCols; ++col)
        {
            Debug.Assert(Lower(col) <= Upper(col) + Num<R>.From(1e-9));

            R viol = R.Zero;

            if (solu[col] < Lower(col))
                viol = R.Abs(solu[col] - Lower(col));
            else if (solu[col] > Upper(col))
                viol = R.Abs(solu[col] - Upper(col));

            if (viol > maxviol)
                maxviol = viol;

            sumviol += viol;
        }
    }

    /// <summary>maximal and sum of slack violations.</summary>
    public virtual void QualSlackViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        var solu = new VectorBase<R>(NCols);
        var slacks = new VectorBase<R>(NRows);

        GetPrimalSol(solu);
        GetSlacks(slacks);

        for (int row = 0; row < NRows; ++row)
        {
            SVectorBase<R> rowvec = RowVector(row);

            R val = R.Zero;

            for (int col = 0; col < rowvec.Size; ++col)
                val += rowvec.Value(col) * solu[rowvec.Index(col)];

            R viol = R.Abs(val - slacks[row]);

            if (viol > maxviol)
                maxviol = viol;

            sumviol += viol;
        }
    }

    /// <summary>maximal and sum of reduced cost violations.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void QualRedCostViolation(out R maxviol, out R sumviol)
    {
        maxviol = R.Zero;
        sumviol = R.Zero;

        int i;

        // TODO:   y = c_B * B^-1  => coSolve(y, c_B)
        //         redcost = c_N - yA_N
        // solve system "x = e_i^T * B^-1" to get i'th row of B^-1
        // VectorBase<R> y( this->nRows() );
        // this->basis().coSolve( x, spx->unitVector( i ) );
        // VectorBase<R> rdcost( this->nCols() );
        if (Type == SimplexType.Enter)
        {
            for (i = 0; i < Dim(); ++i)
            {
                R x = CoTest()[i];

                if (x < R.Zero)
                {
                    sumviol -= x;

                    if (x < maxviol)
                        maxviol = x;
                }
            }

            for (i = 0; i < CoDim(); ++i)
            {
                R x = Test()[i];

                if (x < R.Zero)
                {
                    sumviol -= x;

                    if (x < maxviol)
                        maxviol = x;
                }
            }
        }
        else
        {
            Debug.Assert(Type == SimplexType.Leave);

            for (i = 0; i < Dim(); ++i)
            {
                R x = FTest()[i];

                if (x < R.Zero)
                {
                    sumviol -= x;

                    if (x < maxviol)
                        maxviol = x;
                }
            }
        }

        maxviol = -maxviol;
    }
}
