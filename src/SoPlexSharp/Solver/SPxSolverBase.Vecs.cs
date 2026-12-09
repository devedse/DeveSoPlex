// Port of spxvecs.hpp (SoPlex 9.0.0): computation of the simplex vectors.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    /// <summary>
    /// Compute the right hand side of the feasibility vector (all non basic variables at their bounds).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ComputeFrhs()
    {
        if (Rep == Representation.Column)
        {
            _theFrhs.Clear();

            if (Type == SimplexType.Leave)
            {
                ComputeFrhsXtra();

                BasisDesc ds = _basis.Desc;

                for (int i = 0; i < NRows; i++)
                {
                    R x;
                    DescStatus stat = ds.RowStatus(i);

                    if (!IsBasic(stat))
                    {
                        switch (stat)
                        {
                            // columnwise cases:
                            case DescStatus.PFree:
                                continue;

                            case DescStatus.PFixed:
                                Debug.Assert(Spx.EQ(Lhs(i), Rhs(i), Num<R>.From(Epsilon())));
                                x = Rhs(i);
                                break;

                            case DescStatus.POnUpper:
                                x = Rhs(i);
                                break;

                            case DescStatus.POnLower:
                                x = Lhs(i);
                                break;

                            default:
                                Console.Error.WriteLine("ESVECS01 ERROR: inconsistent basis must not happen!");
                                throw new SPxInternalCodeException("XSVECS01 This should never happen.");
                        }

                        Debug.Assert(x < Num<R>.Infinity);
                        Debug.Assert(x > Num<R>.MinusInfinity);
                        _theFrhs[i] += x; // slack !
                    }
                }
            }
            else
            {
                ComputeFrhs1(_theUbound, _theLbound);
                ComputeFrhs2(_theCoUbound, _theCoLbound);
            }
        }
        else
        {
            Debug.Assert(Rep == Representation.Row);

            if (Type == SimplexType.Enter)
            {
                _theFrhs.Clear();
                ComputeFrhs1(_theUbound, _theLbound);
                ComputeFrhs2(_theCoUbound, _theCoLbound);
                _theFrhs.PlusAssign(MaxObj());
            }
            else
            {
                // TK 30.08.2016 this is a hack that eliminates numerical difficulties in the leaving algorithm:
                _theFrhs.Assign(MaxObj());
                BasisDesc ds = _basis.Desc;

                for (int i = 0; i < NRows; ++i)
                {
                    DescStatus stat = ds.RowStatus(i);

                    if (!IsBasic(stat))
                    {
                        R x;

                        switch (stat)
                        {
                            case DescStatus.DFree:
                                continue;

                            case DescStatus.DOnUpper:
                            case DescStatus.DOnLower:
                            case DescStatus.DOnBoth:
                                x = MaxRowObj(i);
                                break;

                            default:
                                Debug.Assert(Lhs(i) <= Num<R>.MinusInfinity && Rhs(i) >= Num<R>.Infinity);
                                x = R.Zero;
                                break;
                        }

                        Debug.Assert(x < Num<R>.Infinity);
                        Debug.Assert(x > Num<R>.MinusInfinity);

                        if (x != R.Zero)
                            _theFrhs.MultAdd(x, Vector(i));
                    }
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeFrhsXtra()
    {
        Debug.Assert(Rep == Representation.Column);
        Debug.Assert(Type == SimplexType.Leave);

        BasisDesc ds = _basis.Desc;

        for (int i = 0; i < NCols; ++i)
        {
            DescStatus stat = ds.ColStatus(i);

            if (!IsBasic(stat))
            {
                R x;

                switch (stat)
                {
                    // columnwise cases:
                    case DescStatus.PFree:
                        continue;

                    case DescStatus.PFixed:
                        Debug.Assert(Spx.EQ(Lower(i), Upper(i), Num<R>.From(Epsilon())));
                        x = Upper(i);
                        break;

                    case DescStatus.POnUpper:
                        x = Upper(i);
                        break;

                    case DescStatus.POnLower:
                        x = Lower(i);
                        break;

                    default:
                        Console.Error.WriteLine("ESVECS02 ERROR: inconsistent basis must not happen!");
                        throw new SPxInternalCodeException("XSVECS02 This should never happen.");
                }

                Debug.Assert(x < Num<R>.Infinity);
                Debug.Assert(x > Num<R>.MinusInfinity);

                if (x != R.Zero)
                    _theFrhs.MultAdd(-x, Vector(i));
            }
        }
    }

    /// <summary>
    /// This methods subtracts A_N x_N or pi_N^T A_N from theFrhs as specified by the Status of all nonbasic
    /// variables. The values of x_N or pi_N are taken from the passed arrays.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeFrhs1(VectorBase<R> ufb, VectorBase<R> lfb)
    {
        BasisDesc ds = _basis.Desc;
        int coDim = CoDim();

        for (int i = 0; i < coDim; ++i)
        {
            DescStatus stat = ds.Status(i);

            if (!IsBasic(stat))
            {
                R x;

                switch (stat)
                {
                    case DescStatus.DFree:
                    case DescStatus.DUndefined:
                    case DescStatus.PFree:
                        continue;

                    case DescStatus.POnUpper:
                    case DescStatus.DOnUpper:
                        x = ufb[i];
                        break;

                    case DescStatus.POnLower:
                    case DescStatus.DOnLower:
                        x = lfb[i];
                        break;

                    case DescStatus.PFixed:
                        Debug.Assert(Spx.EQ(lfb[i], ufb[i], Num<R>.From(Epsilon())));
                        x = lfb[i];
                        break;

                    case DescStatus.DOnBoth:
                        x = lfb[i];
                        break;

                    default:
                        Console.Error.WriteLine("ESVECS03 ERROR: inconsistent basis must not happen!");
                        throw new SPxInternalCodeException("XSVECS04 This should never happen.");
                }

                Debug.Assert(x < Num<R>.Infinity);
                Debug.Assert(x > Num<R>.MinusInfinity);

                if (x != R.Zero)
                    _theFrhs.MultAdd(-x, Vector(i));
            }
        }
    }

    /// <summary>
    /// This methods subtracts A_N x_N or pi_N^T A_N from theFrhs as specified by the Status of all nonbasic
    /// variables. The values of x_N or pi_N are taken from the passed arrays.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeFrhs2(VectorBase<R> coufb, VectorBase<R> colfb)
    {
        BasisDesc ds = _basis.Desc;
        int dim = Dim();

        for (int i = 0; i < dim; ++i)
        {
            DescStatus stat = ds.CoStatus(i);

            if (!IsBasic(stat))
            {
                R x;

                switch (stat)
                {
                    case DescStatus.DFree:
                    case DescStatus.DUndefined:
                    case DescStatus.PFree:
                        continue;

                    case DescStatus.POnLower: // negative slack bounds!
                    case DescStatus.DOnUpper:
                        x = coufb[i];
                        break;

                    case DescStatus.POnUpper: // negative slack bounds!
                    case DescStatus.DOnLower:
                        x = colfb[i];
                        break;

                    case DescStatus.PFixed:
                    case DescStatus.DOnBoth:
                        if (colfb[i] != coufb[i])
                        {
                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                            {
                                spxout.Out.Write("WSVECS04 Frhs2[").Write(i).Write("]: ").Write((int)stat).Write(" ")
                                    .Write(colfb[i]).Write(" ").Write(coufb[i]).Write(" shouldn't be").Endl();
                                spxout.End(old);
                            }

                            R eps = Num<R>.From(Epsilon());

                            if (Spx.IsZero(colfb[i], eps) || Spx.IsZero(coufb[i], eps))
                                colfb[i] = coufb[i] = R.Zero;
                            else
                            {
                                R mid = (colfb[i] + coufb[i]) / Num<R>.From(2.0);
                                colfb[i] = coufb[i] = mid;
                            }
                        }

                        Debug.Assert(Spx.EQ(colfb[i], coufb[i], Num<R>.From(Epsilon())));
                        x = colfb[i];
                        break;

                    default:
                        Console.Error.WriteLine("ESVECS05 ERROR: inconsistent basis must not happen!");
                        throw new SPxInternalCodeException("XSVECS05 This should never happen.");
                }

                Debug.Assert(x < Num<R>.Infinity);
                Debug.Assert(x > Num<R>.MinusInfinity);

                _theFrhs[i] -= x; // This is a slack, so no need to multiply a vector.
            }
        }
    }

    protected void ComputeEnterCoPrhs4Row(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxRowId);
        Debug.Assert(Number(new SPxRowId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.RowStatus(n))
        {
            // rowwise representation:
            case DescStatus.PFixed:
                Debug.Assert(Lhs(n) > Num<R>.MinusInfinity);
                Debug.Assert(Spx.EQ(Rhs(n), Lhs(n), Num<R>.From(Epsilon())));
                goto case DescStatus.POnUpper;

            case DescStatus.POnUpper:
                Debug.Assert(Rep == Representation.Row);
                Debug.Assert(Rhs(n) < Num<R>.Infinity);
                _theCoPrhs[i] = Rhs(n);
                break;

            case DescStatus.POnLower:
                Debug.Assert(Rep == Representation.Row);
                Debug.Assert(Lhs(n) > Num<R>.MinusInfinity);
                _theCoPrhs[i] = Lhs(n);
                break;

            // columnwise representation:
            // slacks must be left 0!
            default:
                _theCoPrhs[i] = MaxRowObj(n);
                break;
        }
    }

    protected void ComputeEnterCoPrhs4Col(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxColId);
        Debug.Assert(Number(new SPxColId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.ColStatus(n))
        {
            // rowwise representation:
            case DescStatus.PFixed:
                Debug.Assert(Spx.EQ(Upper(n), Lower(n), Num<R>.From(Epsilon())));
                Debug.Assert(Lower(n) > Num<R>.MinusInfinity);
                goto case DescStatus.POnUpper;

            case DescStatus.POnUpper:
                Debug.Assert(Rep == Representation.Row);
                Debug.Assert(Upper(n) < Num<R>.Infinity);
                _theCoPrhs[i] = Upper(n);
                break;

            case DescStatus.POnLower:
                Debug.Assert(Rep == Representation.Row);
                Debug.Assert(Lower(n) > Num<R>.MinusInfinity);
                _theCoPrhs[i] = Lower(n);
                break;

            // columnwise representation:
            case DescStatus.DUndefined:
            case DescStatus.DOnBoth:
            case DescStatus.DOnUpper:
            case DescStatus.DOnLower:
            case DescStatus.DFree:
                Debug.Assert(Rep == Representation.Column);
                _theCoPrhs[i] = MaxObj(n);
                break;

            default: // variable left 0
                _theCoPrhs[i] = R.Zero;
                break;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ComputeEnterCoPrhs()
    {
        Debug.Assert(Type == SimplexType.Enter);

        for (int i = Dim() - 1; i >= 0; --i)
        {
            SPxId lId = _basis.BaseId(i);

            if (lId.IsSPxRowId)
                ComputeEnterCoPrhs4Row(i, Number(new SPxRowId(lId)));
            else
                ComputeEnterCoPrhs4Col(i, Number(new SPxColId(lId)));
        }
    }

    protected void ComputeLeaveCoPrhs4Row(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxRowId);
        Debug.Assert(Number(new SPxRowId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.RowStatus(n))
        {
            case DescStatus.DOnBoth:
            case DescStatus.PFixed:
                Debug.Assert(_theLRbound[n] > Num<R>.MinusInfinity);
                Debug.Assert(Spx.EQ(_theURbound[n], _theLRbound[n], Num<R>.From(Epsilon())));
                goto case DescStatus.POnUpper;

            case DescStatus.DOnUpper:
            case DescStatus.POnUpper:
                Debug.Assert(_theURbound[n] < Num<R>.Infinity);
                _theCoPrhs[i] = _theURbound[n];
                break;

            case DescStatus.DOnLower:
            case DescStatus.POnLower:
                Debug.Assert(_theLRbound[n] > Num<R>.MinusInfinity);
                _theCoPrhs[i] = _theLRbound[n];
                break;

            default:
                _theCoPrhs[i] = MaxRowObj(n);
                break;
        }
    }

    protected void ComputeLeaveCoPrhs4Col(int i, int n)
    {
        Debug.Assert(_basis.BaseId(i).IsSPxColId);
        Debug.Assert(Number(new SPxColId(_basis.BaseId(i))) == n);

        switch (_basis.Desc.ColStatus(n))
        {
            case DescStatus.DUndefined:
            case DescStatus.DOnBoth:
            case DescStatus.PFixed:
                Debug.Assert(_theLCbound[n] > Num<R>.MinusInfinity);
                Debug.Assert(Spx.EQ(_theUCbound[n], _theLCbound[n], Num<R>.From(Epsilon())));
                goto case DescStatus.POnUpper;

            case DescStatus.DOnLower:
            case DescStatus.POnUpper:
                Debug.Assert(_theUCbound[n] < Num<R>.Infinity);
                _theCoPrhs[i] = _theUCbound[n];
                break;

            case DescStatus.DOnUpper:
            case DescStatus.POnLower:
                Debug.Assert(_theLCbound[n] > Num<R>.MinusInfinity);
                _theCoPrhs[i] = _theLCbound[n];
                break;

            default:
                _theCoPrhs[i] = MaxObj(n);
                break;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ComputeLeaveCoPrhs()
    {
        Debug.Assert(Type == SimplexType.Leave);

        for (int i = Dim() - 1; i >= 0; --i)
        {
            SPxId lId = _basis.BaseId(i);

            if (lId.IsSPxRowId)
                ComputeLeaveCoPrhs4Row(i, Number(new SPxRowId(lId)));
            else
                ComputeLeaveCoPrhs4Col(i, Number(new SPxColId(lId)));
        }
    }

    /// <summary>Compute the pricing vector pVec = A^T coPvec.</summary>
    public void ComputePvec()
    {
        for (int i = CoDim() - 1; i >= 0; --i)
            _thePvec[i] = Vector(i) * _theCoPvec;
    }

    /// <summary>compute <c>pVec.delta()</c> from <c>coPvec.delta()</c>.</summary>
    public void SetupPupdate()
    {
        SSVectorBase<R> p = _thePvec.Delta;
        SSVectorBase<R> c = _theCoPvec.Delta;

        if (c.IsSetup())
        {
            if (c.Size < 0.95 * _theCoPvec.Dim)
            {
                p.Assign2product4setup(_thecovectors, c, MultTimeSparse, MultTimeFull, ref MultSparseCalls, ref MultFullCalls);
            }
            else
            {
                MultTimeColwise.Start();
                p.Assign2product(c, _thevectors);
                MultTimeColwise.Stop();
                ++MultColwiseCalls;
            }
        }
        else
        {
            MultTimeUnsetup.Start();
            p.Assign2productAndSetup(_thecovectors, c);
            MultTimeUnsetup.Stop();
            ++MultUnsetupCalls;
        }

        p.Setup();
    }

    public void DoPupdate()
    {
        _theCoPvec.Update();

        if (Pricing == Pricing.Full)
            _thePvec.Update();
    }
}
