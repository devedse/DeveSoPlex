// Port of spxshift.hpp (SoPlex 9.0.0): shifting and perturbation of bounds.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private R RandomBetween(R minrandom, R maxrandom)
        => Num<R>.From(Random.Next(Num<R>.ToDouble(minrandom), Num<R>.ToDouble(maxrandom)));

    /// <summary>Perform initial shifting to optain an feasible or pricable basis (entering algorithm).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ShiftFvec()
    {
        /* the allowed tolerance is (rep() == COLUMN) ? feastol() : opttol() because theFvec is the primal
         * vector in COLUMN and the dual vector in ROW representation; this is equivalent to entertol()
         */
        R minrandom = Num<R>.From(10.0) * EnterTol();
        R maxrandom = Num<R>.From(100.0) * EnterTol();
        R allow = EnterTol() - Num<R>.From(Epsilon());

        Debug.Assert(Type == SimplexType.Enter);
        Debug.Assert(allow > R.Zero);

        for (int i = Dim() - 1; i >= 0; --i)
        {
            if (_theUBbound[i] + allow < _theFvec[i])
            {
                if (_theUBbound[i] != _theLBbound[i])
                {
                    // since minrandom is the minimum allowed shift, we do not need to subtract allow
                    ShiftUBbound(i, _theFvec[i] + RandomBetween(minrandom, maxrandom));
                }
                else
                {
                    ShiftUBbound(i, _theFvec[i]);
                    _theLBbound[i] = _theUBbound[i];
                }
            }
            else if (_theFvec[i] < _theLBbound[i] - allow)
            {
                if (_theUBbound[i] != _theLBbound[i])
                    ShiftLBbound(i, _theFvec[i] - RandomBetween(minrandom, maxrandom));
                else
                {
                    ShiftLBbound(i, _theFvec[i]);
                    _theUBbound[i] = _theLBbound[i];
                }
            }
        }

#if DEBUG
        TestBounds();
#endif
    }

    /// <summary>Perform initial shifting to optain an feasible or pricable basis (leaving algorithm).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ShiftPvec()
    {
        /* the allowed tolerance is (rep() == ROW) ? feastol() : opttol() because thePvec is the primal
         * vector in ROW and the dual vector in COLUMN representation; this is equivalent to leavetol()
         */
        R minrandom = Num<R>.From(10.0) * LeaveTol();
        R maxrandom = Num<R>.From(100.0) * LeaveTol();
        R allow = LeaveTol() - Num<R>.From(Epsilon());
        bool tmp;
        int i;

        Debug.Assert(Type == SimplexType.Leave);
        Debug.Assert(allow > R.Zero);

        for (i = Dim() - 1; i >= 0; --i)
        {
            tmp = !IsBasic(CoId(i));

            if (_theCoUbound[i] + allow <= _theCoPvec[i] && tmp)
            {
                if (_theCoUbound[i] != _theCoLbound[i])
                    ShiftUCbound(i, _theCoPvec[i] + RandomBetween(minrandom, maxrandom));
                else
                {
                    ShiftUCbound(i, _theCoPvec[i]);
                    _theCoLbound[i] = _theCoUbound[i];
                }
            }
            else if (_theCoLbound[i] - allow >= _theCoPvec[i] && tmp)
            {
                if (_theCoUbound[i] != _theCoLbound[i])
                    ShiftLCbound(i, _theCoPvec[i] - RandomBetween(minrandom, maxrandom));
                else
                {
                    ShiftLCbound(i, _theCoPvec[i]);
                    _theCoUbound[i] = _theCoLbound[i];
                }
            }
        }

        for (i = CoDim() - 1; i >= 0; --i)
        {
            tmp = !IsBasic(Id(i));

            if (_theUbound[i] + allow <= _thePvec[i] && tmp)
            {
                if (_theUbound[i] != _theLbound[i])
                    ShiftUPbound(i, _thePvec[i] + RandomBetween(minrandom, maxrandom));
                else
                {
                    ShiftUPbound(i, _thePvec[i]);
                    _theLbound[i] = _theUbound[i];
                }
            }
            else if (_theLbound[i] - allow >= _thePvec[i] && tmp)
            {
                if (_theUbound[i] != _theLbound[i])
                    ShiftLPbound(i, _thePvec[i] - RandomBetween(minrandom, maxrandom));
                else
                {
                    ShiftLPbound(i, _thePvec[i]);
                    _theUbound[i] = _theLbound[i];
                }
            }
        }

#if DEBUG
        TestBounds();
#endif
    }

    // -----------------------------------------------------------------------------------------------------------
    // Perturbation
    // -----------------------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected void PerturbMin(UpdateVector<R> uvec, VectorBase<R> pLow, VectorBase<R> pUp, R eps, R pDelta,
        int start = 0, int incr = 1)
    {
        Debug.Assert(uvec.Dim == pLow.Dim);
        Debug.Assert(uvec.Dim == pUp.Dim);

        R[] vec = uvec.Values;
        R[] low = pLow.Values;
        R[] up = pUp.Values;
        R minrandom = Num<R>.From(10.0) * pDelta;
        R maxrandom = Num<R>.From(100.0) * pDelta;
        R x, l, u;
        int i;

        if (_fullPerturbation)
        {
            eps = pDelta;

            for (i = uvec.Dim - start - 1; i >= 0; i -= incr)
            {
                u = up[i];
                l = low[i];
                x = vec[i];

                if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && u <= x + eps)
                {
                    up[i] = x + RandomBetween(minrandom, maxrandom);
                    _theShift += up[i] - u;
                }

                if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && l >= x - eps)
                {
                    low[i] = x - RandomBetween(minrandom, maxrandom);
                    _theShift -= low[i] - l;
                }
            }
        }
        else
        {
            R[] upd = uvec.Delta.Values;
            IdxSet idx = uvec.Delta.Indices;

            for (int j = uvec.Delta.Size - start - 1; j >= 0; j -= incr)
            {
                i = idx.Index(j);
                x = upd[i];
                u = up[i];
                l = low[i];

                // do not permute these bounds! c.f. with computeFrhs2() in spxvecs.cpp
                if (_basis.DualStatus(_basis.BaseId(i)) == DescStatus.DOnBoth)
                    continue;

                if (x < -eps)
                {
                    if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && vec[i] >= u - eps)
                    {
                        up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                        _theShift += up[i] - u;
                    }
                }
                else if (x > eps)
                {
                    if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && vec[i] <= l + eps)
                    {
                        low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                        _theShift -= low[i] - l;
                    }
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected void PerturbMax(UpdateVector<R> uvec, VectorBase<R> pLow, VectorBase<R> pUp, R eps, R pDelta,
        int start = 0, int incr = 1)
    {
        Debug.Assert(uvec.Dim == pLow.Dim);
        Debug.Assert(uvec.Dim == pUp.Dim);

        R[] vec = uvec.Values;
        R[] low = pLow.Values;
        R[] up = pUp.Values;
        R minrandom = Num<R>.From(10.0) * pDelta;
        R maxrandom = Num<R>.From(100.0) * pDelta;
        R x, l, u;
        int i;

        if (_fullPerturbation)
        {
            eps = pDelta;

            for (i = uvec.Dim - start - 1; i >= 0; i -= incr)
            {
                u = up[i];
                l = low[i];
                x = vec[i];

                if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && u <= x + eps)
                {
                    up[i] = x + RandomBetween(minrandom, maxrandom);
                    _theShift += up[i] - u;
                }

                if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && l >= x - eps)
                {
                    low[i] = x - RandomBetween(minrandom, maxrandom);
                    _theShift -= low[i] - l;
                }
            }
        }
        else
        {
            R[] upd = uvec.Delta.Values;
            IdxSet idx = uvec.Delta.Indices;

            for (int j = uvec.Delta.Size - start - 1; j >= 0; j -= incr)
            {
                i = idx.Index(j);
                x = upd[i];
                u = up[i];
                l = low[i];

                // do not permute these bounds! c.f. computeFrhs2() in spxvecs.cpp
                if (_basis.DualStatus(_basis.BaseId(i)) == DescStatus.DOnBoth)
                    continue;

                if (x > eps)
                {
                    if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && vec[i] >= u - eps)
                    {
                        up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                        _theShift += up[i] - u;
                    }
                }
                else if (x < -eps)
                {
                    if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && vec[i] <= l + eps)
                    {
                        low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                        _theShift -= low[i] - l;
                    }
                }
            }
        }
    }

    /// <summary>perturb basis bounds (entering, minimizing).</summary>
    public void PerturbMinEnter()
    {
        FVec().Delta.Setup();
        PerturbMin(FVec(), LbBound(), UbBound(), Num<R>.From(Epsilon()), EnterTol());
    }

    /// <summary>perturb basis bounds (entering, maximizing).</summary>
    public void PerturbMaxEnter()
    {
        FVec().Delta.Setup();
        PerturbMax(FVec(), LbBound(), UbBound(), Num<R>.From(Epsilon()), EnterTol());
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected R PerturbMin(UpdateVector<R> uvec, VectorBase<R> pLow, VectorBase<R> pUp, R eps, R pDelta,
        DescStatus[] stat, int start, int incr)
    {
        Debug.Assert(uvec.Dim == pLow.Dim);
        Debug.Assert(uvec.Dim == pUp.Dim);

        R[] vec = uvec.Values;
        R[] low = pLow.Values;
        R[] up = pUp.Values;
        R minrandom = Num<R>.From(10.0) * pDelta;
        R maxrandom = Num<R>.From(100.0) * pDelta;
        R x, l, u;
        int i;
        R lTheShift = R.Zero;
        int rep = (int)Rep;

        if (_fullPerturbation)
        {
            eps = pDelta;

            for (i = uvec.Dim - start - 1; i >= 0; i -= incr)
            {
                u = up[i];
                l = low[i];
                x = vec[i];

                if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && u <= x + eps && rep * (int)stat[i] < 0)
                {
                    up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                    lTheShift += up[i] - u;
                }

                if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && l >= x - eps && rep * (int)stat[i] < 0)
                {
                    low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                    lTheShift -= low[i] - l;
                }
            }
        }
        else
        {
            R[] upd = uvec.Delta.Values;
            IdxSet idx = uvec.Delta.Indices;

            for (int j = uvec.Delta.Size - start - 1; j >= 0; j -= incr)
            {
                i = idx.Index(j);
                x = upd[i];
                u = up[i];
                l = low[i];

                if (x < -eps)
                {
                    if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && vec[i] >= u - eps && rep * (int)stat[i] < 0)
                    {
                        up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                        lTheShift += up[i] - u;
                    }
                }
                else if (x > eps)
                {
                    if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && vec[i] <= l + eps && rep * (int)stat[i] < 0)
                    {
                        low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                        lTheShift -= low[i] - l;
                    }
                }
            }
        }

        return lTheShift;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected R PerturbMax(UpdateVector<R> uvec, VectorBase<R> pLow, VectorBase<R> pUp, R eps, R pDelta,
        DescStatus[] stat, int start, int incr)
    {
        Debug.Assert(uvec.Dim == pLow.Dim);
        Debug.Assert(uvec.Dim == pUp.Dim);

        R[] vec = uvec.Values;
        R[] low = pLow.Values;
        R[] up = pUp.Values;
        R minrandom = Num<R>.From(10.0) * pDelta;
        R maxrandom = Num<R>.From(100.0) * pDelta;
        R x, l, u;
        int i;
        R lTheShift = R.Zero;
        int rep = (int)Rep;

        if (_fullPerturbation)
        {
            eps = pDelta;

            for (i = uvec.Dim - start - 1; i >= 0; i -= incr)
            {
                u = up[i];
                l = low[i];
                x = vec[i];

                if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && u <= x + eps && rep * (int)stat[i] < 0)
                {
                    up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                    lTheShift += up[i] - u;
                }

                if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && l >= x - eps && rep * (int)stat[i] < 0)
                {
                    low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                    lTheShift -= low[i] - l;
                }
            }
        }
        else
        {
            R[] upd = uvec.Delta.Values;
            IdxSet idx = uvec.Delta.Indices;

            for (int j = uvec.Delta.Size - start - 1; j >= 0; j -= incr)
            {
                i = idx.Index(j);
                x = upd[i];
                u = up[i];
                l = low[i];

                if (x > eps)
                {
                    if (Spx.LT(u, Num<R>.Infinity, eps) && Spx.NE(l, u, eps) && vec[i] >= u - eps && rep * (int)stat[i] < 0)
                    {
                        up[i] = vec[i] + RandomBetween(minrandom, maxrandom);
                        lTheShift += up[i] - u;
                    }
                }
                else if (x < -eps)
                {
                    if (Spx.GT(l, Num<R>.MinusInfinity, eps) && Spx.NE(l, u, eps) && vec[i] <= l + eps && rep * (int)stat[i] < 0)
                    {
                        low[i] = vec[i] - RandomBetween(minrandom, maxrandom);
                        lTheShift -= low[i] - l;
                    }
                }
            }
        }

        return lTheShift;
    }

    /// <summary>perturb nonbasic bounds (leaving, minimizing).</summary>
    public void PerturbMinLeave()
    {
        PVec().Delta.Setup();
        CoPvec().Delta.Setup();
        _theShift += PerturbMin(PVec(), LpBound(), UpBound(), Num<R>.From(Epsilon()), LeaveTol(), _basis.Desc.Statuses, 0, 1);
        _theShift += PerturbMin(CoPvec(), LcBound(), UcBound(), Num<R>.From(Epsilon()), LeaveTol(), _basis.Desc.CoStatuses, 0, 1);
    }

    /// <summary>perturb nonbasic bounds (leaving, maximizing).</summary>
    public void PerturbMaxLeave()
    {
        PVec().Delta.Setup();
        CoPvec().Delta.Setup();
        _theShift += PerturbMax(PVec(), LpBound(), UpBound(), Num<R>.From(Epsilon()), LeaveTol(), _basis.Desc.Statuses, 0, 1);
        _theShift += PerturbMax(CoPvec(), LcBound(), UcBound(), Num<R>.From(Epsilon()), LeaveTol(), _basis.Desc.CoStatuses, 0, 1);
    }

    /// <summary>remove shift as much as possible.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void UnShift()
    {
        spxout?.Msg(SPxOut.Verbosity.Info3, "DSHIFT07 = unshifting ...\n");

        if (IsInitialized)
        {
            int i;
            R tUp, tLow;
            BasisDesc ds = _basis.Desc;

            _theShift = R.Zero;

            if (Type == SimplexType.Enter)
            {
                R eps = EnterTol();

                if (Rep == Representation.Column)
                {
                    for (i = Dim(); i-- > 0;)
                    {
                        SPxId lId = _basis.BaseId(i);
                        int lNum = Number(lId);

                        if (lId.Type == SPxId.IdType.RowId)
                        {
                            tUp = -Lhs(lNum);
                            tLow = -Rhs(lNum);
                        }
                        else
                        {
                            Debug.Assert(lId.Type == SPxId.IdType.ColId);
                            tUp = Upper(lNum);
                            tLow = Lower(lNum);
                        }

                        if (_theFvec[i] < tUp + eps) // check allowed violation
                            _theUBbound[i] = tUp; // reset shifted bound to original
                        else if (_theFvec[i] > tUp) // shifted bound is required for feasibility
                            _theShift += _theUBbound[i] - tUp;

                        if (_theFvec[i] > tLow - eps) // check allowed violation
                            _theLBbound[i] = tLow; // reset shifted bound to original
                        else if (_theFvec[i] < tLow) // shifted bound is required for feasibility
                            _theShift -= _theLBbound[i] - tLow;
                    }

                    for (i = NRows; i-- > 0;)
                    {
                        if (!IsBasic(ds.RowStatus(i)))
                        {
                            tUp = -Lhs(i);
                            tLow = -Rhs(i);

                            if (_theURbound[i] > tUp) // what about this?
                                _theShift += _theURbound[i] - tUp;

                            if (tLow > _theLRbound[i]) // what about this?
                                _theShift += tLow - _theLRbound[i];
                        }
                    }

                    for (i = NCols; i-- > 0;)
                    {
                        if (!IsBasic(ds.ColStatus(i)))
                        {
                            tUp = Upper(i);
                            tLow = Lower(i);

                            if (_theUCbound[i] > tUp)
                                _theShift += _theUCbound[i] - tUp;

                            if (tLow > _theLCbound[i])
                                _theShift += tLow - _theLCbound[i];
                        }
                    }
                }
                else
                {
                    Debug.Assert(Rep == Representation.Row);

                    for (i = Dim(); i-- > 0;)
                    {
                        SPxId lId = _basis.BaseId(i);
                        int lNum = Number(lId);
                        tUp = tLow = R.Zero;

                        if (lId.Type == SPxId.IdType.RowId)
                            ClearDualBounds(ds.RowStatus(lNum), ref tUp, ref tLow);
                        else
                            ClearDualBounds(ds.ColStatus(lNum), ref tUp, ref tLow);

                        if (_theUBbound[i] != _theLBbound[i])
                        {
                            if (_theUBbound[i] > tUp)
                                _theShift += _theUBbound[i] - tUp;
                            else
                                _theShift -= _theUBbound[i] - tUp;
                        }
                        else
                        {
                            /* if the basic (primal or dual) variable is fixed (e.g., basic primal row of an equation)
                             * then we do not need to unshift the upper bound, but shift the lower bound
                             */
                            Debug.Assert(_theLBbound[i] == _theUBbound[i] || _theUBbound[i] >= tUp);
                            Debug.Assert(_theLBbound[i] == _theUBbound[i] || _theLBbound[i] <= tLow);

                            if (_theFvec[i] < tUp - eps)
                                _theUBbound[i] = tUp;
                            else if (_theFvec[i] > tUp)
                                _theShift += _theUBbound[i] - tUp;

                            if (_theFvec[i] > tLow + eps)
                                _theLBbound[i] = tLow;
                            else if (_theFvec[i] < tLow)
                                _theShift -= _theLBbound[i] - tLow;
                        }
                    }

                    for (i = NRows; i-- > 0;)
                    {
                        if (!IsBasic(ds.RowStatus(i)))
                        {
                            tUp = tLow = R.Zero;
                            ClearDualBounds(ds.RowStatus(i), ref tUp, ref tLow);

                            if (_theURbound[i] > tUp) // what about this ???
                                _theShift += _theURbound[i] - tUp;

                            if (tLow > _theLRbound[i]) // what about this ???
                                _theShift += tLow - _theLRbound[i];
                        }
                    }

                    for (i = NCols; i-- > 0;)
                    {
                        if (!IsBasic(ds.ColStatus(i)))
                        {
                            tUp = tLow = R.Zero;
                            ClearDualBounds(ds.ColStatus(i), ref tUp, ref tLow);

                            if (_theUCbound[i] > tUp) // what about this ???
                                _theShift += _theUCbound[i] - tUp;

                            if (tLow > _theLCbound[i]) // what about this ???
                                _theShift += tLow - _theLCbound[i];
                        }
                    }
                }
            }
            else
            {
                Debug.Assert(Type == SimplexType.Leave);

                R eps = LeaveTol();

                if (Rep == Representation.Column)
                {
                    for (i = NRows; i-- > 0;)
                    {
                        tUp = tLow = MaxRowObj(i);
                        ClearDualBounds(ds.RowStatus(i), ref tUp, ref tLow);

                        if (!IsBasic(ds.RowStatus(i)))
                        {
                            if (_theCoPvec[i] < tUp + eps)
                            {
                                _theURbound[i] = tUp;

                                if (tUp == tLow)
                                    _theLRbound[i] = tLow;
                            }
                            else
                                _theShift += _theURbound[i] - tUp;

                            if (_theCoPvec[i] > tLow - eps)
                            {
                                _theLRbound[i] = tLow;

                                if (tUp == tLow)
                                    _theURbound[i] = tUp;
                            }
                            else
                                _theShift += tLow - _theLRbound[i];
                        }
                        else if (_theURbound[i] > tUp)
                            _theShift += _theURbound[i] - tUp;
                        else if (_theLRbound[i] < tLow)
                            _theShift += tLow - _theLRbound[i];
                    }

                    for (i = NCols; i-- > 0;)
                    {
                        tUp = tLow = -MaxObj(i);
                        ClearDualBounds(ds.ColStatus(i), ref tLow, ref tUp);

                        if (!IsBasic(ds.ColStatus(i)))
                        {
                            if (_thePvec[i] < -tUp + eps)
                            {
                                _theUCbound[i] = -tUp;

                                if (tUp == tLow)
                                    _theLCbound[i] = -tLow;
                            }
                            else
                                _theShift += _theUCbound[i] - (-tUp);

                            if (_thePvec[i] > -tLow - eps)
                            {
                                _theLCbound[i] = -tLow;

                                if (tUp == tLow)
                                    _theUCbound[i] = -tUp;
                            }
                            else
                                _theShift += (-tLow) - _theLCbound[i];
                        }
                        else if (_theUCbound[i] > -tUp)
                            _theShift += _theUCbound[i] - (-tUp);
                        else if (_theLCbound[i] < -tLow)
                            _theShift += (-tLow) - _theLCbound[i];
                    }
                }
                else
                {
                    Debug.Assert(Rep == Representation.Row);

                    for (i = NRows; i-- > 0;)
                    {
                        tUp = Rhs(i);
                        tLow = Lhs(i);

                        if (tUp == tLow)
                        {
                            if (_theURbound[i] > tUp)
                                _theShift += _theURbound[i] - tUp;
                            else
                                _theShift += tLow - _theLRbound[i];
                        }
                        else if (!IsBasic(ds.RowStatus(i)))
                        {
                            if (_thePvec[i] < tUp + eps)
                                _theURbound[i] = tUp;
                            else
                                _theShift += _theURbound[i] - tUp;

                            if (_thePvec[i] > tLow - eps)
                                _theLRbound[i] = tLow;
                            else
                                _theShift += tLow - _theLRbound[i];
                        }
                        else if (_theURbound[i] > tUp)
                            _theShift += _theURbound[i] - tUp;
                        else if (_theLRbound[i] < tLow)
                            _theShift += tLow - _theLRbound[i];
                    }

                    for (i = NCols; i-- > 0;)
                    {
                        tUp = Upper(i);
                        tLow = Lower(i);

                        if (tUp == tLow)
                        {
                            if (_theUCbound[i] > tUp)
                                _theShift += _theUCbound[i] - tUp;
                            else
                                _theShift += tLow - _theLCbound[i];
                        }
                        else if (!IsBasic(ds.ColStatus(i)))
                        {
                            if (_theCoPvec[i] < tUp + eps)
                                _theUCbound[i] = tUp;
                            else
                                _theShift += _theUCbound[i] - tUp;

                            if (_theCoPvec[i] > tLow - eps)
                                _theLCbound[i] = tLow;
                            else
                                _theShift += tLow - _theLCbound[i];
                        }
                        else if (_theUCbound[i] > tUp)
                            _theShift += _theUCbound[i] - tUp;
                        else if (_theLCbound[i] < tLow)
                            _theShift += tLow - _theLCbound[i];
                    }
                }
            }
        }
    }
}
