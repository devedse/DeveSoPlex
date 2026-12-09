// Port of enter.hpp (SoPlex 9.0.0): entering simplex step.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    /// <summary>= SOPLEX_LOWSTAB as defined in spxfastrt.hpp</summary>
    private const double DefaultRejectEnterTol = 1e-10;

    private const int NotViolated = (int)ViolationType.NotViolated;
    private const int Violated = (int)ViolationType.Violated;

    /// <summary>get the vector of the entering id (C++ enterVector()).</summary>
    protected SVectorBase<R> EnterVector(SPxId pId)
    {
        Debug.Assert(pId.IsValid);
        return pId.IsSPxRowId ? Vector(new SPxRowId(pId)) : Vector(new SPxColId(pId));
    }

    /// <summary>
    /// In the entering simplex, the dual variables (ROW) or the reduced costs (COLUMN) of nonbasic variables are
    /// tested: compute the test value of (co)variable <paramref name="i"/> with status <paramref name="stat"/>.
    /// </summary>
    public R Test(int i, DescStatus stat)
    {
        Debug.Assert(Type == SimplexType.Enter);
        Debug.Assert(!IsBasic(stat));

        R x;

        switch (stat)
        {
            case DescStatus.DFree:
            case DescStatus.DOnBoth:
                Debug.Assert(Rep == Representation.Row);
                x = _thePvec[i] - Lhs(i);

                if (x < R.Zero)
                    return x;

                // no break: next is else case
                goto case DescStatus.DOnLower;

            case DescStatus.DOnLower:
                Debug.Assert(Rep == Representation.Row);
                return Rhs(i) - _thePvec[i];

            case DescStatus.DOnUpper:
                Debug.Assert(Rep == Representation.Row);
                return _thePvec[i] - Lhs(i);

            case DescStatus.POnUpper:
                Debug.Assert(Rep == Representation.Column);
                return MaxObj(i) - _thePvec[i];

            case DescStatus.POnLower:
                Debug.Assert(Rep == Representation.Column);
                return _thePvec[i] - MaxObj(i);

            case DescStatus.PFree:
                x = MaxObj(i) - _thePvec[i];
                return (x < R.Zero) ? x : -x;

            default:
                return R.Zero;
        }
    }

    /// <summary>recompute test vector.</summary>
    public void ComputeTest()
    {
        BasisDesc ds = _basis.Desc;
        R pricingTol = LeaveTol();
        _mPricingViolCoUpToDate = true;
        _mPricingViolCo = R.Zero;

        InfeasibilitiesCo.Clear();
        int sparsitythreshold = (int)(Num<R>.ToDouble(_sparsePricingFactor) * CoDim());

        for (int i = 0; i < CoDim(); ++i)
        {
            DescStatus stat = ds.Status(i);

            if (IsBasic(stat))
            {
                _theTest[i] = R.Zero;

                if (RemainingRoundsEnterCo == 0)
                    IsInfeasibleCo[i] = NotViolated;
            }
            else
            {
                Debug.Assert(!IsBasic(stat));
                _theTest[i] = Test(i, stat);

                if (RemainingRoundsEnterCo == 0)
                {
                    if (_theTest[i] < -pricingTol)
                    {
                        Debug.Assert(InfeasibilitiesCo.Size < InfeasibilitiesCo.Max);
                        _mPricingViolCo -= _theTest[i];
                        InfeasibilitiesCo.AddIdx(i);
                        IsInfeasibleCo[i] = Violated;
                        ++_mNumViol;
                    }
                    else
                        IsInfeasibleCo[i] = NotViolated;

                    if (InfeasibilitiesCo.Size > sparsitythreshold)
                    {
                        spxout?.Msg(SPxOut.Verbosity.Info2, " --- using dense pricing\n");
                        RemainingRoundsEnterCo = DenseRounds;
                        SparsePricingEnterCo = false;
                        InfeasibilitiesCo.Clear();
                    }
                }
                else if (_theTest[i] < -pricingTol)
                {
                    _mPricingViolCo -= _theTest[i];
                    ++_mNumViol;
                }
            }
        }

        if (!SparsePricingEnterCo)
        {
            if (RemainingRoundsEnterCo > 0)
                --RemainingRoundsEnterCo;
            else if (InfeasibilitiesCo.Size <= sparsitythreshold)
            {
                SparsePricingEnterCo = true;
                PrintSparsityMessage(InfeasibilitiesCo.Size, CoDim());
            }
        }
    }

    /// <summary>prints the " --- using (hyper)sparse pricing, sparsity: ..." message.</summary>
    private void PrintSparsityMessage(int size, int dim)
    {
        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
        {
            OStream os = spxout.Out;
            int prec = os.Precision;

            if (HyperPricingEnter)
                os.Write(" --- using hypersparse pricing, ");
            else
                os.Write(" --- using sparse pricing, ");

            os.Write("sparsity: ").SetW(6).Fixed().SetPrecision(4)
                .Write(R.CreateTruncating(size) / R.CreateTruncating(dim))
                .Scientific().SetPrecision(prec).Endl();
            spxout.End(old);
        }
    }

    /// <summary>compute and return pVec()[i].</summary>
    public R ComputePvec(int i) => _thePvec[i] = Vector(i) * _theCoPvec;

    /// <summary>compute and return test()[i].</summary>
    public R ComputeTest(int i)
    {
        DescStatus stat = _basis.Desc.Status(i);

        if (IsBasic(stat))
            return _theTest[i] = R.Zero;
        else
            return _theTest[i] = Test(i, stat);
    }

    /// <summary>test coVector <paramref name="i"/> with status <paramref name="stat"/>.</summary>
    public R CoTest(int i, DescStatus stat)
    {
        Debug.Assert(Type == SimplexType.Enter);
        Debug.Assert(!IsBasic(stat));

        R x;

        switch (stat)
        {
            case DescStatus.DFree:
            case DescStatus.DOnBoth:
                Debug.Assert(Rep == Representation.Row);
                x = _theCoPvec[i] - Lower(i);

                if (x < R.Zero)
                    return x;

                // no break: next is else case
                goto case DescStatus.DOnLower;

            case DescStatus.DOnLower:
                Debug.Assert(Rep == Representation.Row);
                return Upper(i) - _theCoPvec[i];

            case DescStatus.DOnUpper:
                Debug.Assert(Rep == Representation.Row);
                return _theCoPvec[i] - Lower(i);

            case DescStatus.POnUpper:
                Debug.Assert(Rep == Representation.Column);
                return _theCoPvec[i] - MaxRowObj(i); // slacks !

            case DescStatus.POnLower:
                Debug.Assert(Rep == Representation.Column);
                return MaxRowObj(i) - _theCoPvec[i]; // slacks !

            default:
                return R.Zero;
        }
    }

    /// <summary>recompute coTest vector.</summary>
    public void ComputeCoTest()
    {
        int i;
        R pricingTol = LeaveTol();
        _mPricingViolUpToDate = true;
        _mPricingViol = R.Zero;
        _mNumViol = 0;
        Infeasibilities.Clear();
        int sparsitythreshold = (int)(Num<R>.ToDouble(_sparsePricingFactor) * Dim());
        BasisDesc ds = _basis.Desc;

        for (i = Dim() - 1; i >= 0; --i)
        {
            DescStatus stat = ds.CoStatus(i);

            if (IsBasic(stat))
            {
                _theCoTest[i] = R.Zero;

                if (RemainingRoundsEnter == 0)
                    IsInfeasible[i] = NotViolated;
            }
            else
            {
                _theCoTest[i] = CoTest(i, stat);

                if (RemainingRoundsEnter == 0)
                {
                    if (_theCoTest[i] < -pricingTol)
                    {
                        Debug.Assert(Infeasibilities.Size < Infeasibilities.Max);
                        _mPricingViol -= _theCoTest[i];
                        Infeasibilities.AddIdx(i);
                        IsInfeasible[i] = Violated;
                        ++_mNumViol;
                    }
                    else
                        IsInfeasible[i] = NotViolated;

                    if (Infeasibilities.Size > sparsitythreshold)
                    {
                        spxout?.Msg(SPxOut.Verbosity.Info2, " --- using dense pricing\n");
                        RemainingRoundsEnter = DenseRounds;
                        SparsePricingEnter = false;
                        Infeasibilities.Clear();
                    }
                }
                else if (_theCoTest[i] < -pricingTol)
                {
                    _mPricingViol -= _theCoTest[i];
                    ++_mNumViol;
                }
            }
        }

        if (!SparsePricingEnter)
        {
            if (RemainingRoundsEnter > 0)
                --RemainingRoundsEnter;
            else if (Infeasibilities.Size <= sparsitythreshold)
            {
                SparsePricingEnter = true;
                PrintSparsityMessage(Infeasibilities.Size, Dim());
            }
        }
    }

    /// <summary>
    /// The test vector is updated by the pricing update vector; only the entries of the nonzeros of
    /// thePvec.delta() need to be recomputed.
    /// </summary>
    public void UpdateTest()
    {
        _thePvec.Delta.Setup();

        IdxSet idx = _thePvec.Idx;
        BasisDesc ds = _basis.Desc;
        R pricingTol = LeaveTol();

        int i;
        UpdateViolsCo.Clear();

        for (i = idx.Size - 1; i >= 0; --i)
        {
            int j = idx.Index(i);
            DescStatus stat = ds.Status(j);

            if (!IsBasic(stat))
            {
                if (_mPricingViolCoUpToDate && _theTest[j] < -pricingTol)
                    _mPricingViolCo += _theTest[j];

                _theTest[j] = Test(j, stat);

                if (SparsePricingEnterCo)
                {
                    if (_theTest[j] < -pricingTol)
                    {
                        Debug.Assert(RemainingRoundsEnterCo == 0);
                        _mPricingViolCo -= _theTest[j];

                        if (IsInfeasibleCo[j] == NotViolated)
                        {
                            InfeasibilitiesCo.AddIdx(j);
                            IsInfeasibleCo[j] = Violated;
                        }

                        if (HyperPricingEnter)
                            UpdateViolsCo.AddIdx(j);
                    }
                    else
                    {
                        IsInfeasibleCo[j] = NotViolated;
                    }
                }
                else if (_theTest[j] < -pricingTol)
                    _mPricingViolCo -= _theTest[j];
            }
            else
            {
                IsInfeasibleCo[j] = NotViolated;
                _theTest[j] = R.Zero;
            }
        }
    }

    /// <summary>update the coTest vector after a change of coPvec.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void UpdateCoTest()
    {
        _theCoPvec.Delta.Setup();

        IdxSet idx = _theCoPvec.Idx;
        BasisDesc ds = _basis.Desc;
        R pricingTol = LeaveTol();

        int i;
        UpdateViols.Clear();

        for (i = idx.Size - 1; i >= 0; --i)
        {
            int j = idx.Index(i);
            DescStatus stat = ds.CoStatus(j);

            if (!IsBasic(stat))
            {
                if (_mPricingViolUpToDate && _theCoTest[j] < -pricingTol)
                    _mPricingViol += _theCoTest[j];

                _theCoTest[j] = CoTest(j, stat);

                if (SparsePricingEnter)
                {
                    if (_theCoTest[j] < -pricingTol)
                    {
                        Debug.Assert(RemainingRoundsEnter == 0);
                        _mPricingViol -= _theCoTest[j];

                        if (IsInfeasible[j] == NotViolated)
                        {
                            Infeasibilities.AddIdx(j);
                            IsInfeasible[j] = Violated;
                        }

                        if (HyperPricingEnter)
                            UpdateViols.AddIdx(j);
                    }
                    else
                    {
                        // @todo do we need to remove index j from infeasibilitiesCo?
                        IsInfeasible[j] = NotViolated;
                    }
                }
                else if (_theCoTest[j] < -pricingTol)
                    _mPricingViol -= _theCoTest[j];
            }
            else
            {
                IsInfeasible[j] = NotViolated;
                _theCoTest[j] = R.Zero;
            }
        }
    }

    /// <summary>
    /// get values for entering variable: sets up the variables, updates the basis descriptor and the
    /// objective change.
    /// </summary>
    protected void GetEnterVals(SPxId enterId, out R enterTest, out R enterUB, out R enterLB, out R enterVal,
        out R enterMax, out R enterPric, out DescStatus enterStat, out R enterRO, ref StableSum<R> objChange)
    {
        int enterIdx;
        BasisDesc ds = _basis.Desc;

        if (enterId.IsSPxColId)
        {
            enterIdx = Number(new SPxColId(enterId));
            enterStat = ds.ColStatus(enterIdx);
            Debug.Assert(!IsBasic(enterStat));

            // we need to update the pricing vectors before getting the bounds
            if (Rep == Representation.Column)
            {
                ComputePvec(enterIdx);
                enterTest = ComputeTest(enterIdx);
                _theTest[enterIdx] = R.Zero;
            }
            else
            {
                enterTest = CoTest()[enterIdx];
                _theCoTest[enterIdx] = R.Zero;
            }

            switch (enterStat)
            {
                // primal/columnwise cases:
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    enterUB = _theUCbound[enterIdx];
                    enterLB = _theLCbound[enterIdx];
                    enterVal = enterUB;
                    enterMax = enterLB - enterUB;
                    enterPric = _thePvec[enterIdx];
                    enterRO = MaxObj(enterIdx);
                    objChange.Sub(enterVal * enterRO);

                    if (enterLB <= Num<R>.MinusInfinity)
                        ds.ColStatus(enterIdx) = DescStatus.DOnLower;
                    else if (Spx.EQ(enterLB, enterUB, Num<R>.From(Epsilon())))
                        ds.ColStatus(enterIdx) = DescStatus.DFree;
                    else
                        ds.ColStatus(enterIdx) = DescStatus.DOnBoth;

                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Column);
                    enterUB = _theUCbound[enterIdx];
                    enterLB = _theLCbound[enterIdx];
                    enterVal = enterLB;
                    enterMax = enterUB - enterLB;
                    enterPric = _thePvec[enterIdx];
                    enterRO = MaxObj(enterIdx);
                    objChange.Sub(enterVal * enterRO);

                    if (enterUB >= Num<R>.Infinity)
                        ds.ColStatus(enterIdx) = DescStatus.DOnUpper;
                    else if (Spx.EQ(enterLB, enterUB, Num<R>.From(Epsilon())))
                        ds.ColStatus(enterIdx) = DescStatus.DFree;
                    else
                        ds.ColStatus(enterIdx) = DescStatus.DOnBoth;

                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Column);
                    enterUB = _theUCbound[enterIdx];
                    enterLB = _theLCbound[enterIdx];
                    enterVal = R.Zero;
                    enterPric = _thePvec[enterIdx];
                    enterRO = MaxObj(enterIdx);
                    ds.ColStatus(enterIdx) = DescStatus.DUndefined;
                    enterMax = (enterRO - enterPric > R.Zero) ? Num<R>.Infinity : Num<R>.MinusInfinity;
                    break;

                // dual/rowwise cases:
                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(_theUCbound[enterIdx] < Num<R>.Infinity);
                    enterUB = _theUCbound[enterIdx];
                    enterLB = Num<R>.MinusInfinity;
                    enterMax = Num<R>.MinusInfinity;
                    enterVal = enterUB;
                    enterPric = _theCoPvec[enterIdx];
                    enterRO = Lower(enterIdx);
                    objChange.Sub(enterRO * enterVal);
                    ds.ColStatus(enterIdx) = DescStatus.POnLower;
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(_theLCbound[enterIdx] > Num<R>.MinusInfinity);
                    enterLB = _theLCbound[enterIdx];
                    enterUB = Num<R>.Infinity;
                    enterMax = Num<R>.Infinity;
                    enterVal = enterLB;
                    enterPric = _theCoPvec[enterIdx];
                    enterRO = Upper(enterIdx);
                    objChange.Sub(enterRO * enterVal);
                    ds.ColStatus(enterIdx) = DescStatus.POnUpper;
                    break;

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(Lower(enterIdx) == Upper(enterIdx));
                    enterUB = Num<R>.Infinity;
                    enterLB = Num<R>.MinusInfinity;
                    enterVal = R.Zero;
                    enterRO = Upper(enterIdx);
                    enterPric = _theCoPvec[enterIdx];

                    if (enterPric > enterRO)
                        enterMax = Num<R>.Infinity;
                    else
                        enterMax = Num<R>.MinusInfinity;

                    ds.ColStatus(enterIdx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Row);
                    enterPric = _theCoPvec[enterIdx];

                    if (enterPric > Upper(enterIdx))
                    {
                        enterLB = _theLCbound[enterIdx];
                        enterUB = Num<R>.Infinity;
                        enterMax = Num<R>.Infinity;
                        enterVal = enterLB;
                        enterRO = Upper(enterIdx);
                        ds.ColStatus(enterIdx) = DescStatus.POnUpper;
                    }
                    else
                    {
                        enterUB = _theUCbound[enterIdx];
                        enterVal = enterUB;
                        enterRO = Lower(enterIdx);
                        enterLB = Num<R>.MinusInfinity;
                        enterMax = Num<R>.MinusInfinity;
                        ds.ColStatus(enterIdx) = DescStatus.POnLower;
                    }

                    objChange.Sub(_theLCbound[enterIdx] * Upper(enterIdx));
                    objChange.Sub(_theUCbound[enterIdx] * Lower(enterIdx));
                    break;

                default:
                    throw new SPxInternalCodeException("XENTER01 This should never happen.");
            }
        }
        else
        {
            Debug.Assert(enterId.IsSPxRowId);
            enterIdx = Number(new SPxRowId(enterId));
            enterStat = ds.RowStatus(enterIdx);
            Debug.Assert(!IsBasic(enterStat));

            // we need to update the pricing vectors before getting the bounds
            if (Rep == Representation.Row)
            {
                ComputePvec(enterIdx);
                enterTest = ComputeTest(enterIdx);
                _theTest[enterIdx] = R.Zero;
            }
            else
            {
                enterTest = CoTest()[enterIdx];
                _theCoTest[enterIdx] = R.Zero;
            }

            switch (enterStat)
            {
                // primal/columnwise cases:
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    enterUB = _theURbound[enterIdx];
                    enterLB = _theLRbound[enterIdx];
                    enterVal = enterLB;
                    enterMax = enterUB - enterLB;
                    enterPric = _theCoPvec[enterIdx];
                    enterRO = MaxRowObj(enterIdx);
                    objChange.Sub(enterRO * enterVal);

                    if (enterUB >= Num<R>.Infinity)
                        ds.RowStatus(enterIdx) = DescStatus.DOnLower;
                    else if (Spx.EQ(enterLB, enterUB, Num<R>.From(Epsilon())))
                        ds.RowStatus(enterIdx) = DescStatus.DFree;
                    else
                        ds.RowStatus(enterIdx) = DescStatus.DOnBoth;

                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Column);
                    enterUB = _theURbound[enterIdx];
                    enterLB = _theLRbound[enterIdx];
                    enterVal = enterUB;
                    enterMax = enterLB - enterUB;
                    enterPric = _theCoPvec[enterIdx];
                    enterRO = MaxRowObj(enterIdx);
                    objChange.Sub(enterRO * enterVal);

                    if (enterLB <= Num<R>.MinusInfinity)
                        ds.RowStatus(enterIdx) = DescStatus.DOnUpper;
                    else if (Spx.EQ(enterLB, enterUB, Num<R>.From(Epsilon())))
                        ds.RowStatus(enterIdx) = DescStatus.DFree;
                    else
                        ds.RowStatus(enterIdx) = DescStatus.DOnBoth;

                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Column);
                    throw new SPxInternalCodeException("XENTER02 This should never happen.");

                // dual/rowwise cases:
                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(_theURbound[enterIdx] < Num<R>.Infinity);
                    enterUB = _theURbound[enterIdx];
                    enterLB = Num<R>.MinusInfinity;
                    enterVal = enterUB;
                    enterMax = Num<R>.MinusInfinity;
                    enterPric = _thePvec[enterIdx];
                    enterRO = Lhs(enterIdx);
                    objChange.Sub(enterRO * enterVal);
                    ds.RowStatus(enterIdx) = DescStatus.POnLower;
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(_theLRbound[enterIdx] > Num<R>.MinusInfinity);
                    enterLB = _theLRbound[enterIdx];
                    enterUB = Num<R>.Infinity;
                    enterVal = enterLB;
                    enterMax = Num<R>.Infinity;
                    enterPric = _thePvec[enterIdx];
                    enterRO = Rhs(enterIdx);
                    objChange.Sub(enterRO * enterVal);
                    ds.RowStatus(enterIdx) = DescStatus.POnUpper;
                    break;

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Row);
                    Debug.Assert(Rhs(enterIdx) == Lhs(enterIdx));
                    enterUB = Num<R>.Infinity;
                    enterLB = Num<R>.MinusInfinity;
                    enterVal = R.Zero;
                    enterPric = _thePvec[enterIdx];
                    enterRO = Rhs(enterIdx);
                    enterMax = (enterPric > enterRO) ? Num<R>.Infinity : Num<R>.MinusInfinity;
                    ds.RowStatus(enterIdx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Row);
                    enterPric = _thePvec[enterIdx];

                    if (enterPric > Rhs(enterIdx))
                    {
                        enterLB = _theLRbound[enterIdx];
                        enterVal = enterLB;
                        enterUB = Num<R>.Infinity;
                        enterMax = Num<R>.Infinity;
                        enterRO = Rhs(enterIdx);
                        ds.RowStatus(enterIdx) = DescStatus.POnUpper;
                    }
                    else
                    {
                        enterUB = _theURbound[enterIdx];
                        enterVal = enterUB;
                        enterLB = Num<R>.MinusInfinity;
                        enterMax = Num<R>.MinusInfinity;
                        enterRO = Lhs(enterIdx);
                        ds.RowStatus(enterIdx) = DescStatus.POnLower;
                    }

                    objChange.Sub(_theLRbound[enterIdx] * Rhs(enterIdx));
                    objChange.Sub(_theURbound[enterIdx] * Lhs(enterIdx));
                    break;

                default:
                    throw new SPxInternalCodeException("XENTER03 This should never happen.");
            }
        }
    }

    /// <summary>get values for leaving variable in the entering algorithm.</summary>
    protected void GetEnterVals2(int leaveIdx, R enterMax, out R leavebound, ref StableSum<R> objChange)
    {
        int idx;
        BasisDesc ds = _basis.Desc;
        SPxId leftId = _basis.BaseId(leaveIdx);

        if (leftId.IsSPxRowId)
        {
            idx = Number(new SPxRowId(leftId));
            DescStatus leaveStat = ds.RowStatus(idx);

            switch (leaveStat)
            {
                case DescStatus.PFixed:
                    Debug.Assert(Rep == Representation.Row);
                    throw new SPxInternalCodeException("XENTER04 This should never happen.");

                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    leavebound = _theLBbound[leaveIdx];
                    _theLRbound[idx] = leavebound;
                    ds.RowStatus(idx) = _basis.DualRowStatus(idx);

                    switch (ds.RowStatus(idx))
                    {
                        case DescStatus.DOnUpper:
                            objChange.Add(_theURbound[idx] * Lhs(idx));
                            break;
                        case DescStatus.DOnLower:
                            objChange.Add(_theLRbound[idx] * Rhs(idx));
                            break;
                        case DescStatus.DOnBoth:
                            objChange.Add(_theURbound[idx] * Lhs(idx));
                            objChange.Add(_theLRbound[idx] * Rhs(idx));
                            break;
                        default:
                            break;
                    }

                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Row);
                    leavebound = _theUBbound[leaveIdx];
                    _theURbound[idx] = leavebound;
                    ds.RowStatus(idx) = _basis.DualRowStatus(idx);

                    switch (ds.RowStatus(idx))
                    {
                        case DescStatus.DOnUpper:
                            objChange.Add(_theURbound[idx] * Lhs(idx));
                            break;
                        case DescStatus.DOnLower:
                            objChange.Add(_theLRbound[idx] * Rhs(idx));
                            break;
                        case DescStatus.DOnBoth:
                            objChange.Add(_theURbound[idx] * Lhs(idx));
                            objChange.Add(_theLRbound[idx] * Rhs(idx));
                            break;
                        default:
                            break;
                    }

                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Row);
                    throw new SPxInternalCodeException("XENTER05 This should never happen.");

                // primal/columnwise cases:
                case DescStatus.DUndefined:
                    Debug.Assert(Rep == Representation.Column);
                    throw new SPxInternalCodeException("XENTER06 This should never happen.");

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Column);

                    if (_theFvec.Delta[leaveIdx] * enterMax < R.Zero)
                        leavebound = _theUBbound[leaveIdx];
                    else
                        leavebound = _theLBbound[leaveIdx];

                    _theLRbound[idx] = leavebound;
                    _theURbound[idx] = leavebound;
                    objChange.Add(leavebound * MaxRowObj(leaveIdx));
                    ds.RowStatus(idx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    leavebound = _theUBbound[leaveIdx];
                    _theURbound[idx] = leavebound;
                    objChange.Add(leavebound * MaxRowObj(leaveIdx));
                    ds.RowStatus(idx) = DescStatus.POnLower;
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Column);
                    leavebound = _theLBbound[leaveIdx];
                    _theLRbound[idx] = leavebound;
                    objChange.Add(leavebound * MaxRowObj(leaveIdx));
                    ds.RowStatus(idx) = DescStatus.POnUpper;
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Column);

                    if (enterMax * _theFvec.Delta[leaveIdx] < R.Zero)
                    {
                        leavebound = _theUBbound[leaveIdx];
                        _theURbound[idx] = leavebound;
                        objChange.Add(leavebound * MaxRowObj(leaveIdx));
                        ds.RowStatus(idx) = DescStatus.POnLower;
                    }
                    else
                    {
                        leavebound = _theLBbound[leaveIdx];
                        _theLRbound[idx] = leavebound;
                        objChange.Add(leavebound * MaxRowObj(leaveIdx));
                        ds.RowStatus(idx) = DescStatus.POnUpper;
                    }

                    break;

                default:
                    throw new SPxInternalCodeException("XENTER07 This should never happen.");
            }
        }
        else
        {
            Debug.Assert(leftId.IsSPxColId);
            idx = Number(new SPxColId(leftId));
            DescStatus leaveStat = ds.ColStatus(idx);

            switch (leaveStat)
            {
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    leavebound = _theLBbound[leaveIdx];
                    _theLCbound[idx] = leavebound;
                    ds.ColStatus(idx) = _basis.DualColStatus(idx);

                    switch (ds.ColStatus(idx))
                    {
                        case DescStatus.DOnUpper:
                            objChange.Add(_theUCbound[idx] * Lower(idx));
                            break;
                        case DescStatus.DOnLower:
                            objChange.Add(_theLCbound[idx] * Upper(idx));
                            break;
                        case DescStatus.DOnBoth:
                            objChange.Add(_theLCbound[idx] * Upper(idx));
                            objChange.Add(_theUCbound[idx] * Lower(idx));
                            break;
                        default:
                            break;
                    }

                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Row);
                    leavebound = _theUBbound[leaveIdx];
                    _theUCbound[idx] = leavebound;
                    ds.ColStatus(idx) = _basis.DualColStatus(idx);

                    switch (ds.ColStatus(idx))
                    {
                        case DescStatus.DOnUpper:
                            objChange.Add(_theUCbound[idx] * Lower(idx));
                            break;
                        case DescStatus.DOnLower:
                            objChange.Add(_theLCbound[idx] * Upper(idx));
                            break;
                        case DescStatus.DOnBoth:
                            objChange.Add(_theLCbound[idx] * Upper(idx));
                            objChange.Add(_theUCbound[idx] * Lower(idx));
                            break;
                        default:
                            break;
                    }

                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Row);

                    if (_theFvec.Delta[leaveIdx] * enterMax > R.Zero)
                    {
                        leavebound = _theLBbound[leaveIdx];
                        _theLCbound[idx] = leavebound;
                    }
                    else
                    {
                        leavebound = _theUBbound[leaveIdx];
                        _theUCbound[idx] = leavebound;
                    }

                    ds.ColStatus(idx) = DescStatus.DUndefined;
                    break;

                case DescStatus.PFixed:
                    Debug.Assert(Rep == Representation.Row);
                    throw new SPxInternalCodeException("XENTER08 This should never happen.");

                // primal/columnwise cases:
                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Column);

                    if (_theFvec.Delta[leaveIdx] * enterMax > R.Zero)
                        leavebound = _theLBbound[leaveIdx];
                    else
                        leavebound = _theUBbound[leaveIdx];

                    _theUCbound[idx] = _theLCbound[idx] = leavebound;
                    objChange.Add(MaxObj(idx) * leavebound);
                    ds.ColStatus(idx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    leavebound = _theLBbound[leaveIdx];
                    _theLCbound[idx] = leavebound;
                    objChange.Add(MaxObj(idx) * leavebound);
                    ds.ColStatus(idx) = DescStatus.POnLower;
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Column);
                    leavebound = _theUBbound[leaveIdx];
                    _theUCbound[idx] = leavebound;
                    objChange.Add(MaxObj(idx) * leavebound);
                    ds.ColStatus(idx) = DescStatus.POnUpper;
                    break;

                case DescStatus.DOnBoth:
                case DescStatus.DUndefined:
                    Debug.Assert(Rep == Representation.Column);

                    if (enterMax * _theFvec.Delta[leaveIdx] < R.Zero)
                    {
                        leavebound = _theUBbound[leaveIdx];
                        _theUCbound[idx] = leavebound;
                        objChange.Add(MaxObj(idx) * leavebound);
                        ds.ColStatus(idx) = DescStatus.POnUpper;
                    }
                    else
                    {
                        leavebound = _theLBbound[leaveIdx];
                        _theLCbound[idx] = leavebound;
                        objChange.Add(MaxObj(idx) * leavebound);
                        ds.ColStatus(idx) = DescStatus.POnLower;
                    }

                    break;

                default:
                    throw new SPxInternalCodeException("XENTER09 This should never happen.");
            }
        }
    }

    /// <summary>moves the entering variable from one bound to the other (no basis change).</summary>
    protected void UngetEnterVal(SPxId enterId, DescStatus enterStat, R leaveVal, SVectorBase<R> vec,
        ref StableSum<R> objChange)
    {
        Debug.Assert(Rep == Representation.Column);
        int enterIdx;
        BasisDesc ds = _basis.Desc;

        if (enterId.IsSPxColId)
        {
            enterIdx = Number(new SPxColId(enterId));

            if (enterStat == DescStatus.POnUpper)
            {
                ds.ColStatus(enterIdx) = DescStatus.POnLower;
                objChange.Add(_theLCbound[enterIdx] * MaxObj(enterIdx));
            }
            else
            {
                ds.ColStatus(enterIdx) = DescStatus.POnUpper;
                objChange.Add(_theUCbound[enterIdx] * MaxObj(enterIdx));
            }

            _theFrhs.MultAdd(leaveVal, vec);
        }
        else
        {
            enterIdx = Number(new SPxRowId(enterId));
            Debug.Assert(enterId.IsSPxRowId);

            if (enterStat == DescStatus.POnUpper)
            {
                ds.RowStatus(enterIdx) = DescStatus.POnLower;
                objChange.Add(_theURbound[enterIdx] * MaxRowObj(enterIdx));
            }
            else
            {
                ds.RowStatus(enterIdx) = DescStatus.POnUpper;
                objChange.Add(_theLRbound[enterIdx] * MaxRowObj(enterIdx));
            }

            _theFrhs[enterIdx] += leaveVal;
        }

        if (IsId(enterId))
        {
            _theTest[enterIdx] = R.Zero;
            IsInfeasibleCo[enterIdx] = NotViolated;
        }
        else
        {
            _theCoTest[enterIdx] = R.Zero;
            IsInfeasible[enterIdx] = NotViolated;
        }
    }

    /// <summary>reject the entering variable (restore its test value and status).</summary>
    protected void RejectEnter(SPxId enterId, R enterTest, DescStatus enterStat)
    {
        int enterIdx = Number(enterId);

        if (IsId(enterId))
        {
            _theTest[enterIdx] = enterTest;
            _basis.Desc.Status(enterIdx) = enterStat;
        }
        else
        {
            _theCoTest[enterIdx] = enterTest;
            _basis.Desc.CoStatus(enterIdx) = enterStat;
        }
    }

    /// <summary>compute the primal ray (column representation).</summary>
    protected void ComputePrimalray4Col(R direction, SPxId enterId)
    {
        R sign = direction > R.Zero ? R.One : Num<R>.MinusOne;

        _primalRay.Clear();
        _primalRay.SetMax(FVec().Delta.Size + 1);

        for (int j = 0; j < FVec().Delta.Size; ++j)
        {
            SPxId i = _basis.BaseId(FVec().Idx.Index(j));

            if (i.IsSPxColId)
                _primalRay.Add(Number(new SPxColId(i)), sign * FVec().Delta.Value(j));
        }

        if (enterId.IsSPxColId)
            _primalRay.Add(Number(new SPxColId(enterId)), -sign);
    }

    /// <summary>compute the dual farkas proof (row representation).</summary>
    protected void ComputeDualfarkas4Row(R direction, SPxId enterId)
    {
        R sign = direction > R.Zero ? Num<R>.MinusOne : R.One;

        _dualFarkas.Clear();
        _dualFarkas.SetMax(FVec().Delta.Size + 1);

        for (int j = 0; j < FVec().Delta.Size; ++j)
        {
            SPxId spxid = _basis.BaseId(FVec().Idx.Index(j));

            if (spxid.IsSPxRowId)
                _dualFarkas.Add(Number(new SPxRowId(spxid)), sign * FVec().Delta.Value(j));
        }

        if (enterId.IsSPxRowId)
            _dualFarkas.Add(Number(new SPxRowId(enterId)), -sign);
    }

    /// <summary>
    /// Let id be the entering variable. Performs the entering step of the simplex (ratio test, basis change and
    /// update of the vectors). Returns true if the basis was changed.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool Enter(ref SPxId enterId, bool polish = false)
    {
        Debug.Assert(enterId.IsValid);
        Debug.Assert(Type == SimplexType.Enter);
        Debug.Assert(_initialized);

        SPxId none = new(); // invalid id used when enter fails
        StableSum<R> objChange = default;

        SVectorBase<R> enterVec = EnterVector(enterId);

        bool instable = _instableEnter;
        Debug.Assert(!instable || _instableEnterId.IsValid);

        GetEnterVals(enterId, out R enterTest, out R enterUB, out R enterLB, out R enterVal, out R enterMax,
            out R enterPric, out DescStatus enterStat, out R enterRO, ref objChange);

        if (!polish && enterTest > Num<R>.From(-Epsilon()))
        {
            RejectEnter(enterId, enterTest, enterStat);
            _basis.Change(-1, none, null);
            return false;
        }

        // BH 2005-11-15: Obviously solve4update() is only called if theFvec.delta() is setup (i.e. the indices
        // of the NZEs are stored within it) and there are 0 NZEs (???).
        // In that case theFvec->delta() is set such that Base * theFvec->delta() = enterVec
        if (_theFvec.Delta.IsSetup() && _theFvec.Delta.Size == 0)
            _basis.Solve4update(_theFvec.Delta, enterVec);

        if (!polish && _mNumCycle > _mMaxCycle)
        {
            if (-enterMax > R.Zero)
                PerturbMaxEnter();
            else
                PerturbMinEnter();
        }

        R leaveVal = -enterMax;

        _boundflips = 0;
        int leaveIdx = _theratiotester!.SelectLeave(ref leaveVal, enterTest, polish);

        // in row representation, fixed columns and rows should not leave the basis
        Debug.Assert(leaveIdx < 0 || !_basis.BaseId(leaveIdx).IsSPxColId
                     || _basis.Desc.ColStatus(Number(new SPxColId(_basis.BaseId(leaveIdx)))) != DescStatus.PFixed);
        Debug.Assert(leaveIdx < 0 || !_basis.BaseId(leaveIdx).IsSPxRowId
                     || _basis.Desc.RowStatus(Number(new SPxRowId(_basis.BaseId(leaveIdx)))) != DescStatus.PFixed);

        _instableEnterVal = R.Zero;
        _instableEnterId = new SPxId();
        _instableEnter = false;

        /*
          We now tried to find a variable to leave the basis. If one has been found, a regular basis update
          is to be performed.
        */
        if (leaveIdx >= 0)
        {
            R rejectTreshold = Num<R>.From(_tolerances!.ScaleAccordingToEpsilon(DefaultRejectEnterTol));

            if (R.Abs(_theFvec.Delta[leaveIdx]) < rejectTreshold)
            {
                if (instable)
                {
                    /* We are in the case that for all leaving variables only instable entering candidates were
                     * found, i.e., the leaving variable was selected from instableEnterId. Hence, we report
                     * unboundedness/infeasibility.
                     */
                    spxout?.Msg(SPxOut.Verbosity.Info3, "IENTER03 unboundedness/infeasibility found in enter()\n");

                    RejectEnter(enterId, enterTest, enterStat);
                    _basis.Change(-1, none, null);

                    if (Rep == Representation.Row)
                    {
                        ComputeDualfarkas4Row(leaveVal, enterId);
                        SetBasisStatus(SPxBasisStatus.Infeasible);
                    }
                    else
                    {
                        ComputePrimalray4Col(leaveVal, enterId);
                        SetBasisStatus(SPxBasisStatus.Unbounded);
                    }

                    return false;
                }
                else
                {
                    RejectEnter(enterId, enterTest * Num<R>.From(0.01), enterStat);
                    _basis.Change(-1, none, null);
                    return false;
                }
            }

            // process leaving variable
            if (R.Abs(leaveVal) < EnterTol())
            {
                if (Spx.NE(_theUBbound[leaveIdx], _theLBbound[leaveIdx], Num<R>.From(_tolerances.Epsilon))
                    && enterStat != DescStatus.PFree && enterStat != DescStatus.DFree)
                {
                    _mNumCycle++;
                    _enterCycles++;
                }
            }
            else
                _mNumCycle /= 2;

            // setup for updating the copricing vector
            if (_coSolveVector3 != null && _coSolveVector2 != null)
            {
                Debug.Assert(_coSolveVector2.IsConsistent());
                Debug.Assert(_coSolveVector2rhs!.IsSetup());
                Debug.Assert(_coSolveVector3.IsConsistent());
                Debug.Assert(_coSolveVector3rhs!.IsSetup());
                Debug.Assert(_boundflips > 0);
                _basis.CoSolve(_theCoPvec.Delta, _coSolveVector2, _coSolveVector3, _unitVecs[leaveIdx],
                    _coSolveVector2rhs!, _coSolveVector3rhs!);
                _theCoPvec.MinusAssign(_coSolveVector3);
            }
            else if (_coSolveVector3 != null)
            {
                Debug.Assert(_coSolveVector3.IsConsistent());
                Debug.Assert(_coSolveVector3rhs!.IsSetup());
                Debug.Assert(_boundflips > 0);
                _basis.CoSolve(_theCoPvec.Delta, _coSolveVector3, _unitVecs[leaveIdx], _coSolveVector3rhs!);
                _theCoPvec.MinusAssign(_coSolveVector3);
            }
            else if (_coSolveVector2 != null)
                _basis.CoSolve(_theCoPvec.Delta, _coSolveVector2, _unitVecs[leaveIdx], _coSolveVector2rhs!);
            else
                _basis.CoSolve(_theCoPvec.Delta, _unitVecs[leaveIdx]);

            if (_boundflips > 0)
            {
                SSVectorBase<R> cs3 = _coSolveVector3!;

                for (int i = cs3.Dim - 1; i >= 0; --i)
                {
                    if (R.Abs(cs3[i]) > Num<R>.From(Epsilon()))
                        _thePvec.MultAdd(-cs3[i], _thecovectors[i]);
                }

                // we need to update enterPric in case it was changed by bound flips
                if (enterId.IsSPxColId)
                    enterPric = _theCoPvec[Number(new SPxColId(enterId))];
                else
                    enterPric = _thePvec[Number(new SPxRowId(enterId))];

                _totalboundflips += _boundflips;
            }

            _theCoPrhs[leaveIdx] = enterRO;
            _theCoPvec.Value = (enterRO - enterPric) / _theFvec.Delta[leaveIdx];

            if (_theCoPvec.Value > Num<R>.From(Epsilon()) || _theCoPvec.Value < Num<R>.From(-Epsilon()))
            {
                if (Pricing == Pricing.Full)
                {
                    _thePvec.Value = _theCoPvec.Value;
                    SetupPupdate();
                }

                DoPupdate();
            }

            Debug.Assert(_thePvec.IsConsistent());
            Debug.Assert(_theCoPvec.IsConsistent());

            R leavebound; // bound on which leaving variable moves

            try
            {
                GetEnterVals2(leaveIdx, enterMax, out leavebound, ref objChange);
            }
            catch (SPxException)
            {
                RejectEnter(enterId, enterTest, enterStat);
                _basis.Change(-1, none, null);
                throw;
            }

            //  process entering variable
            _theUBbound[leaveIdx] = enterUB;
            _theLBbound[leaveIdx] = enterLB;

            //  compute tests:
            UpdateCoTest();

            if (Pricing == Pricing.Full)
                UpdateTest();

            // update feasibility vectors
            _theFvec.Value = leaveVal;
            _theFvec.Update();
            _theFvec[leaveIdx] = enterVal - leaveVal;

            if (leavebound > Num<R>.From(Epsilon()) || leavebound < Num<R>.From(-Epsilon()))
                _theFrhs.MultAdd(-leavebound, _basis.BaseVec(leaveIdx));

            if (enterVal > Num<R>.From(Epsilon()) || enterVal < Num<R>.From(-Epsilon()))
                _theFrhs.MultAdd(enterVal, enterVec);

            // update objective funtion value
            UpdateNonbasicValue(objChange.Value);

            //  change basis matrix
            _basis.Change(leaveIdx, enterId, enterVec, _theFvec.Delta);

            return true;
        }
        /*  No leaving vector could be found that would yield a stable pivot step. */
        else if (Spx.NE(leaveVal, -enterMax, Num<R>.From(_tolerances!.Epsilon)))
        {
            /* In the ENTER algorithm, when for a selected entering variable we find only an instable leaving
             * variable, then the basis change is not performed. Instead, the entering candidate is rejected
             * and its test value is reduced, so that it will not be selected again immediately.
             */
            if (!instable && enterTest < -_thepricer!.PricingTolerance())
            {
                _instableEnterId = enterId;
                _instableEnterVal = enterTest;

                RejectEnter(enterId, enterTest / Num<R>.From(10.0), enterStat);
                _basis.Change(-1, none, null);
            }
            else
            {
                RejectEnter(enterId, enterTest, enterStat);
                _basis.Change(-1, none, null);
            }

            return false;
        }
        /*  No leaving vector has been selected from the basis. However, if the shift amount for the entering
         *  variable is bounded, it is flipped to the other bound (column representation only).
         */
        else if (!polish && leaveVal < Num<R>.Infinity && leaveVal > Num<R>.MinusInfinity)
        {
            Debug.Assert(Rep == Representation.Column);
            Debug.Assert(Spx.EQ(leaveVal, -enterMax, Num<R>.From(Epsilon())));

            _basis.Change(-1, enterId, enterVec);

            _theFvec.Value = leaveVal;
            _theFvec.Update();

            UngetEnterVal(enterId, enterStat, leaveVal, enterVec, ref objChange);

            // update objective funtion value
            UpdateNonbasicValue(objChange.Value);

            return false;
        }
        /*  No leaving vector has been selected from the basis and the entering variable is unbounded:
         *  the LP is unbounded (COLUMN) or infeasible (ROW).
         */
        else
        {
            RejectEnter(enterId, enterTest, enterStat);
            _basis.Change(-1, none, null);

            if (polish)
                return false;
            else if (_basis.LastUpdate() > 1)
            {
                spxout?.Msg(SPxOut.Verbosity.Info3, "IENTER01 factorization triggered in enter() for feasibility test\n");

                try
                {
                    Factorize();
                }
                catch (SPxStatusException e)
                {
                    // don't exit immediately but handle the singularity correctly
                    Debug.Assert(_basis.Status == SPxBasisStatus.Singular);

                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                    {
                        spxout.Out.Write("Caught exception in factorization: ").Write(e.What()).Endl();
                        spxout.End(old);
                    }
                }

                /* after a factorization, the entering column/row might not be infeasible or suboptimal anymore,
                 * hence we do not try to call leave(leaveIdx), but rather return to the main solving loop and
                 * call the pricer again
                 */
                return false;
            }

            /* do not exit with status infeasible or unbounded if there is only a very small violation
             * ROW: recompute the primal variables and activities for another, more precise, round of pricing
             */
            if (!_recomputedVectors && enterTest >= -_thepricer!.PricingTolerance())
            {
                spxout?.Msg(SPxOut.Verbosity.Info3, "IENTER11 clean up step to reduce numerical errors\n");

                _basis.CoSolve(_theCoPvec, _theCoPrhs);
                ComputePvec();
                ComputeCoTest();
                ComputeTest();

                /* only do this once per solve */
                _recomputedVectors = true;

                return false;
            }

            spxout?.Msg(SPxOut.Verbosity.Info3, "IENTER02 unboundedness/infeasibility found in enter()\n");

            if (Rep == Representation.Row)
            {
                ComputeDualfarkas4Row(leaveVal, enterId);
                SetBasisStatus(SPxBasisStatus.Infeasible);
            }
            /* else if (rep() == COLUMN) */
            else
            {
                ComputePrimalray4Col(leaveVal, enterId);
                SetBasisStatus(SPxBasisStatus.Unbounded);
            }

            return false;
        }
    }
}
