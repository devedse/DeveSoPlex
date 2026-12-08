// Port of leave.hpp (SoPlex 9.0.0): leaving simplex step.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    /// <summary>= SOPLEX_LOWSTAB as defined in spxfastrt.hpp</summary>
    private const double DefaultRejectLeaveTol = 1e-10;

    /// <summary>
    /// Vector fTest is set up for the leaving algorithm: it holds the feasibility violations of the basic
    /// variables (stored in theCoTest).
    /// </summary>
    public void ComputeFtest()
    {
        Debug.Assert(Type == SimplexType.Leave);

        R theeps = EnterTol();
        _mPricingViolUpToDate = true;
        _mPricingViolCoUpToDate = true;
        _mPricingViol = R.Zero;
        _mPricingViolCo = R.Zero;
        _mNumViol = 0;
        Infeasibilities.Clear();
        int sparsitythreshold = (int)(Num<R>.ToDouble(_sparsePricingFactor) * Dim());

        for (int i = 0; i < Dim(); ++i)
        {
            _theCoTest[i] = (_theFvec[i] > _theUBbound[i])
                ? _theUBbound[i] - _theFvec[i]
                : _theFvec[i] - _theLBbound[i];

            if (RemainingRoundsLeave == 0)
            {
                if (_theCoTest[i] < -theeps)
                {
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
                    RemainingRoundsLeave = DenseRounds;
                    SparsePricingLeave = false;
                    Infeasibilities.Clear();
                }
            }
            else if (_theCoTest[i] < -theeps)
            {
                _mPricingViol -= _theCoTest[i];
                _mNumViol++;
            }
        }

        if (!SparsePricingLeave)
        {
            if (RemainingRoundsLeave > 0)
                --RemainingRoundsLeave;
            else if (Infeasibilities.Size <= sparsitythreshold)
            {
                SparsePricingLeave = true;

                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                {
                    OStream os = spxout.Out;
                    int prec = os.Precision;

                    if (HyperPricingLeave)
                        os.Write(" --- using hypersparse pricing, ");
                    else
                        os.Write(" --- using sparse pricing, ");

                    os.Write("sparsity: ").SetW(6).Fixed().SetPrecision(4)
                        .Write(R.CreateTruncating(_mNumViol) / R.CreateTruncating(Dim()))
                        .Scientific().SetPrecision(prec).Endl();
                    spxout.End(old);
                }
            }
        }
    }

    /// <summary>update fTest after a change of fVec.</summary>
    public void UpdateFtest()
    {
        IdxSet idx = _theFvec.Idx;
        VectorBase<R> ftest = _theCoTest; // |== fTest()|
        Debug.Assert(ReferenceEquals(ftest, FTest()));

        Debug.Assert(Type == SimplexType.Leave);

        UpdateViols.Clear();
        R theeps = EnterTol();

        int[] idxMem = idx._idx;
        R[] ft = ftest.Values;
        R[] fv = _theFvec.Values;
        R[] ub = _theUBbound.Values;
        R[] lb = _theLBbound.Values;

        for (int j = idx.Size - 1; j >= 0; --j)
        {
            int i = Arr.At(idxMem, j);
            ref R fti = ref Arr.At(ft, i);

            if (_mPricingViolUpToDate && fti < -theeps)
                // violation was present before this iteration
                _mPricingViol += fti;

            R fvi = Arr.At(fv, i);
            R ubi = Arr.At(ub, i);
            fti = (fvi > ubi) ? ubi - fvi : fvi - Arr.At(lb, i);

            if (SparsePricingLeave && ftest[i] < -theeps)
            {
                Debug.Assert(RemainingRoundsLeave == 0);

                if (_mPricingViolUpToDate)
                    _mPricingViol -= ftest[i];

                if (IsInfeasible[i] == NotViolated)
                {
                    // this can cause problems - we cannot keep on adding indeces to infeasibilities,
                    // because they are not deleted in hyper mode...
                    Infeasibilities.AddIdx(i);
                    IsInfeasible[i] = Violated;
                }

                if (HyperPricingLeave)
                    UpdateViols.AddIdx(i);
            }
            else if (_mPricingViolUpToDate && ftest[i] < -theeps)
                _mPricingViol -= ftest[i];
        }

        // if boundflips were performed, we need to update these indices as well
        if (_boundflips > 0)
        {
            R eps = Num<R>.From(Epsilon());
            SSVectorBase<R> sv3 = _solveVector3!;

            for (int j = 0; j < sv3.Size; ++j)
            {
                if (R.Abs(sv3.Value(j)) > eps)
                {
                    int i = sv3.Index(j);

                    if (_mPricingViolUpToDate && ftest[i] < -theeps)
                        _mPricingViol += ftest[i];

                    ftest[i] = (_theFvec[i] > _theUBbound[i]) ? _theUBbound[i] - _theFvec[i] :
                        _theFvec[i] - _theLBbound[i];

                    if (SparsePricingLeave && ftest[i] < -theeps)
                    {
                        Debug.Assert(RemainingRoundsLeave == 0);

                        if (_mPricingViolUpToDate)
                            _mPricingViol -= ftest[i];

                        if (IsInfeasible[i] == 0)
                        {
                            Infeasibilities.AddIdx(i);
                            IsInfeasible[i] = 1; // C++: isInfeasible[i] = true
                        }
                    }
                    else if (_mPricingViolUpToDate && ftest[i] < -theeps)
                        _mPricingViol -= ftest[i];
                }
            }
        }
    }

    /// <summary>compute values for leaving variable (updates basis descriptor and objective change).</summary>
    protected void GetLeaveVals(int leaveIdx, out DescStatus leaveStat, out SPxId leaveId, out R leaveMax,
        out R leavebound, out int leaveNum, ref StableSum<R> objChange)
    {
        BasisDesc ds = _basis.Desc;
        leaveId = _basis.BaseId(leaveIdx);

        if (leaveId.IsSPxRowId)
        {
            leaveNum = Number(new SPxRowId(leaveId));
            leaveStat = ds.RowStatus(leaveNum);

            Debug.Assert(IsBasic(leaveStat));

            switch (leaveStat)
            {
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    ds.RowStatus(leaveNum) = _basis.DualRowStatus(leaveNum);
                    leavebound = R.Zero;
                    leaveMax = Num<R>.MinusInfinity;
                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Row);
                    ds.RowStatus(leaveNum) = _basis.DualRowStatus(leaveNum);
                    leavebound = R.Zero;
                    leaveMax = Num<R>.Infinity;
                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Row);
                    throw new SPxInternalCodeException("XLEAVE01 This should never happen.");

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Column);
                    ds.RowStatus(leaveNum) = DescStatus.PFixed;
                    Debug.Assert(Lhs(leaveNum) == Rhs(leaveNum));
                    leavebound = -Rhs(leaveNum);

                    if (_theFvec[leaveIdx] < _theLBbound[leaveIdx])
                        leaveMax = Num<R>.Infinity;
                    else
                        leaveMax = Num<R>.MinusInfinity;

                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Column);
                    ds.RowStatus(leaveNum) = DescStatus.POnUpper;
                    leavebound = -Rhs(leaveNum); // slack !!
                    leaveMax = Num<R>.Infinity;
                    objChange.Add(_theLRbound[leaveNum] * Rhs(leaveNum));
                    break;

                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    ds.RowStatus(leaveNum) = DescStatus.POnLower;
                    leavebound = -Lhs(leaveNum); // slack !!
                    leaveMax = Num<R>.MinusInfinity;
                    objChange.Add(_theURbound[leaveNum] * Lhs(leaveNum));
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Column);

                    if (_theFvec[leaveIdx] > _theLBbound[leaveIdx])
                    {
                        ds.RowStatus(leaveNum) = DescStatus.POnLower;
                        _theLRbound[leaveNum] = Num<R>.MinusInfinity;
                        leavebound = -Lhs(leaveNum); // slack !!
                        leaveMax = Num<R>.MinusInfinity;
                        objChange.Add(_theURbound[leaveNum] * Lhs(leaveNum));
                    }
                    else
                    {
                        ds.RowStatus(leaveNum) = DescStatus.POnUpper;
                        _theURbound[leaveNum] = Num<R>.Infinity;
                        leavebound = -Rhs(leaveNum); // slack !!
                        leaveMax = Num<R>.Infinity;
                        objChange.Add(_theLRbound[leaveNum] * Rhs(leaveNum));
                    }

                    break;

                default:
                    throw new SPxInternalCodeException("XLEAVE02 This should never happen.");
            }
        }
        else
        {
            Debug.Assert(leaveId.IsSPxColId);
            leaveNum = Number(new SPxColId(leaveId));
            leaveStat = ds.ColStatus(leaveNum);

            Debug.Assert(IsBasic(leaveStat));

            switch (leaveStat)
            {
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    ds.ColStatus(leaveNum) = _basis.DualColStatus(leaveNum);
                    leavebound = R.Zero;
                    leaveMax = Num<R>.MinusInfinity;
                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Row);
                    ds.ColStatus(leaveNum) = _basis.DualColStatus(leaveNum);
                    leavebound = R.Zero;
                    leaveMax = Num<R>.Infinity;
                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Row);
                    ds.ColStatus(leaveNum) = _basis.DualColStatus(leaveNum);

                    if (_theFvec[leaveIdx] < _theLBbound[leaveIdx])
                    {
                        leavebound = _theLBbound[leaveIdx];
                        leaveMax = Num<R>.MinusInfinity;
                    }
                    else
                    {
                        leavebound = _theUBbound[leaveIdx];
                        leaveMax = Num<R>.Infinity;
                    }

                    break;

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Column);
                    Debug.Assert(Upper(leaveNum) == Lower(leaveNum));
                    ds.ColStatus(leaveNum) = DescStatus.PFixed;
                    leavebound = Upper(leaveNum);
                    objChange.Add(MaxObj(leaveNum) * leavebound);

                    if (_theFvec[leaveIdx] < _theLBbound[leaveIdx])
                        leaveMax = Num<R>.Infinity;
                    else
                        leaveMax = Num<R>.MinusInfinity;

                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Column);
                    ds.ColStatus(leaveNum) = DescStatus.POnUpper;
                    leavebound = Upper(leaveNum);
                    objChange.Add(_theUCbound[leaveNum] * leavebound);
                    leaveMax = Num<R>.MinusInfinity;
                    break;

                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    ds.ColStatus(leaveNum) = DescStatus.POnLower;
                    leavebound = Lower(leaveNum);
                    objChange.Add(_theLCbound[leaveNum] * leavebound);
                    leaveMax = Num<R>.Infinity;
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Column);

                    if (_theFvec[leaveIdx] > _theUBbound[leaveIdx])
                    {
                        leaveMax = Num<R>.MinusInfinity;
                        leavebound = Upper(leaveNum);
                        objChange.Add(_theUCbound[leaveNum] * leavebound);
                        _theLCbound[leaveNum] = Num<R>.MinusInfinity;
                        ds.ColStatus(leaveNum) = DescStatus.POnUpper;
                    }
                    else
                    {
                        leaveMax = Num<R>.Infinity;
                        leavebound = Lower(leaveNum);
                        objChange.Add(_theLCbound[leaveNum] * leavebound);
                        _theUCbound[leaveNum] = Num<R>.Infinity;
                        ds.ColStatus(leaveNum) = DescStatus.POnLower;
                    }

                    break;

                default:
                    throw new SPxInternalCodeException("XLEAVE03 This should never happen.");
            }
        }
    }

    /// <summary>compute values for entering variable in the leaving algorithm.</summary>
    protected void GetLeaveVals2(R leaveMax, SPxId enterId, out R enterBound, out R newUBbound, out R newLBbound,
        out R newCoPrhs, ref StableSum<R> objChange)
    {
        BasisDesc ds = _basis.Desc;

        enterBound = R.Zero;

        if (enterId.IsSPxRowId)
        {
            int idx = Number(new SPxRowId(enterId));
            DescStatus enterStat = ds.RowStatus(idx);

            switch (enterStat)
            {
                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Row);

                    if (_thePvec.Delta[idx] * leaveMax < R.Zero)
                        newCoPrhs = _theLRbound[idx];
                    else
                        newCoPrhs = _theURbound[idx];

                    newUBbound = Num<R>.Infinity;
                    newLBbound = Num<R>.MinusInfinity;
                    ds.RowStatus(idx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    newUBbound = R.Zero;
                    newLBbound = Num<R>.MinusInfinity;
                    ds.RowStatus(idx) = DescStatus.POnLower;
                    newCoPrhs = _theLRbound[idx];
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Row);
                    newUBbound = Num<R>.Infinity;
                    newLBbound = R.Zero;
                    ds.RowStatus(idx) = DescStatus.POnUpper;
                    newCoPrhs = _theURbound[idx];
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Row);

                    if (leaveMax * _thePvec.Delta[idx] < R.Zero)
                    {
                        newUBbound = R.Zero;
                        newLBbound = Num<R>.MinusInfinity;
                        ds.RowStatus(idx) = DescStatus.POnLower;
                        newCoPrhs = _theLRbound[idx];
                    }
                    else
                    {
                        newUBbound = Num<R>.Infinity;
                        newLBbound = R.Zero;
                        ds.RowStatus(idx) = DescStatus.POnUpper;
                        newCoPrhs = _theURbound[idx];
                    }

                    break;

                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    ds.RowStatus(idx) = _basis.DualRowStatus(idx);

                    if (Lhs(idx) > Num<R>.MinusInfinity)
                        _theURbound[idx] = _theLRbound[idx];

                    newCoPrhs = _theLRbound[idx]; // slack !!
                    newUBbound = -Lhs(idx);
                    newLBbound = -Rhs(idx);
                    enterBound = -Rhs(idx);
                    objChange.Sub(newCoPrhs * Rhs(idx));
                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Column);
                    ds.RowStatus(idx) = _basis.DualRowStatus(idx);

                    if (Rhs(idx) < Num<R>.Infinity)
                        _theLRbound[idx] = _theURbound[idx];

                    newCoPrhs = _theURbound[idx]; // slack !!
                    newLBbound = -Rhs(idx);
                    newUBbound = -Lhs(idx);
                    enterBound = -Lhs(idx);
                    objChange.Sub(newCoPrhs * Lhs(idx));
                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Column);
                    throw new SPxInternalCodeException("XLEAVE04 This should never happen.");

                case DescStatus.PFixed:
                    Debug.Assert(Rep == Representation.Column);
                    Console.Error.WriteLine("ELEAVE54 ERROR! Tried to put a fixed row variable into the basis: idx=" + idx
                        + ", lhs=" + OStream.Format(Lhs(idx)) + ", rhs=" + OStream.Format(Rhs(idx)));
                    throw new SPxInternalCodeException("XLEAVE05 This should never happen.");

                default:
                    throw new SPxInternalCodeException("XLEAVE06 This should never happen.");
            }
        }
        else
        {
            Debug.Assert(enterId.IsSPxColId);
            int idx = Number(new SPxColId(enterId));
            DescStatus enterStat = ds.ColStatus(idx);

            switch (enterStat)
            {
                case DescStatus.DOnUpper:
                    Debug.Assert(Rep == Representation.Row);
                    newUBbound = R.Zero;
                    newLBbound = Num<R>.MinusInfinity;
                    ds.ColStatus(idx) = DescStatus.POnLower;
                    newCoPrhs = _theLCbound[idx];
                    break;

                case DescStatus.DOnLower:
                    Debug.Assert(Rep == Representation.Row);
                    newUBbound = Num<R>.Infinity;
                    newLBbound = R.Zero;
                    ds.ColStatus(idx) = DescStatus.POnUpper;
                    newCoPrhs = _theUCbound[idx];
                    break;

                case DescStatus.DFree:
                    Debug.Assert(Rep == Representation.Row);
                    newUBbound = Num<R>.Infinity;
                    newLBbound = Num<R>.MinusInfinity;
                    newCoPrhs = _theLCbound[idx];
                    ds.ColStatus(idx) = DescStatus.PFixed;
                    break;

                case DescStatus.DOnBoth:
                    Debug.Assert(Rep == Representation.Row);

                    if (leaveMax * _theCoPvec.Delta[idx] < R.Zero)
                    {
                        newUBbound = R.Zero;
                        newLBbound = Num<R>.MinusInfinity;
                        ds.ColStatus(idx) = DescStatus.POnLower;
                        newCoPrhs = _theLCbound[idx];
                    }
                    else
                    {
                        newUBbound = Num<R>.Infinity;
                        newLBbound = R.Zero;
                        ds.ColStatus(idx) = DescStatus.POnUpper;
                        newCoPrhs = _theUCbound[idx];
                    }

                    break;

                // primal/columnwise cases:
                case DescStatus.POnUpper:
                    Debug.Assert(Rep == Representation.Column);
                    ds.ColStatus(idx) = _basis.DualColStatus(idx);

                    if (Lower(idx) > Num<R>.MinusInfinity)
                        _theLCbound[idx] = _theUCbound[idx];

                    newCoPrhs = _theUCbound[idx];
                    newUBbound = Upper(idx);
                    newLBbound = Lower(idx);
                    enterBound = Upper(idx);
                    objChange.Sub(newCoPrhs * enterBound);
                    break;

                case DescStatus.POnLower:
                    Debug.Assert(Rep == Representation.Column);
                    ds.ColStatus(idx) = _basis.DualColStatus(idx);

                    if (Upper(idx) < Num<R>.Infinity)
                        _theUCbound[idx] = _theLCbound[idx];

                    newCoPrhs = _theLCbound[idx];
                    newUBbound = Upper(idx);
                    newLBbound = Lower(idx);
                    enterBound = Lower(idx);
                    objChange.Sub(newCoPrhs * enterBound);
                    break;

                case DescStatus.PFree:
                    Debug.Assert(Rep == Representation.Column);
                    ds.ColStatus(idx) = _basis.DualColStatus(idx);

                    if (_thePvec.Delta[idx] * leaveMax > R.Zero)
                        newCoPrhs = _theUCbound[idx];
                    else
                        newCoPrhs = _theLCbound[idx];

                    newUBbound = Upper(idx);
                    newLBbound = Lower(idx);
                    enterBound = R.Zero;
                    break;

                case DescStatus.PFixed:
                    Debug.Assert(Rep == Representation.Column);
                    Console.Error.WriteLine("ELEAVE56 ERROR! Tried to put a fixed column variable into the basis. idx=" + idx
                        + ", lower=" + OStream.Format(Lower(idx)) + ", upper=" + OStream.Format(Upper(idx)));
                    throw new SPxInternalCodeException("XLEAVE07 This should never happen.");

                default:
                    throw new SPxInternalCodeException("XLEAVE08 This should never happen.");
            }
        }
    }

    /// <summary>reject the leaving variable (restore its status and bounds).</summary>
    protected void RejectLeave(int leaveNum, SPxId leaveId, DescStatus leaveStat, SVectorBase<R>? newVec = null)
    {
        BasisDesc ds = _basis.Desc;

        if (leaveId.IsSPxRowId)
        {
            if (leaveStat == DescStatus.DOnBoth)
            {
                if (ds.RowStatus(leaveNum) == DescStatus.POnLower)
                    _theLRbound[leaveNum] = _theURbound[leaveNum];
                else
                    _theURbound[leaveNum] = _theLRbound[leaveNum];
            }

            ds.RowStatus(leaveNum) = leaveStat;
        }
        else
        {
            if (leaveStat == DescStatus.DOnBoth)
            {
                if (ds.ColStatus(leaveNum) == DescStatus.POnUpper)
                    _theLCbound[leaveNum] = _theUCbound[leaveNum];
                else
                    _theUCbound[leaveNum] = _theLCbound[leaveNum];
            }

            ds.ColStatus(leaveNum) = leaveStat;
        }
    }

    /// <summary>compute the primal ray (row representation).</summary>
    protected void ComputePrimalray4Row(R direction)
    {
        R sign = direction > R.Zero ? R.One : Num<R>.MinusOne;

        _primalRay.Clear();
        _primalRay.SetMax(CoPvec().Delta.Size);

        for (int i = 0; i < CoPvec().Delta.Size; ++i)
            _primalRay.Add(CoPvec().Delta.Index(i), sign * CoPvec().Delta.Value(i));
    }

    /// <summary>compute the dual farkas proof (column representation).</summary>
    protected void ComputeDualfarkas4Col(R direction)
    {
        R sign = direction > R.Zero ? Num<R>.MinusOne : R.One;

        _dualFarkas.Clear();
        _dualFarkas.SetMax(CoPvec().Delta.Size);

        for (int i = 0; i < CoPvec().Delta.Size; ++i)
            _dualFarkas.Add(CoPvec().Delta.Index(i), sign * CoPvec().Delta.Value(i));
    }

    /// <summary>
    /// Performs the leaving step of the simplex with basis position <paramref name="leaveIdx"/>
    /// (ratio test, basis change and update of the vectors). Returns true if the basis was changed.
    /// </summary>
    public bool Leave(int leaveIdx, bool polish = false)
    {
        Debug.Assert(leaveIdx < Dim() && leaveIdx >= 0);
        Debug.Assert(Type == SimplexType.Leave);
        Debug.Assert(_initialized);

        bool instable = _instableLeave;
        Debug.Assert(!instable || _instableLeaveNum >= 0);

        /*
          Before performing the actual basis update, we must determine, how this
          is to be accomplished.
          When using steepest edge pricing this solve is already performed by the pricer
        */
        if (_theCoPvec.Delta.IsSetup() && _theCoPvec.Delta.Size == 0)
            _basis.CoSolve(_theCoPvec.Delta, _unitVecs[leaveIdx]);

        SetupPupdate();

        Debug.Assert(_thePvec.IsConsistent());
        Debug.Assert(_theCoPvec.IsConsistent());

        SPxId none = new(); // invalid id used if leave fails
        StableSum<R> objChange = default; // amount of change in the objective function

        GetLeaveVals(leaveIdx, out DescStatus leaveStat, out SPxId leaveId, out R leaveMax, out R leavebound,
            out int leaveNum, ref objChange);

        if (!polish && _mNumCycle > _mMaxCycle)
        {
            if (leaveMax > R.Zero)
                PerturbMaxLeave();
            else
                PerturbMinLeave();

            // perturbation invalidates the currently stored nonbasic value
            ForceRecompNonbasicValue();
        }

        R enterVal = leaveMax;
        _boundflips = 0;
        R oldShift = _theShift;
        SPxId enterId = _theratiotester!.SelectEnter(ref enterVal, leaveIdx, polish);

        if (Spx.NE(_theShift, oldShift, Num<R>.From(_tolerances!.Epsilon)))
            ForceRecompNonbasicValue();

        Debug.Assert(!enterId.IsValid || !IsBasic(enterId));

        _instableLeaveNum = -1;
        _instableLeave = false;

        /*
          No variable could be selected to enter the basis and even the leaving variable is unbounded.
        */
        if (!enterId.IsValid)
        {
            RejectLeave(leaveNum, leaveId, leaveStat);
            _basis.Change(-1, none, null);
            objChange = default; // the nonbasicValue is not supposed to be updated in this case

            if (polish)
                return false;

            if (Spx.NE(enterVal, leaveMax, Num<R>.From(_tolerances.Epsilon)))
            {
                if (!instable && _theCoTest[leaveIdx] < -_thepricer!.PricingTolerance())
                {
                    _instableLeaveNum = leaveIdx;
                    // Note: These changes do not survive a refactorization
                    _instableLeaveVal = _theCoTest[leaveIdx];
                    _theCoTest[leaveIdx] = _instableLeaveVal / Num<R>.From(10.0);

                    return false;
                }
            }

            if (_basis.LastUpdate() > 1)
            {
                spxout?.Msg(SPxOut.Verbosity.Info3, "ILEAVE01 factorization triggered in leave() for feasibility test\n");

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

                /* after a factorization, the leaving column/row might not be infeasible or suboptimal anymore,
                 * hence we do not try to call leave(leaveIdx), but rather return to the main solving loop and
                 * call the pricer again
                 */
                return false;
            }

            /* do not exit with status infeasible or unbounded if there is only a very small violation */
            if (!_recomputedVectors && _theCoTest[leaveIdx] >= -_thepricer!.PricingTolerance())
            {
                spxout?.Msg(SPxOut.Verbosity.Info3, "ILEAVE11 clean up step to reduce numerical errors\n");

                ComputeFrhs();
                _basis.Solve(_theFvec, _theFrhs);
                ComputeFtest();

                /* only do this once per solve */
                _recomputedVectors = true;

                return false;
            }

            spxout?.Msg(SPxOut.Verbosity.Info3, "ILEAVE02 unboundedness/infeasibility found in leave()\n");

            if (Rep != Representation.Column)
            {
                ComputePrimalray4Row(enterVal);
                SetBasisStatus(SPxBasisStatus.Unbounded);
            }
            else
            {
                ComputeDualfarkas4Col(enterVal);
                SetBasisStatus(SPxBasisStatus.Infeasible);
            }

            return false;
        }
        else
        {
            /*
              If an entering variable has been found, a regular basis update is to be performed.
              C++ tests `enterId != this->baseId(leaveIdx)`, but SPxId::operator!= compares addresses, so the
              condition is always true; the else branch below is dead code (kept for completeness).
            */
            bool regularUpdate = true;

            if (regularUpdate)
            {
                SVectorBase<R> newVector = EnterVector(enterId);

                // update feasibility vectors
                if (_solveVector2 != null && _solveVector3 != null)
                {
                    Debug.Assert(_solveVector2.IsConsistent());
                    Debug.Assert(_solveVector2rhs!.IsSetup());
                    Debug.Assert(_solveVector3.IsConsistent());
                    Debug.Assert(_solveVector3rhs!.IsSetup());
                    Debug.Assert(_boundflips > 0);
                    _basis.Solve4update(_theFvec.Delta, _solveVector2, _solveVector3, newVector,
                        _solveVector2rhs!, _solveVector3rhs!);

                    // perform update of basic solution
                    _primVec.MinusAssign(_solveVector3);
                    _totalboundflips += _boundflips;
                }
                else if (_solveVector2 != null)
                {
                    Debug.Assert(_solveVector2.IsConsistent());
                    Debug.Assert(_solveVector2rhs!.IsSetup());

                    _basis.Solve4update(_theFvec.Delta, _solveVector2, newVector, _solveVector2rhs!);
                }
                else if (_solveVector3 != null)
                {
                    Debug.Assert(_solveVector3.IsConsistent());
                    Debug.Assert(_solveVector3rhs!.IsSetup());
                    Debug.Assert(_boundflips > 0);

                    _basis.Solve4update(_theFvec.Delta, _solveVector3, newVector, _solveVector3rhs!);

                    // perform update of basic solution
                    _primVec.MinusAssign(_solveVector3);
                    _totalboundflips += _boundflips;
                }
                else
                    _basis.Solve4update(_theFvec.Delta, newVector);

                R rejectTreshold = Num<R>.From(_tolerances.ScaleAccordingToEpsilon(DefaultRejectLeaveTol));

                if (R.Abs(_theFvec.Delta[leaveIdx]) < rejectTreshold)
                {
                    if (instable)
                    {
                        /* We are in the case that for all leaving variables only instable entering variables
                         * were found: Thus, above we already accepted such an instable entering variable. Now
                         * even this seems to be impossible, thus we conclude unboundedness/infeasibility.
                         */
                        spxout?.Msg(SPxOut.Verbosity.Info3, "ILEAVE03 unboundedness/infeasibility found in leave()\n");

                        RejectLeave(leaveNum, leaveId, leaveStat);
                        _basis.Change(-1, none, null);
                        objChange = default; // the nonbasicValue is not supposed to be updated in this case

                        if (Rep == Representation.Row)
                        {
                            ComputePrimalray4Row(enterVal);
                            SetBasisStatus(SPxBasisStatus.Unbounded);
                        }
                        else
                        {
                            ComputeDualfarkas4Col(enterVal);
                            SetBasisStatus(SPxBasisStatus.Infeasible);
                        }

                        return false;
                    }
                    else
                    {
                        _theFvec.Delta.Clear();
                        RejectLeave(leaveNum, leaveId, leaveStat, newVector);
                        _basis.Change(-1, none, null);
                        objChange = default; // the nonbasicValue is not supposed to be updated in this case

                        // Note: These changes do not survive a refactorization
                        _theCoTest[leaveIdx] *= Num<R>.From(0.01);

                        return false;
                    }
                }

                //      process leaving variable
                if (leavebound > Num<R>.From(Epsilon()) || leavebound < Num<R>.From(-Epsilon()))
                    _theFrhs.MultAdd(-leavebound, _basis.BaseVec(leaveIdx));

                //      process entering variable
                R enterBound;
                R newUBbound;
                R newLBbound;
                R newCoPrhs;

                try
                {
                    GetLeaveVals2(leaveMax, enterId, out enterBound, out newUBbound, out newLBbound, out newCoPrhs,
                        ref objChange);
                }
                catch (SPxException)
                {
                    RejectLeave(leaveNum, leaveId, leaveStat);
                    _basis.Change(-1, none, null);
                    objChange = default; // the nonbasicValue is not supposed to be updated in this case
                    throw;
                }

                _theUBbound[leaveIdx] = newUBbound;
                _theLBbound[leaveIdx] = newLBbound;
                _theCoPrhs[leaveIdx] = newCoPrhs;

                if (enterBound > Num<R>.From(Epsilon()) || enterBound < Num<R>.From(-Epsilon()))
                    _theFrhs.MultAdd(enterBound, newVector);

                // update pricing vectors
                _theCoPvec.Value = enterVal;
                _thePvec.Value = enterVal;

                if (enterVal > Num<R>.From(Epsilon()) || enterVal < Num<R>.From(-Epsilon()))
                    DoPupdate();

                // update feasibility vector
                _theFvec.Value = -(_theFvec[leaveIdx] - leavebound) / _theFvec.Delta[leaveIdx];
                _theFvec.Update();
                _theFvec[leaveIdx] = enterBound - _theFvec.Value;
                UpdateFtest();

                // update objective funtion value
                UpdateNonbasicValue(objChange.Value);

                //  change basis matrix
                _basis.Change(leaveIdx, enterId, newVector, _theFvec.Delta);
            }
            /*
              No entering vector has been selected from the basis. However, if the shift amount for |coPvec| is
              bounded, we are in the case, that the entering variable is moved from one bound to its other,
              before any of the basis feasibility variables reaches their bound. This may only happen in
              primal/columnwise case with upper and lower bounds on variables.
            */
            else
            {
                // @todo update obj function value here!!!
                Debug.Assert(Rep == Representation.Row);
                BasisDesc ds = _basis.Desc;

                _basis.Change(leaveIdx, none, null);

                if (leaveStat == DescStatus.POnUpper)
                {
                    if (leaveId.IsSPxRowId)
                    {
                        ds.RowStatus(leaveNum) = DescStatus.POnLower;
                        _theCoPrhs[leaveIdx] = _theLRbound[leaveNum];
                    }
                    else
                    {
                        ds.ColStatus(leaveNum) = DescStatus.POnLower;
                        _theCoPrhs[leaveIdx] = _theLCbound[leaveNum];
                    }

                    _theUBbound[leaveIdx] = R.Zero;
                    _theLBbound[leaveIdx] = Num<R>.MinusInfinity;
                }
                else
                {
                    Debug.Assert(leaveStat == DescStatus.POnLower);

                    if (leaveId.IsSPxRowId)
                    {
                        ds.RowStatus(leaveNum) = DescStatus.POnUpper;
                        _theCoPrhs[leaveIdx] = _theURbound[leaveNum];
                    }
                    else
                    {
                        ds.ColStatus(leaveNum) = DescStatus.POnUpper;
                        _theCoPrhs[leaveIdx] = _theUCbound[leaveNum];
                    }

                    _theUBbound[leaveIdx] = Num<R>.Infinity;
                    _theLBbound[leaveIdx] = R.Zero;
                }

                // update copricing vector
                _theCoPvec.Value = enterVal;
                _thePvec.Value = enterVal;

                if (enterVal > Num<R>.From(Epsilon()) || enterVal < Num<R>.From(-Epsilon()))
                    DoPupdate();

                // update feasibility vectors
                _theFvec.Value = R.Zero;
                Debug.Assert(_theCoTest[leaveIdx] < R.Zero);
                _mPricingViol += _theCoTest[leaveIdx];
                _theCoTest[leaveIdx] *= Num<R>.MinusOne;
            }

            if ((leaveMax > EnterTol() && enterVal <= EnterTol()) || (leaveMax < -EnterTol() && enterVal >= -EnterTol()))
            {
                if ((_theUBbound[leaveIdx] < Num<R>.Infinity || _theLBbound[leaveIdx] > Num<R>.MinusInfinity)
                    && leaveStat != DescStatus.PFree
                    && leaveStat != DescStatus.DFree)
                {
                    _mNumCycle++;
                    _leaveCycles++;
                }
            }
            else
                _mNumCycle /= 2;

            return true;
        }
    }
}
