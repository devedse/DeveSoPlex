// Port of spxsolve.hpp (SoPlex 9.0.0): main simplex loop, solution access, termination.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    private const int MaxCycles = 400;
    private const int MaxStalls = 10000;
    private const int MaxStallRecovers = 10;
    private const int MaxRefacPivots = 10;

    /// <summary>check for numerical violations (returns true if the precision is reached).</summary>
    protected virtual bool PrecisionReached(ref R newpricertol)
    {
        QualRedCostViolation(out R maxViolRedCost, out R sumViolRedCost);
        QualBoundViolation(out R maxViolBounds, out R sumViolBounds);
        QualConstraintViolation(out R maxViolConst, out R sumViolConst);

        // is the solution good enough ?
        bool reached = maxViolRedCost < Num<R>.From(_tolerances!.FloatingPointOpttol)
                       && maxViolBounds < Num<R>.From(_tolerances.FloatingPointFeastol)
                       && maxViolConst < Num<R>.From(_tolerances.FloatingPointFeastol);

        if (!reached)
        {
            newpricertol = _thepricer!.PricingTolerance() / Num<R>.From(10.0);

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
            {
                spxout.Out.Write("Precision not reached: Pricer tolerance = ").Write(_thepricer.PricingTolerance())
                    .Write(" new tolerance = ").Write(newpricertol).Endl()
                    .Write(" maxViolRedCost= ").Write(maxViolRedCost)
                    .Write(" maxViolBounds= ").Write(maxViolBounds)
                    .Write(" maxViolConst= ").Write(maxViolConst).Endl()
                    .Write(" sumViolRedCost= ").Write(sumViolRedCost)
                    .Write(" sumViolBounds= ").Write(sumViolBounds)
                    .Write(" sumViolConst= ").Write(sumViolConst).Endl();
                spxout.End(old);
            }
        }

        return reached;
    }

    /// <summary>determine ranges of problem values for bounds, sides and objective to assess numerical difficulties</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected void CalculateProblemRanges()
    {
        // only collect absolute values
        R minobj = Num<R>.Infinity;
        R maxobj = R.Zero;
        R minbound = Num<R>.Infinity;
        R maxbound = R.Zero;
        R minside = Num<R>.Infinity;
        R maxside = R.Zero;

        // get min and max absolute values of bounds and objective
        for (int j = 0; j < NCols; ++j)
        {
            R abslow = R.Abs(Lower(j));
            R absupp = R.Abs(Lower(j)); // sic! (C++ uses lower here)
            R absobj = R.Abs(Obj(j));

            if (abslow < Num<R>.Infinity)
            {
                minbound = Spx.Min(minbound, abslow);
                maxbound = Spx.Max(maxbound, abslow);
            }

            if (absupp < Num<R>.Infinity)
            {
                minbound = Spx.Min(minbound, absupp);
                maxbound = Spx.Max(maxbound, absupp);
            }

            minobj = Spx.Min(minobj, absobj);
            maxobj = Spx.Max(maxobj, absobj);
        }

        // get min and max absoulte values of sides
        for (int i = 0; i < NRows; ++i)
        {
            R abslhs = R.Abs(Lhs(i));
            R absrhs = R.Abs(Rhs(i));

            if (abslhs > Num<R>.Infinity) // sic! (C++)
            {
                minside = Spx.Min(minside, abslhs);
                maxside = Spx.Max(maxside, abslhs);
            }

            if (absrhs < Num<R>.Infinity)
            {
                minside = Spx.Min(minside, absrhs);
                maxside = Spx.Max(maxside, absrhs);
            }
        }

        _boundrange = maxbound - minbound;
        _siderange = maxside - minside;
        _objrange = maxobj - minobj;
    }

    /// <summary>solve loaded LP.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual SPxSolverStatus Solve(Func<bool>? interrupt = null, bool polish = true)
    {
        SPxId enterId;
        int leaveNum;
        int loopCount = 0;
        R minShift = Num<R>.Infinity;
        int cycleCount = 0;
        bool priced = false;
        R lastDelta = R.One;

        // store the last (primal or dual) feasible objective value to recover/abort in case of stalling
        R stallRefValue;
        R stallRefShift;
        int stallRefIter;
        int stallNumRecovers;

        // variables for storing the basis during the simplex iterations (precision boosting)
        int timesBasisWasStored = 0;
        bool storeBasisFreqLog = true;

        _recomputedVectors = false;

        if (Dim() <= 0 && CoDim() <= 0) // no problem loaded
        {
            _mStatus = SPxSolverStatus.NoProblem;
            throw new SPxStatusException("XSOLVE01 No Problem loaded");
        }

        if (SlinSolver() == null) // linear system solver is required.
        {
            _mStatus = SPxSolverStatus.NoSolver;
            throw new SPxStatusException("XSOLVE02 No Solver loaded");
        }

        if (_thepricer == null) // pricer is required.
        {
            _mStatus = SPxSolverStatus.NoPricer;
            throw new SPxStatusException("XSOLVE03 No Pricer loaded");
        }

        if (_theratiotester == null) // ratiotester is required.
        {
            _mStatus = SPxSolverStatus.NoRatioTester;
            throw new SPxStatusException("XSOLVE04 No RatioTester loaded");
        }

        _theTime.Reset();
        _theTime.Start();

        _mNumCycle = 0;
        _basis._iterCount = 0;
        _basis._lastIterCount = 0;
        _basis._iterDegenCheck = 0;

        if (!IsInitialized)
        {
            // C++: theLP->status() is the solver status here
            if (_thestarter != null && Status() != SPxSolverStatus.Regular && Status() == SPxSolverStatus.NoProblem)
                _thestarter.Generate(this);

            Init();

            // Inna/Tobi: init might fail, if the basis is singular
            if (!IsInitialized)
            {
                Debug.Assert(_basis.Status == SPxBasisStatus.Singular);
                _mStatus = SPxSolverStatus.Unknown;
                return Status();
            }
        }

        // setType(type());

        if (!_basis._matrixIsSetup)
            _basis.Load(this);

        Debug.Assert(_thepricer.Solver() == this);
        Debug.Assert(_theratiotester.Solver() == this);

        // maybe this should be done in init() ?
        _thepricer.SetType(Type);
        _theratiotester.SetType(Type);

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var oldv0))
        {
            spxout.Out.Write("starting value = ").Write(Value()).Endl()
                .Write("starting shift = ").Write(Shift()).Endl();
            spxout.End(oldv0);
        }

        if (_basis.Status == SPxBasisStatus.Optimal)
            SetBasisStatus(SPxBasisStatus.Regular);

        _mStatus = SPxSolverStatus.Running;
        bool stop = Terminate();
        _leaveCount = 0;
        _enterCount = 0;
        _primalCount = 0;
        _polishCount = 0;
        _boundflips = 0;
        _totalboundflips = 0;
        _enterCycles = 0;
        _leaveCycles = 0;
        _primalDegenSum = R.Zero;
        _dualDegenSum = R.Zero;

        MultSparseCalls = 0;
        MultFullCalls = 0;
        MultColwiseCalls = 0;
        MultUnsetupCalls = 0;

        stallNumRecovers = 0;

        // save the current basis and tolerance; if we run into a singular basis, we will restore it and try
        // with tighter tolerance
        SimplexType tightenedtype = Type;
        bool tightened = false;

        _oldBasisStatusRows.ReSize(NRows);
        _oldBasisStatusCols.ReSize(NCols);

        while (!stop)
        {
            var regulardesc = new BasisDesc(_basis.Desc);

            // we need to reset these pointers to avoid unnecessary/wrong solves in leave() or enter()
            _solveVector2 = null;
            _solveVector3 = null;
            _coSolveVector2 = null;
            _coSolveVector3 = null;

            UpdateViols.Clear();
            UpdateViolsCo.Clear();

            try
            {
                if (Type == SimplexType.Enter)
                {
                    ForceRecompNonbasicValue();

                    int enterCycleCount = 0;
                    int enterFacPivotCount = 0;

                    _instableEnterVal = R.Zero;
                    _instableEnterId = new SPxId();
                    _instableEnter = false;

                    stallRefIter = _basis.Iteration() - 1;
                    stallRefShift = Shift();
                    stallRefValue = Value();

                    // in the entering algorithm, entertol() should be satisfied by the initial basis
                    R maxpricertol = LeaveTol();
                    R minpricertol = Num<R>.From(0.01) * maxpricertol;

                    _thepricer.SetPricingTolerance(maxpricertol);
                    priced = false;

                    // to avoid shifts we restrict tolerances in the ratio test
                    if (loopCount > 0)
                    {
                        lastDelta = lastDelta < EnterTol() ? lastDelta : EnterTol();
                        lastDelta *= Num<R>.From(0.01);
                        _theratiotester.SetDelta(lastDelta);
                        Debug.Assert(_theratiotester.GetDelta() > R.Zero);
                    }
                    else
                    {
                        lastDelta = R.One;
                        _theratiotester.SetDelta(EnterTol());
                    }

                    PrintDisplayLine(true);

                    do
                    {
                        PrintDisplayLine();

                        // if it is time to store the basis, store it
                        if (_solvingForBoosted)
                        {
                            if ((storeBasisFreqLog && Iterations() == Math.Pow(2, timesBasisWasStored) - 1)
                                || (!storeBasisFreqLog && Iterations() % _storeBasisSimplexFreq == 0))
                            {
                                // switch off storeBasisFreqLog if 2^timesBasisWasStored becomes too big
                                if (storeBasisFreqLog && Math.Pow(2, timesBasisWasStored) > _storeBasisSimplexFreq)
                                    storeBasisFreqLog = false;

                                GetBasis(_oldBasisStatusRows.Data, _oldBasisStatusCols.Data, _oldBasisStatusRows.Size, _oldBasisStatusCols.Size);
                                timesBasisWasStored++;
                            }
                        }

                        enterId = _thepricer.SelectEnter();

                        if (!enterId.IsValid && _instableEnterId.IsValid && _basis.LastUpdate() == 0)
                        {
                            // no entering variable was found, but because of valid instableEnterId we know
                            // that this is due to the scaling of the test values. Thus, we use
                            // instableEnterId and SPxFastRT<R>::selectEnter shall accept even an instable
                            // leaving variable.
                            spxout?.Msg(SPxOut.Verbosity.Info3, " --- trying instable enter iteration\n");

                            enterId = _instableEnterId;
                            _instableEnter = true;
                            // we also need to reset the test() or coTest() value for getEnterVals()
                            Debug.Assert(_instableEnterVal < R.Zero);

                            if (enterId.IsSPxColId)
                            {
                                int idx = Number(new SPxColId(enterId));

                                if (Rep == Representation.Column)
                                {
                                    _theTest[idx] = _instableEnterVal;

                                    if (SparsePricingEnterCo && IsInfeasibleCo[idx] == (int)ViolationType.NotViolated)
                                    {
                                        InfeasibilitiesCo.AddIdx(idx);
                                        IsInfeasibleCo[idx] = (int)ViolationType.Violated;
                                    }

                                    if (HyperPricingEnter)
                                        UpdateViolsCo.AddIdx(idx);
                                }
                                else
                                {
                                    _theCoTest[idx] = _instableEnterVal;

                                    if (SparsePricingEnter && IsInfeasible[idx] == (int)ViolationType.NotViolated)
                                    {
                                        Infeasibilities.AddIdx(idx);
                                        IsInfeasible[idx] = (int)ViolationType.Violated;
                                    }

                                    if (HyperPricingEnter)
                                        UpdateViols.AddIdx(idx);
                                }
                            }
                            else
                            {
                                int idx = Number(new SPxRowId(enterId));

                                if (Rep == Representation.Column)
                                {
                                    _theCoTest[idx] = _instableEnterVal;

                                    if (SparsePricingEnter && IsInfeasible[idx] == (int)ViolationType.NotViolated)
                                    {
                                        Infeasibilities.AddIdx(idx);
                                        IsInfeasible[idx] = (int)ViolationType.Violated;
                                    }

                                    if (HyperPricingEnter)
                                        UpdateViols.AddIdx(idx);
                                }
                                else
                                {
                                    _theTest[idx] = _instableEnterVal;

                                    if (SparsePricingEnterCo && IsInfeasibleCo[idx] == (int)ViolationType.NotViolated)
                                    {
                                        InfeasibilitiesCo.AddIdx(idx);
                                        IsInfeasibleCo[idx] = (int)ViolationType.Violated;
                                    }

                                    if (HyperPricingEnter)
                                        UpdateViolsCo.AddIdx(idx);
                                }
                            }
                        }
                        else
                        {
                            _instableEnter = false;
                        }

                        if (!enterId.IsValid)
                        {
                            // we are not infeasible and have no shift
                            if (Shift() <= Num<R>.From(Epsilon())
                                && (_basis.Status == SPxBasisStatus.Regular
                                    || _basis.Status == SPxBasisStatus.Dual
                                    || _basis.Status == SPxBasisStatus.Primal))
                            {
                                R newpricertol = minpricertol;

                                // refactorize to eliminate accumulated errors from LU updates
                                FactorizeAndRecompute();

                                // is the solution good enough ?
                                // max three times reduced
                                if (_thepricer.PricingTolerance() > minpricertol && !PrecisionReached(ref newpricertol))
                                {
                                    // no
                                    // we reduce the pricing tolerance. Note that if the pricing does not find a candiate
                                    // with the reduced tolerance, we quit, regardless of the violations.
                                    if (newpricertol < minpricertol)
                                        newpricertol = minpricertol;

                                    _thepricer.SetPricingTolerance(newpricertol);

                                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                                    {
                                        spxout.Out.Write(" --- setting pricer tolerance to ").Write(_thepricer.PricingTolerance()).Endl();
                                        spxout.End(old);
                                    }
                                }
                            }

                            // if the factorization is not fresh, we better refactorize and call the pricer again; however, this can
                            // create cycling, so it is performed only a limited number of times per ENTER round
                            if (_basis.LastUpdate() > 0 && enterFacPivotCount < MaxRefacPivots)
                            {
                                spxout?.Msg(SPxOut.Verbosity.Info3, " --- solve(enter) triggers refactorization\n");

                                Factorize();

                                // if the factorization was found out to be singular, we have to quit
                                if (_basis.Status < SPxBasisStatus.Regular)
                                {
                                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                                    {
                                        spxout.Out.Write("Something wrong with factorization, Basis status: ").Write((int)_basis.Status).Endl();
                                        spxout.End(old);
                                    }

                                    stop = true;
                                    break;
                                }

                                // call pricer again
                                enterId = _thepricer.SelectEnter();

                                // count how often the pricer has found something only after refactorizing
                                if (enterId.IsValid)
                                    enterFacPivotCount++;
                            }

                            if (!enterId.IsValid)
                            {
                                priced = true;
                                break;
                            }
                        }

                        // check if we have iterations left
                        if (_maxIters >= 0 && Iterations() >= _maxIters)
                        {
                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                            {
                                spxout.Out.Write(" --- maximum number of iterations (").Write(_maxIters).Write(") reached").Endl();
                                spxout.End(old);
                            }

                            _mStatus = SPxSolverStatus.AbortIter;
                            stop = true;
                            break;
                        }

                        if (interrupt != null && interrupt())
                        {
                            spxout?.Msg(SPxOut.Verbosity.Info2, " --- aborted due to interrupt signal\n");
                            _mStatus = SPxSolverStatus.AbortTime;
                            stop = true;
                            break;
                        }

                        Enter(ref enterId);
                        Debug.Assert(TestBoundsOk());
                        _thepricer.Entered4(_basis.LastEntered(), _basis.LastIndex());

                        // if the basis status is infeasible or unbounded, we can unshift
                        if (_basis.Status == SPxBasisStatus.Unbounded || _basis.Status == SPxBasisStatus.Infeasible)
                            UnShift();

                        // in the entering algorithm, we can only detect unboundedness with a zero shift
                        if (Rep == Representation.Column && _basis.Status == SPxBasisStatus.Unbounded && Shift() > Num<R>.From(Epsilon()))
                        {
                            spxout?.Msg(SPxOut.Verbosity.Info2, " --- cannot detect unboundedness while shift > 0\n");
                            SetBasisStatus(SPxBasisStatus.Regular);
                            break;
                        }

                        stop = Terminate();
                        ClearUpdateVecs();

                        if (_basis.LastEntered().IsValid)
                            enterCycleCount = 0;
                        else if (_basis.Status != SPxBasisStatus.Infeasible && _basis.Status != SPxBasisStatus.Unbounded)
                        {
                            enterCycleCount++;

                            if (enterCycleCount > MaxCycles)
                            {
                                spxout?.Msg(SPxOut.Verbosity.Info2, " --- abort solving due to cycling in entering algorithm\n");
                                _mStatus = SPxSolverStatus.AbortCycling;
                                stop = true;
                            }
                        }

                        // only if the basis has really changed, increase the iteration counter; this is not the case when only
                        // a bound flip occurred
                        if (_basis.LastIndex() >= 0)
                        {
                            _enterCount++;
                            Debug.Assert(_basis.LastEntered().IsValid);
                        }

                        // check every MAXSTALLS iterations whether shift and objective value have not changed
                        if ((_basis.Iteration() - stallRefIter) % MaxStalls == 0 && _basis.Status != SPxBasisStatus.Infeasible)
                        {
                            if (R.CreateTruncating(-(int)Rep * (int)Sense()) * (stallRefValue - Value()) + (stallRefShift - Shift()) <= Num<R>.From(Epsilon()))
                            {
                                if (stallNumRecovers < MaxStallRecovers)
                                {
                                    // try to recover by switching algorithm up to MAXSTALLRECOVERS times
                                    spxout?.Msg(SPxOut.Verbosity.Info3, " --- stalling detected - trying to recover by switching to LEAVING algorithm.\n");
                                    ++stallNumRecovers;
                                    break;
                                }
                                else
                                {
                                    // giving up
                                    spxout?.Msg(SPxOut.Verbosity.Info2, " --- abort solving due to stalling in entering algorithm.\n");
                                    _mStatus = SPxSolverStatus.AbortCycling;
                                    stop = true;
                                }
                            }
                            else
                            {
                                // merely update reference values
                                stallRefIter = _basis.Iteration() - 1;
                                stallRefShift = Shift();
                                stallRefValue = Value();
                            }
                        }
                    }
                    while (!stop);

                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var oldv1))
                    {
                        spxout.Out.Write(" --- enter finished. iteration: ").Write(_basis.Iteration())
                            .Write(", value: ").Write(Value())
                            .Write(", shift: ").Write(Shift())
                            .Write(", epsilon: ").Write(Epsilon())
                            .Write(", feastol: ").Write(_tolerances!.FloatingPointFeastol)
                            .Write(", opttol: ").Write(_tolerances.FloatingPointOpttol).Endl()
                            .Write("ISOLVE56 stop: ").Write(stop)
                            .Write(", basis status: ").Write((int)_basis.Status).Write(" (").Write((int)_basis.Status).Write(")")
                            .Write(", solver status: ").Write((int)_mStatus).Write(" (").Write((int)_mStatus).Write(")").Endl();
                        spxout.End(oldv1);
                    }

                    if (!stop)
                    {
                        // we are not infeasible and have no shift
                        if (Shift() <= Num<R>.From(Epsilon()))
                        {
                            // We are at the end of the entering algorithm.
                            UnShift();

                            R maxinfeas = MaxInfeas();
                            R maxsubopt = MaxSubopt();

                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                            {
                                spxout.Out.Write(" --- maxInfeas: ").Write(maxinfeas)
                                    .Write(", maxSubopt: ").Write(maxsubopt)
                                    .Write(", shift: ").Write(Shift())
                                    .Write(", entertol: ").Write(EnterTol()).Endl();
                                spxout.End(old);
                            }

                            // Not infeasible ?
                            if (priced && maxinfeas + Shift() <= EnterTol() && maxsubopt <= LeaveTol())
                            {
                                SetBasisStatus(SPxBasisStatus.Optimal);
                                _mStatus = SPxSolverStatus.Optimal;
                                break;
                            }
                            else if (loopCount > 2)
                            {
                                // calculate problem ranges if not done already
                                if (_boundrange == R.Zero || _siderange == R.Zero || _objrange == R.Zero)
                                    CalculateProblemRanges();

                                if (Spx.Max(Spx.Max(_boundrange, _siderange), _objrange) >= Num<R>.From(1e9) && !_solvingForBoosted)
                                {
                                    SPxOut.SetScientific(spxout!.GetCurrentStream(), 0);

                                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
                                    {
                                        spxout.Out.Write(" --- termination despite violations (numerical difficulties,")
                                            .Write(" bound range = ").Write(_boundrange)
                                            .Write(", side range = ").Write(_siderange)
                                            .Write(", obj range = ").Write(_objrange)
                                            .Write(")").Endl();
                                        spxout.End(old2);
                                    }

                                    SetBasisStatus(SPxBasisStatus.Optimal);
                                    _mStatus = SPxSolverStatus.Optimal;
                                    break;
                                }
                                else
                                {
                                    _mStatus = SPxSolverStatus.AbortCycling;
                                    throw new SPxStatusException("XSOLVE14 Abort solving due to looping");
                                }
                            }

                            loopCount++;
                        }

                        SetType(SimplexType.Leave);
                        Init();
                        _thepricer.SetType(Type);
                        _theratiotester.SetType(Type);
                    }
                }
                else
                {
                    Debug.Assert(Type == SimplexType.Leave);

                    ForceRecompNonbasicValue();

                    int leaveCycleCount = 0;
                    int leaveFacPivotCount = 0;

                    _instableLeaveNum = -1;
                    _instableLeave = false;
                    _instableLeaveVal = R.Zero;

                    stallRefIter = _basis.Iteration() - 1;
                    stallRefShift = Shift();
                    stallRefValue = Value();

                    // in the leaving algorithm, leavetol() should be satisfied by the initial basis
                    R maxpricertol = EnterTol();
                    R minpricertol = Num<R>.From(0.01) * maxpricertol;

                    _thepricer.SetPricingTolerance(maxpricertol);
                    priced = false;

                    // to avoid shifts we restrict tolerances in the ratio test
                    if (loopCount > 0)
                    {
                        lastDelta = lastDelta < LeaveTol() ? lastDelta : LeaveTol();
                        lastDelta *= Num<R>.From(0.01);
                        _theratiotester.SetDelta(lastDelta);
                        Debug.Assert(_theratiotester.GetDelta() > R.Zero);
                    }
                    else
                    {
                        lastDelta = R.One;
                        _theratiotester.SetDelta(LeaveTol());
                    }

                    PrintDisplayLine(true);

                    do
                    {
                        PrintDisplayLine();

                        // if it is time to store the basis, store it
                        if (_solvingForBoosted)
                        {
                            if ((storeBasisFreqLog && Iterations() == Math.Pow(2, timesBasisWasStored) - 1)
                                || (!storeBasisFreqLog && Iterations() % _storeBasisSimplexFreq == 0))
                            {
                                if (storeBasisFreqLog && Math.Pow(2, timesBasisWasStored) > _storeBasisSimplexFreq)
                                    storeBasisFreqLog = false;

                                GetBasis(_oldBasisStatusRows.Data, _oldBasisStatusCols.Data, _oldBasisStatusRows.Size, _oldBasisStatusCols.Size);
                                timesBasisWasStored++;
                            }
                        }

                        leaveNum = _thepricer.SelectLeave();

                        if (leaveNum < 0 && _instableLeaveNum >= 0 && _basis.LastUpdate() == 0)
                        {
                            // no leaving variable was found, but because of instableLeaveNum >= 0 we know
                            // that this is due to the scaling of theCoTest[...]. Thus, we use
                            // instableLeaveNum and SPxFastRT<R>::selectEnter shall accept even an instable
                            // entering variable.
                            spxout?.Msg(SPxOut.Verbosity.Info3, " --- trying instable leave iteration\n");

                            leaveNum = _instableLeaveNum;
                            _instableLeave = true;
                            // we also need to reset the fTest() value for getLeaveVals()
                            Debug.Assert(_instableLeaveVal < R.Zero);
                            _theCoTest[_instableLeaveNum] = _instableLeaveVal;

                            if (SparsePricingLeave)
                            {
                                if (IsInfeasible[_instableLeaveNum] == (int)ViolationType.NotViolated)
                                {
                                    Infeasibilities.AddIdx(_instableLeaveNum);
                                    IsInfeasible[_instableLeaveNum] = (int)ViolationType.Violated;
                                }

                                if (HyperPricingLeave)
                                    UpdateViols.AddIdx(_instableLeaveNum);
                            }
                        }
                        else
                        {
                            _instableLeave = false;
                        }

                        if (leaveNum < 0)
                        {
                            // we are not infeasible and have no shift
                            if (Shift() <= Num<R>.From(Epsilon())
                                && (_basis.Status == SPxBasisStatus.Regular
                                    || _basis.Status == SPxBasisStatus.Dual
                                    || _basis.Status == SPxBasisStatus.Primal))
                            {
                                R newpricertol = minpricertol;

                                // refactorize to eliminate accumulated errors from LU updates
                                FactorizeAndRecompute();

                                // is the solution good enough ?
                                // max three times reduced
                                if (_thepricer.PricingTolerance() > minpricertol && !PrecisionReached(ref newpricertol))
                                {
                                    // no
                                    // we reduce the pricing tolerance. Note that if the pricing does not find a candiate
                                    // with the reduced pricing tolerance, we quit, regardless of the violations.
                                    if (newpricertol < minpricertol)
                                        newpricertol = minpricertol;

                                    _thepricer.SetPricingTolerance(newpricertol);

                                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                                    {
                                        spxout.Out.Write(" --- setting pricer tolerance to ").Write(_thepricer.PricingTolerance()).Endl();
                                        spxout.End(old);
                                    }
                                }
                            }

                            // if the factorization is not fresh, we better refactorize and call the pricer again; however, this can
                            // create cycling, so it is performed only a limited number of times per LEAVE round
                            if (_basis.LastUpdate() > 0 && leaveFacPivotCount < MaxRefacPivots)
                            {
                                spxout?.Msg(SPxOut.Verbosity.Info3, " --- solve(leave) triggers refactorization\n");

                                Factorize();

                                // Inna/Tobi: if the factorization was found out to be singular, we have to quit
                                if (_basis.Status < SPxBasisStatus.Regular)
                                {
                                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old))
                                    {
                                        spxout.Out.Write("Something wrong with factorization, Basis status: ").Write((int)_basis.Status).Endl();
                                        spxout.End(old);
                                    }

                                    stop = true;
                                    break;
                                }

                                // call pricer again
                                leaveNum = _thepricer.SelectLeave();

                                // count how often the pricer has found something only after refactorizing
                                if (leaveNum >= 0)
                                    leaveFacPivotCount++;
                            }

                            if (leaveNum < 0)
                            {
                                priced = true;
                                break;
                            }
                        }

                        // check if we have iterations left
                        if (_maxIters >= 0 && Iterations() >= _maxIters)
                        {
                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                            {
                                spxout.Out.Write(" --- maximum number of iterations (").Write(_maxIters).Write(") reached").Endl();
                                spxout.End(old);
                            }

                            _mStatus = SPxSolverStatus.AbortIter;
                            stop = true;
                            break;
                        }

                        if (interrupt != null && interrupt())
                        {
                            spxout?.Msg(SPxOut.Verbosity.Info2, " --- aborted due to interrupt signal\n");
                            _mStatus = SPxSolverStatus.AbortTime;
                            stop = true;
                            break;
                        }

                        Leave(leaveNum);
                        Debug.Assert(TestBoundsOk());
                        _thepricer.Left4(_basis.LastIndex(), _basis.LastLeft());

                        // if the basis status is infeasible or unbounded, we can unshift
                        if (_basis.Status == SPxBasisStatus.Unbounded || _basis.Status == SPxBasisStatus.Infeasible)
                            UnShift();

                        // in the leaving algorithm, we can only detect unboundedness with a zero shift
                        if (Rep == Representation.Row && _basis.Status == SPxBasisStatus.Unbounded && Shift() > Num<R>.From(Epsilon()))
                        {
                            spxout?.Msg(SPxOut.Verbosity.Info2, " --- cannot detect unboundedness while shift > 0\n");
                            SetBasisStatus(SPxBasisStatus.Regular);
                            break;
                        }

                        stop = Terminate();
                        ClearUpdateVecs();

                        if (_basis.LastIndex() >= 0)
                            leaveCycleCount = 0;
                        else if (_basis.Status != SPxBasisStatus.Infeasible && _basis.Status != SPxBasisStatus.Unbounded)
                        {
                            leaveCycleCount++;

                            if (leaveCycleCount > MaxCycles)
                            {
                                spxout?.Msg(SPxOut.Verbosity.Info2, " --- abort solving due to cycling in leaving algorithm\n");
                                _mStatus = SPxSolverStatus.AbortCycling;
                                stop = true;
                            }
                        }

                        // only if the basis has really changed, increase the iteration counter; this is not the case when only
                        // a bound flip occurred
                        if (_basis.LastEntered().IsValid)
                        {
                            _leaveCount++;
                            Debug.Assert(_basis.LastIndex() >= 0);
                        }

                        // check every MAXSTALLS iterations whether shift and objective value have not changed
                        if ((_basis.Iteration() - stallRefIter) % MaxStalls == 0 && _basis.Status != SPxBasisStatus.Infeasible)
                        {
                            if (R.CreateTruncating((int)Rep * (int)Sense()) * (stallRefValue - Value()) + (stallRefShift - Shift()) <= Num<R>.From(Epsilon()))
                            {
                                if (stallNumRecovers < MaxStallRecovers)
                                {
                                    // try to recover by switching algorithm up to MAXSTALLRECOVERS times
                                    spxout?.Msg(SPxOut.Verbosity.Info3, " --- stalling detected - trying to recover by switching to ENTERING algorithm.\n");
                                    ++stallNumRecovers;
                                    break;
                                }
                                else
                                {
                                    // giving up
                                    spxout?.Msg(SPxOut.Verbosity.Info2, " --- abort solving due to stalling in leaving algorithm\n");
                                    _mStatus = SPxSolverStatus.AbortCycling;
                                    stop = true;
                                }
                            }
                            else
                            {
                                // merely update reference values
                                stallRefIter = _basis.Iteration() - 1;
                                stallRefShift = Shift();
                                stallRefValue = Value();
                            }
                        }
                    }
                    while (!stop);

                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var oldv2))
                    {
                        spxout.Out.Write(" --- leave finished. iteration: ").Write(_basis.Iteration())
                            .Write(", value: ").Write(Value())
                            .Write(", shift: ").Write(Shift())
                            .Write(", epsilon: ").Write(Epsilon())
                            .Write(", feastol: ").Write(_tolerances!.FloatingPointFeastol)
                            .Write(", opttol: ").Write(_tolerances.FloatingPointOpttol).Endl()
                            .Write("ISOLVE57 stop: ").Write(stop)
                            .Write(", basis status: ").Write((int)_basis.Status).Write(" (").Write((int)_basis.Status).Write(")")
                            .Write(", solver status: ").Write((int)_mStatus).Write(" (").Write((int)_mStatus).Write(")").Endl();
                        spxout.End(oldv2);
                    }

                    if (!stop)
                    {
                        if (Shift() < minShift)
                        {
                            minShift = Shift();
                            cycleCount = 0;
                        }
                        else
                        {
                            cycleCount++;

                            if (cycleCount > MaxCycles)
                            {
                                _mStatus = SPxSolverStatus.AbortCycling;
                                throw new SPxStatusException("XSOLVE13 Abort solving due to cycling");
                            }

                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                            {
                                spxout.Out.Write(" --- maxInfeas: ").Write(MaxInfeas())
                                    .Write(", maxSubopt: ").Write(MaxSubopt())
                                    .Write(", shift: ").Write(Shift())
                                    .Write(", leavetol: ").Write(LeaveTol())
                                    .Write(", cycle count: ").Write(cycleCount).Endl();
                                spxout.End(old);
                            }
                        }

                        // We are not infeasible and have no shift
                        if (Shift() <= Num<R>.From(Epsilon()))
                        {
                            cycleCount = 0;
                            // We are at the end of the leaving algorithm.
                            UnShift();

                            R maxinfeas = MaxInfeas();
                            R maxsubopt = MaxSubopt();

                            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                            {
                                spxout.Out.Write(" --- maxInfeas: ").Write(maxinfeas)
                                    .Write(", maxSubopt: ").Write(maxsubopt)
                                    .Write(", shift: ").Write(Shift())
                                    .Write(", leavetol: ").Write(LeaveTol()).Endl();
                                spxout.End(old);
                            }

                            // Not infeasible ?
                            if (priced && maxinfeas + Shift() <= LeaveTol() && maxsubopt <= EnterTol())
                            {
                                SetBasisStatus(SPxBasisStatus.Optimal);
                                _mStatus = SPxSolverStatus.Optimal;
                                break;
                            }
                            else if (loopCount > 2)
                            {
                                // calculate problem ranges if not done already
                                if (_boundrange == R.Zero || _siderange == R.Zero || _objrange == R.Zero)
                                    CalculateProblemRanges();

                                if (Spx.Max(Spx.Max(_boundrange, _siderange), _objrange) >= Num<R>.From(1e9) && !_solvingForBoosted)
                                {
                                    SPxOut.SetScientific(spxout!.GetCurrentStream(), 0);

                                    if (spxout.Begin(SPxOut.Verbosity.Info1, out var old2))
                                    {
                                        spxout.Out.Write(" --- termination despite violations (numerical difficulties,")
                                            .Write(" bound range = ").Write(_boundrange)
                                            .Write(", side range = ").Write(_siderange)
                                            .Write(", obj range = ").Write(_objrange)
                                            .Write(")").Endl();
                                        spxout.End(old2);
                                    }

                                    SetBasisStatus(SPxBasisStatus.Optimal);
                                    _mStatus = SPxSolverStatus.Optimal;
                                    break;
                                }
                                else
                                {
                                    _mStatus = SPxSolverStatus.AbortCycling;
                                    throw new SPxStatusException("XSOLVE14 Abort solving due to looping");
                                }
                            }

                            loopCount++;
                        }

                        SetType(SimplexType.Enter);
                        Init();
                        _thepricer.SetType(Type);
                        _theratiotester.SetType(Type);
                    }
                }

                Debug.Assert(_mStatus != SPxSolverStatus.Singular);
            }
            catch (SPxException)
            {
                // if we stopped due to a singular basis, we reload the original basis and try again with tighter
                // tolerance (only once)
                if (_mStatus == SPxSolverStatus.Singular && !tightened)
                {
                    tightenedtype = Type;

                    if (tightenedtype == SimplexType.Enter)
                    {
                        ScaleEntertol(Num<R>.From(0.01));

                        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                        {
                            spxout.Out.Write(" --- basis singular: reloading basis and solving with tighter ratio test tolerance ").Write(EnterTol()).Endl();
                            spxout.End(old);
                        }
                    }
                    else
                    {
                        ScaleLeavetol(Num<R>.From(0.01));

                        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                        {
                            spxout.Out.Write(" --- basis singular: reloading basis and solving with tighter ratio test tolerance ").Write(LeaveTol()).Endl();
                            spxout.End(old);
                        }
                    }

                    // load original basis
                    int niters = Iterations();
                    LoadBasis(regulardesc);

                    // remember iteration count
                    _basis._iterCount = niters;

                    // try initializing basis (might fail if starting basis was already singular)
                    try
                    {
                        Init();
                        _theratiotester.SetType(Type);
                    }
                    catch (SPxException)
                    {
                        spxout?.Msg(SPxOut.Verbosity.Info2, " --- reloaded basis singular, resetting original tolerances\n");

                        if (tightenedtype == SimplexType.Enter)
                            ScaleEntertol(R.One);
                        else
                            ScaleLeavetol(R.One);

                        _theratiotester.SetType(Type);

                        throw;
                    }

                    // reset status and counters
                    _mStatus = SPxSolverStatus.Running;
                    _mNumCycle = 0;
                    _leaveCount = 0;
                    _enterCount = 0;
                    stallNumRecovers = 0;

                    // continue
                    stop = false;
                    tightened = true;
                }
                // reset tolerance to its original value and pass on the exception
                else if (tightened)
                {
                    if (tightenedtype == SimplexType.Enter)
                        ScaleEntertol(R.One);
                    else
                        ScaleLeavetol(R.One);

                    _theratiotester.SetType(Type);

                    throw;
                }
                // pass on the exception
                else
                    throw;
            }
        }

        // reset tolerance to its original value
        if (tightened)
        {
            if (tightenedtype == SimplexType.Enter)
                ScaleEntertol(R.One);
            else
                ScaleLeavetol(R.One);

            _theratiotester.SetType(Type);
        }

        _theTime.Stop();
        _theCumulativeTime += Time();

        if (_mStatus == SPxSolverStatus.Running)
        {
            _mStatus = SPxSolverStatus.Error;
            throw new SPxStatusException("XSOLVE05 Status is still RUNNING when it shouldn't be");
        }

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var oldv3))
        {
            spxout.Out.Write("Finished solving (status=").Write((int)Status())
                .Write(", iters=").Write(_basis._iterCount)
                .Write(", leave=").Write(_leaveCount)
                .Write(", enter=").Write(_enterCount)
                .Write(", flips=").Write(_totalboundflips);

            if (Status() == SPxSolverStatus.Optimal)
                spxout.Out.Write(", objValue=").Write(Value());

            spxout.Out.Write(")").Endl();
            spxout.End(oldv3);
        }

        _primalCount = Rep == Representation.Column ? _enterCount : _leaveCount;

        PrintDisplayLine(true);

        if (polish)
        {
            bool resolve = PerformSolutionPolishing();

            if (resolve)
                Solve(interrupt, false);
        }

        return Status();
    }

    /// <summary>
    /// Perform solution polishing: try to make the solution more integral or fractional (without changing the
    /// objective). Returns true if a resolve is necessary.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool PerformSolutionPolishing()
    {
        // catch rare case that the iteration limit is exactly reached at optimality
        bool stop = _maxIters >= 0 && Iterations() >= _maxIters && !IsTimeLimitReached();

        // only polish an already optimal basis
        if (stop || _polishObj == SolutionPolish.Off || Status() != SPxSolverStatus.Optimal)
            return false;

        int nSuccessfulPivots;
        BasisDesc ds = _basis.Desc;
        DescStatus[] rowstatus = ds.RowStatuses;
        DescStatus[] colstatus = ds.ColStatuses;
        DescStatus stat;
        SPxId polishId;
        bool success;
        R alloweddeviation;
        R eps = Num<R>.From(Epsilon());

        R origval = Value();

        spxout?.Msg(SPxOut.Verbosity.Info2, " --- perform solution polishing\n");

        if (Rep == Representation.Column)
        {
            SetType(SimplexType.Enter); // use primal simplex to preserve feasibility
            Init();
            alloweddeviation = EnterTol();
            _instableEnter = false;
            _theratiotester!.SetType(Type);

            int nrows = NRows;
            int ncols = NCols;

            if (_polishObj == SolutionPolish.Integrality)
            {
                var slackcandidates = new DIdxSet(nrows);
                var continuousvars = new DIdxSet(ncols);

                // collect nonbasic slack variables that could be made basic
                for (int i = 0; i < nrows; ++i)
                {
                    // only check nonbasic rows, skip equations
                    if (rowstatus[i] == DescStatus.POnLower || rowstatus[i] == DescStatus.POnUpper)
                    {
                        // only consider rows with zero dual multiplier to preserve optimality
                        if (Spx.EQrel(_theCoPvec[i], R.Zero, eps))
                            slackcandidates.AddIdx(i);
                    }
                }

                // collect continuous variables that could be made basic
                if (IntegerVariables.Size == ncols)
                {
                    for (int i = 0; i < ncols; ++i)
                    {
                        // skip fixed variables
                        if (colstatus[i] == DescStatus.POnLower || colstatus[i] == DescStatus.POnUpper)
                        {
                            // only consider continuous variables with zero dual multiplier to preserve optimality
                            if (Spx.EQrel(MaxObj(i) - _thePvec[i], R.Zero, eps) && IntegerVariables[i] == 0)
                                continuousvars.AddIdx(i);
                        }
                    }
                }

                while (!stop)
                {
                    nSuccessfulPivots = 0;

                    // identify nonbasic slack variables, i.e. rows, that may be moved into the basis
                    for (int i = slackcandidates.Size - 1; i >= 0 && !stop; --i)
                    {
                        polishId = CoId(slackcandidates.Index(i));
                        success = Enter(ref polishId, true);
                        ClearUpdateVecs();

                        if (success)
                        {
                            ++nSuccessfulPivots;
                            slackcandidates.Remove(i);

                            if (_maxIters >= 0 && Iterations() >= _maxIters)
                                stop = true;
                        }

                        if (IsTimeLimitReached())
                            stop = true;
                    }

                    // identify nonbasic variables that may be moved into the basis
                    for (int i = continuousvars.Size - 1; i >= 0 && !stop; --i)
                    {
                        polishId = Id(continuousvars.Index(i));
                        success = Enter(ref polishId, true);
                        ClearUpdateVecs();

                        if (success)
                        {
                            ++nSuccessfulPivots;
                            continuousvars.Remove(i);

                            if (_maxIters >= 0 && Iterations() >= _maxIters)
                                stop = true;
                        }

                        if (IsTimeLimitReached())
                            stop = true;
                    }

                    // terminate if in the last round no more polishing steps were performed
                    if (nSuccessfulPivots == 0)
                        stop = true;

                    _polishCount += nSuccessfulPivots;
                }
            }
            else
            {
                Debug.Assert(_polishObj == SolutionPolish.Fractionality);
                var candidates = new DIdxSet(Dim());

                // identify nonbasic variables, i.e. columns, that may be moved into the basis
                for (int i = 0; i < NCols && !stop; ++i)
                {
                    if (colstatus[i] == DescStatus.POnLower || colstatus[i] == DescStatus.POnUpper)
                    {
                        // only consider variables with zero reduced costs to preserve optimality
                        if (Spx.EQrel(MaxObj(i) - _thePvec[i], R.Zero, eps))
                            candidates.AddIdx(i);
                    }
                }

                while (!stop)
                {
                    nSuccessfulPivots = 0;

                    for (int i = candidates.Size - 1; i >= 0 && !stop; --i)
                    {
                        polishId = Id(candidates.Index(i));
                        success = Enter(ref polishId, true);
                        ClearUpdateVecs();

                        if (success)
                        {
                            ++nSuccessfulPivots;
                            candidates.Remove(i);

                            if (_maxIters >= 0 && Iterations() >= _maxIters)
                                stop = true;
                        }

                        if (IsTimeLimitReached())
                            stop = true;
                    }

                    // terminate if in the last round no more polishing steps were performed
                    if (nSuccessfulPivots == 0)
                        stop = true;

                    _polishCount += nSuccessfulPivots;
                }
            }
        }
        else
        {
            SetType(SimplexType.Leave); // use primal simplex to preserve feasibility
            Init();
            alloweddeviation = LeaveTol();
            _instableLeave = false;
            _theratiotester!.SetType(Type);
            bool useIntegrality = false;
            int ncols = NCols;

            if (IntegerVariables.Size == ncols)
                useIntegrality = true;

            // in ROW rep: pivot slack out of the basis
            if (_polishObj == SolutionPolish.Integrality)
            {
                var basiccandidates = new DIdxSet(Dim());

                // collect basic candidates that may be moved out of the basis
                for (int i = 0; i < Dim(); ++i)
                {
                    polishId = _basis.BaseId(i);

                    if (polishId.IsSPxRowId)
                        stat = ds.RowStatus(Number(polishId));
                    else
                    {
                        // skip (integer) variables
                        if (!useIntegrality || IntegerVariables[Number(new SPxColId(polishId))] == 1)
                            continue;

                        stat = ds.ColStatus(Number(polishId));
                    }

                    if (stat == DescStatus.POnLower || stat == DescStatus.POnUpper)
                    {
                        if (Spx.EQrel(_theFvec[i], R.Zero, eps))
                            basiccandidates.AddIdx(i);
                    }
                }

                while (!stop)
                {
                    nSuccessfulPivots = 0;

                    for (int i = basiccandidates.Size - 1; i >= 0 && !stop; --i)
                    {
                        success = Leave(basiccandidates.Index(i), true);
                        ClearUpdateVecs();

                        if (success)
                        {
                            ++nSuccessfulPivots;
                            basiccandidates.Remove(i);

                            if (_maxIters >= 0 && Iterations() >= _maxIters)
                                stop = true;
                        }

                        if (IsTimeLimitReached())
                            stop = true;
                    }

                    // terminate if in the last round no more polishing steps were performed
                    if (nSuccessfulPivots == 0)
                        stop = true;

                    _polishCount += nSuccessfulPivots;
                }
            }
            else
            {
                Debug.Assert(_polishObj == SolutionPolish.Fractionality);
                var basiccandidates = new DIdxSet(Dim());

                // collect basic (integer) variables, that may be moved out of the basis
                for (int i = 0; i < Dim(); ++i)
                {
                    polishId = _basis.BaseId(i);

                    if (polishId.IsSPxRowId)
                        continue;
                    else
                    {
                        if (useIntegrality && IntegerVariables[Number(new SPxColId(polishId))] == 0)
                            continue;

                        stat = ds.ColStatus(i);
                    }

                    if (stat == DescStatus.POnLower || stat == DescStatus.POnUpper)
                    {
                        if (Spx.EQrel(_theFvec[i], R.Zero, eps))
                            basiccandidates.AddIdx(i);
                    }
                }

                while (!stop)
                {
                    nSuccessfulPivots = 0;

                    for (int i = basiccandidates.Size - 1; i >= 0 && !stop; --i)
                    {
                        success = Leave(basiccandidates.Index(i), true);
                        ClearUpdateVecs();

                        if (success)
                        {
                            ++nSuccessfulPivots;
                            basiccandidates.Remove(i);

                            if (_maxIters >= 0 && Iterations() >= _maxIters)
                                stop = true;
                        }

                        if (IsTimeLimitReached())
                            stop = true;
                    }

                    // terminate if in the last round no more polishing steps were performed
                    if (nSuccessfulPivots == 0)
                        stop = true;

                    _polishCount += nSuccessfulPivots;
                }
            }
        }

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var oldp))
        {
            spxout.Out.Write(" --- finished solution polishing (").Write(_polishCount).Write(" pivots)").Endl();
            spxout.End(oldp);
        }

        _basis.SetStatus(SPxBasisStatus.Optimal);

        // if the value() changed significantly (e.g. due to numerics) reoptimize after polishing
        if (!Spx.EQrel(Value(), origval, alloweddeviation))
            return true;
        else
            return false;
    }

    /// <summary>prints a display line of the flying table.</summary>
    public virtual void PrintDisplayLine(bool force = false, bool forceHead = false)
    {
        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info1, out var old))
        {
            OStream os = spxout.Out;

            if (forceHead || _displayLine % (_displayFreq * 30) == 0)
            {
                os.Write("type |   time |   iters | facts |    shift | viol sum | viol num | obj value ");

                if (_printBasisMetric >= 0)
                    os.Write(" | basis metric");

                os.Endl();
            }

            if ((force || _displayLine % _displayFreq == 0) && !forceHead)
            {
                os.Write(Type == SimplexType.Leave ? "  L  |" : "  E  |");
                os.Fixed().SetW(7).SetPrecision(1).Write(Time()).Write(" |");
                os.Scientific().SetPrecision(2);
                os.SetW(8).Write(_basis.Iteration()).Write(" | ")
                  .SetW(5).Write(SlinSolver()!.GetFactorCount()).Write(" | ")
                  .Write(Shift()).Write(" | ")
                  .Write(Spx.Max(R.Zero, _mPricingViol + _mPricingViolCo)).Write(" | ")
                  .SetW(8).Write(Math.Max(0, _mNumViol)).Write(" | ")
                  .SetPrecision(8);
                os.ShowPos = true;
                os.Write(Value());
                os.ShowPos = false;

                if (_printBasisMetric == 0)
                    os.Write(" | ").Scientific().SetPrecision(2).Write(GetBasisMetric(0));

                if (_printBasisMetric == 1)
                    os.Write(" | ").Scientific().SetPrecision(2).Write(GetBasisMetric(1));

                if (_printBasisMetric == 2)
                    os.Write(" | ").Scientific().SetPrecision(2).Write(GetBasisMetric(2));

                if (_printBasisMetric == 3)
                    os.Write(" | ").Scientific().SetPrecision(2).Write(_basis.GetEstimatedCondition());

                os.Endl();
            }

            _displayLine++;
            spxout.End(old);
        }
    }

    /// <summary>Termination criterion: called in each simplex iteration; returns true if the solver should stop.</summary>
    public virtual bool Terminate()
    {
        int redo = Dim();

        if (redo < 1000)
            redo = 1000;

        if (_basis.Iteration() > 10 && _basis.Iteration() % redo == 0)
        {
            if (Type == SimplexType.Enter)
                ComputeEnterCoPrhs();
            else
                ComputeLeaveCoPrhs();

            ComputeFrhs();

            if (_basis._updateCount > 1)
            {
                spxout?.Msg(SPxOut.Verbosity.Info3, " --- terminate triggers refactorization\n");
                Factorize();
            }

            _basis.CoSolve(_theCoPvec, _theCoPrhs);
            _basis.Solve(_theFvec, _theFrhs);

            if (Pricing == Pricing.Full)
            {
                ComputePvec();

                if (Type == SimplexType.Enter)
                {
                    ComputeCoTest();
                    ComputeTest();
                }
            }

            if (Shift() > R.Zero)
                UnShift();
        }

        // check stopping criteria
        if (_basis.Status >= SPxBasisStatus.Optimal || _basis.Status <= SPxBasisStatus.Singular)
        {
            _mStatus = SPxSolverStatus.Unknown;
            return true;
        }

        if (IsTimeLimitReached())
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write(" --- timelimit (").Write(_maxTime).Write(") reached").Endl();
                spxout.End(old);
            }

            _mStatus = SPxSolverStatus.AbortTime;
            return true;
        }

        // objLimit is set and we are running DUAL:
        // - objLimit is set if objLimit < R(infinity)
        // - DUAL is running if rep() * type() > 0 == DUAL (-1 == LEAVE, 1 == ENTER)
        if (_objLimit < Num<R>.Infinity && (int)Type * (int)Rep > 0)
        {
            // We have no bound shifts and the basis is dual feasible
            if (Shift() < Num<R>.From(Epsilon()) && NoViols(Num<R>.From(_tolerances!.FloatingPointOpttol) - Shift()))
            {
                // SPxSense::MINIMIZE == -1, so we have sign = 1 on minimizing
                R sense = R.CreateTruncating((int)SpxSense());

                if (sense * Value() <= sense * _objLimit)
                {
                    // refactorize, recompute and check again
                    FactorizeAndRecompute();

                    if (Shift() < Num<R>.From(Epsilon()) && NoViols(Num<R>.From(_tolerances.FloatingPointOpttol) - Shift())
                        && sense * Value() <= sense * _objLimit)
                    {
                        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                        {
                            spxout.Out.Write(" --- objective value limit (").Write(_objLimit).Write(") reached").Endl();
                            spxout.End(old);
                        }

                        _mStatus = SPxSolverStatus.AbortValue;
                        return true;
                    }
                }
            }
        }

        _basis._lastIterCount = _basis._iterCount;

        return false;
    }

    /// <summary>get solution vector for primal variables.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual SPxSolverStatus GetPrimalSol(VectorBase<R> pVector)
    {
        if (!IsInitialized)
        {
            // Status NO_PROBLEM should be returned, but cannot be checked here since the basis could not be set
            if (Status() == SPxSolverStatus.NoProblem)
                return Status();

            throw new SPxStatusException("XSOLVE06 Not Initialized");
        }

        if (Rep == Representation.Row)
            pVector.Assign(CoPvec());
        else
        {
            BasisDesc ds = _basis.Desc;

            for (int i = 0; i < NCols; ++i)
            {
                switch (ds.ColStatus(i))
                {
                    case DescStatus.POnLower:
                        pVector[i] = Lower(i);
                        break;
                    case DescStatus.POnUpper:
                    case DescStatus.PFixed:
                        pVector[i] = Upper(i);
                        break;
                    case DescStatus.PFree:
                        pVector[i] = R.Zero;
                        break;
                    case DescStatus.DFree:
                    case DescStatus.DOnUpper:
                    case DescStatus.DOnLower:
                    case DescStatus.DOnBoth:
                    case DescStatus.DUndefined:
                        break;
                    default:
                        throw new SPxInternalCodeException("XSOLVE07 This should never happen.");
                }
            }

            for (int j = 0; j < Dim(); ++j)
            {
                if (_basis.BaseId(j).IsSPxColId)
                    pVector[Number(new SPxColId(_basis.BaseId(j)))] = FVec()[j];
            }
        }

        return Status();
    }

    /// <summary>get current solution vector for dual variables.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual SPxSolverStatus GetDualSol(VectorBase<R> pVector)
    {
        Debug.Assert(IsInitialized);

        if (!IsInitialized)
        {
            if (Status() == SPxSolverStatus.NoProblem)
                return Status();

            throw new SPxStatusException("XSOLVE08 No Problem loaded");
        }

        if (Rep == Representation.Row)
        {
            int i;
            pVector.Assign(MaxRowObj());

            for (i = NCols - 1; i >= 0; --i)
            {
                if (_basis.BaseId(i).IsSPxRowId)
                    pVector[Number(new SPxRowId(_basis.BaseId(i)))] = FVec()[i];
            }
        }
        else
        {
            BasisDesc ds = _basis.Desc;

            for (int i = 0; i < NRows; ++i)
            {
                switch (ds.RowStatus(i))
                {
                    case DescStatus.DFree:
                    case DescStatus.DOnUpper:
                    case DescStatus.DOnLower:
                    case DescStatus.DOnBoth:
                    case DescStatus.DUndefined:
                        pVector[i] = R.Zero;
                        break;
                    default:
                        pVector[i] = _theCoPvec[i];
                        break;
                }
            }
        }

        pVector.MulAssign(R.CreateTruncating((int)SpxSense()));

        return Status();
    }

    /// <summary>get vector of reduced costs.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual SPxSolverStatus GetRedCostSol(VectorBase<R> pVector)
    {
        Debug.Assert(IsInitialized);

        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE09 No Problem loaded");

        if (Rep == Representation.Row)
        {
            int i;
            pVector.Clear();

            if (SpxSense() == SPxSense.Minimize)
            {
                for (i = Dim() - 1; i >= 0; --i)
                {
                    if (_basis.BaseId(i).IsSPxColId)
                        pVector[Number(new SPxColId(_basis.BaseId(i)))] = -FVec()[i];
                }
            }
            else
            {
                for (i = Dim() - 1; i >= 0; --i)
                {
                    if (_basis.BaseId(i).IsSPxColId)
                        pVector[Number(new SPxColId(_basis.BaseId(i)))] = FVec()[i];
                }
            }
        }
        else
        {
            BasisDesc ds = _basis.Desc;

            for (int i = 0; i < NCols; ++i)
            {
                switch (ds.ColStatus(i))
                {
                    case DescStatus.DFree:
                    case DescStatus.DOnUpper:
                    case DescStatus.DOnLower:
                    case DescStatus.DOnBoth:
                    case DescStatus.DUndefined:
                        pVector[i] = R.Zero;
                        break;
                    default:
                        pVector[i] = MaxObj()[i] - _thePvec[i];
                        break;
                }
            }

            if (SpxSense() == SPxSense.Minimize)
                pVector.MulAssign(Num<R>.MinusOne);
        }

        return Status();
    }

    /// <summary>get primal ray in case of unboundedness.</summary>
    public virtual SPxSolverStatus GetPrimalray(VectorBase<R> pVector)
    {
        Debug.Assert(IsInitialized);

        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE10 No Problem loaded");

        Debug.Assert(_basis.Status == SPxBasisStatus.Unbounded);
        pVector.Clear();
        pVector.Assign(_primalRay);

        return Status();
    }

    /// <summary>get dual farkas proof of infeasibility.</summary>
    public virtual SPxSolverStatus GetDualfarkas(VectorBase<R> pVector)
    {
        Debug.Assert(IsInitialized);

        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE10 No Problem loaded");

        Debug.Assert(_basis.Status == SPxBasisStatus.Infeasible);
        pVector.Clear();
        pVector.Assign(_dualFarkas);

        return Status();
    }

    /// <summary>get vector of slack variables.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual SPxSolverStatus GetSlacks(VectorBase<R> pVector)
    {
        Debug.Assert(IsInitialized);

        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE11 No Problem loaded");

        if (Rep == Representation.Column)
        {
            int i;
            BasisDesc ds = _basis.Desc;

            for (i = NRows - 1; i >= 0; --i)
            {
                switch (ds.RowStatus(i))
                {
                    case DescStatus.POnLower:
                        pVector[i] = Lhs(i);
                        break;
                    case DescStatus.POnUpper:
                    case DescStatus.PFixed:
                        pVector[i] = Rhs(i);
                        break;
                    case DescStatus.PFree:
                        pVector[i] = R.Zero;
                        break;
                    case DescStatus.DFree:
                    case DescStatus.DOnUpper:
                    case DescStatus.DOnLower:
                    case DescStatus.DOnBoth:
                    case DescStatus.DUndefined:
                        break;
                    default:
                        throw new SPxInternalCodeException("XSOLVE12 This should never happen.");
                }
            }

            for (i = Dim() - 1; i >= 0; --i)
            {
                if (_basis.BaseId(i).IsSPxRowId)
                    pVector[Number(new SPxRowId(_basis.BaseId(i)))] = -_theFvec[i];
            }
        }
        else
            pVector.Assign(PVec());

        return Status();
    }

    /// <summary>set the primal solution (internal use).</summary>
    private void SetPrimal(VectorBase<R> pVector)
    {
        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE20 Not Initialized");

        if (Rep == Representation.Row)
            CoPvec().Assign(pVector);
        else
        {
            for (int j = 0; j < Dim(); ++j)
            {
                if (_basis.BaseId(j).IsSPxColId)
                    FVec()[j] = pVector[Number(new SPxColId(_basis.BaseId(j)))];
            }
        }
    }

    /// <summary>set the dual solution (internal use).</summary>
    private void SetDual(VectorBase<R> pVector)
    {
        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE21 Not Initialized");

        if (Rep == Representation.Row)
        {
            for (int i = NCols - 1; i >= 0; --i)
            {
                if (_basis.BaseId(i).IsSPxRowId)
                {
                    if (SpxSense() == SPxSense.Maximize)
                        FVec()[i] = pVector[Number(new SPxRowId(_basis.BaseId(i)))];
                    else
                        FVec()[i] = -pVector[Number(new SPxRowId(_basis.BaseId(i)))];
                }
            }
        }
        else
        {
            CoPvec().Assign(pVector);

            if (SpxSense() == SPxSense.Minimize)
                CoPvec().MulAssign(Num<R>.MinusOne);
        }
    }

    /// <summary>set the reduced costs (internal use).</summary>
    private void SetRedCost(VectorBase<R> pVector)
    {
        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE22 Not Initialized");

        if (Rep == Representation.Row)
        {
            for (int i = Dim() - 1; i >= 0; --i)
            {
                if (_basis.BaseId(i).IsSPxColId)
                {
                    if (SpxSense() == SPxSense.Minimize)
                        FVec()[i] = -pVector[Number(new SPxColId(_basis.BaseId(i)))];
                    else
                        FVec()[i] = pVector[Number(new SPxColId(_basis.BaseId(i)))];
                }
            }
        }
        else
        {
            PVec().Assign(MaxObj());

            if (SpxSense() == SPxSense.Minimize)
                PVec().PlusAssign(pVector);
            else
                PVec().MinusAssign(pVector);
        }
    }

    /// <summary>set the slacks (internal use).</summary>
    private void SetSlacks(VectorBase<R> pVector)
    {
        if (!IsInitialized)
            throw new SPxStatusException("XSOLVE23 Not Initialized");

        if (Rep == Representation.Column)
        {
            for (int i = Dim() - 1; i >= 0; --i)
            {
                if (_basis.BaseId(i).IsSPxRowId)
                    _theFvec[i] = -pVector[Number(new SPxRowId(_basis.BaseId(i)))];
            }
        }
        else
            PVec().Assign(pVector);
    }

    /// <summary>Status of solution process.</summary>
    public SPxSolverStatus Status()
    {
        switch (_mStatus)
        {
            case SPxSolverStatus.Unknown:
                switch (_basis.Status)
                {
                    case SPxBasisStatus.NoProblem:
                        return SPxSolverStatus.NoProblem;
                    case SPxBasisStatus.Singular:
                        return SPxSolverStatus.Singular;
                    case SPxBasisStatus.Regular:
                    case SPxBasisStatus.Dual:
                    case SPxBasisStatus.Primal:
                        return SPxSolverStatus.Unknown;
                    case SPxBasisStatus.Optimal:
                        return SPxSolverStatus.Optimal;
                    case SPxBasisStatus.Unbounded:
                        return SPxSolverStatus.Unbounded;
                    case SPxBasisStatus.Infeasible:
                        return SPxSolverStatus.Infeasible;
                    default:
                        return SPxSolverStatus.Error;
                }

            case SPxSolverStatus.Singular:
                return _mStatus;

            case SPxSolverStatus.Optimal:
                Debug.Assert(_basis.Status == SPxBasisStatus.Optimal);
                return _mStatus;

            case SPxSolverStatus.AbortCycling:
            case SPxSolverStatus.AbortTime:
            case SPxSolverStatus.AbortIter:
            case SPxSolverStatus.AbortValue:
            case SPxSolverStatus.Running:
            case SPxSolverStatus.Regular:
            case SPxSolverStatus.NotInit:
            case SPxSolverStatus.NoSolver:
            case SPxSolverStatus.NoPricer:
            case SPxSolverStatus.NoRatioTester:
            case SPxSolverStatus.Error:
                return _mStatus;

            default:
                return SPxSolverStatus.Error;
        }
    }

    /// <summary>get all results of last solve.</summary>
    public SPxSolverStatus GetResult(out R pValue, VectorBase<R>? pPrimal = null, VectorBase<R>? pSlacks = null,
        VectorBase<R>? pDual = null, VectorBase<R>? reduCosts = null)
    {
        pValue = Value();

        if (pPrimal != null)
            GetPrimalSol(pPrimal);

        if (pSlacks != null)
            GetSlacks(pSlacks);

        if (pDual != null)
            GetDualSol(pDual);

        if (reduCosts != null)
            GetRedCostSol(reduCosts);

        return Status();
    }

    /// <summary>check consistency of vectors (debugging).</summary>
    public void TestVecs()
    {
        Debug.Assert(_basis.Status > SPxBasisStatus.Singular);

        var tmp = new VectorBase<R>(Dim());

        tmp.Assign(_theCoPvec);
        _basis.MultWithBase(tmp);
        tmp.MinusAssign(_theCoPrhs);

        if (tmp.Length() > LeaveTol())
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
            {
                spxout.Out.Write("ISOLVE93 ").Write(_basis.Iteration()).Write(":\tcoP error = \t").Write(tmp.Length()).Endl();
                spxout.End(old);
            }

            tmp.Clear();
            _basis.CoSolve(tmp, _theCoPrhs);
            _basis.MultWithBase(tmp);
            tmp.MinusAssign(_theCoPrhs);

            tmp.Clear();
            _basis.CoSolve(tmp, _theCoPrhs);
            tmp.MinusAssign(_theCoPvec);
        }

        tmp.Assign(_theFvec);
        _basis.MultBaseWith(tmp);
        tmp.MinusAssign(_theFrhs);

        if (tmp.Length() > EnterTol())
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
            {
                spxout.Out.Write("ISOLVE96 ").Write(_basis.Iteration()).Write(":\t  F error = \t").Write(tmp.Length()).Endl();
                spxout.End(old);
            }

            tmp.Clear();
            _basis.Solve(tmp, _theFrhs);
            tmp.MinusAssign(_theFvec);
        }
    }
}
