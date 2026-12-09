// Port of spxsteeppr.h/.hpp and spxsteepexpr.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Steepest edge pricer (with initial weights 1 by default, exact ones with <see cref="SteepSetup.Exact"/>).</summary>
public class SPxSteepPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    /// <summary>How to setup the direction multipliers.</summary>
    public enum SteepSetup
    {
        /// <summary>starting with exactly computed values</summary>
        Exact,
        /// <summary>starting with multipliers set to 1</summary>
        Default,
    }

    private const double SteepRefineTol = 2.0;

    /// <summary>working vector</summary>
    private readonly SSVectorBase<R> _workVec;
    /// <summary>working vector</summary>
    private readonly SSVectorBase<R> _workRhs;
    /// <summary>temporary array of precomputed pricing values</summary>
    private readonly DataArray<IdxElement> _prices = new();
    /// <summary>temporary array of precomputed pricing values</summary>
    private readonly DataArray<IdxElement> _pricesCo = new();
    /// <summary>array of best pricing candidates</summary>
    private readonly DIdxSet _bestPrices = new();
    /// <summary>array of best pricing candidates</summary>
    private readonly DIdxSet _bestPricesCo = new();
    private R _piP;
    /// <summary>setup type.</summary>
    private readonly SteepSetup _setup;
    /// <summary>has a refinement step already been tried?</summary>
    private bool _refined;

    public SPxSteepPR(string name = "Steep", SteepSetup mode = SteepSetup.Default) : base(name)
    {
        _workVec = new SSVectorBase<R>(0, null);
        _workRhs = new SSVectorBase<R>(0, null);
        _piP = R.One;
        _setup = mode;
        _refined = false;
        Debug.Assert(IsConsistent());
    }

    public SPxSteepPR(SPxSteepPR<R> old) : base(old)
    {
        _workVec = new SSVectorBase<R>(old._workVec);
        _workRhs = new SSVectorBase<R>(old._workRhs);
        _piP = old._piP;
        _setup = old._setup;
        _refined = old._refined;
        Debug.Assert(IsConsistent());
    }

    public override SPxPricer<R> Clone() => new SPxSteepPR<R>(this);

    public override void Clear() => _thesolver = null;

    public override void Load(SPxSolverBase<R> pBase)
    {
        _thesolver = pBase;

        if (pBase != null)
        {
            _workVec.Clear();
            _workVec.ReDim(pBase.Dim());
            _workRhs.Clear();
            _workRhs.ReDim(pBase.Dim());
        }
    }

    public override void SetType(SimplexType type)
    {
        _workRhs.SetTolerances(_tolerances);

        SetupWeights(type);
        _workVec.Clear();
        _workRhs.Clear();
        _refined = false;

        _bestPrices.Clear();
        _bestPrices.SetMax(_thesolver!.Dim());
        _prices.ReSize(_thesolver.Dim());

        if (type == SimplexType.Enter)
        {
            _bestPricesCo.Clear();
            _bestPricesCo.SetMax(_thesolver.CoDim());
            _pricesCo.ReSize(_thesolver.CoDim());
        }
    }

    /// <summary>setup steepest edge weights</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void SetupWeights(SimplexType type)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int i;
        int endDim = 0;
        int endCoDim = 0;
        VectorBase<R> weights = solver.Weights;
        VectorBase<R> coWeights = solver.CoWeights;

        if (_setup == SteepSetup.Default)
        {
            if (type == SimplexType.Enter)
            {
                if (solver.WeightsAreSetup)
                {
                    // check for added/removed rows and adapt norms accordingly
                    if (coWeights.Dim < solver.Dim())
                        endDim = coWeights.Dim;
                    else
                        endDim = solver.Dim();

                    if (weights.Dim < solver.CoDim())
                        endCoDim = weights.Dim;
                    else
                        endCoDim = solver.CoDim();
                }

                coWeights.ReDim(solver.Dim(), false);

                for (i = solver.Dim() - 1; i >= endDim; --i)
                    coWeights[i] = Num<R>.From(2.0);

                weights.ReDim(solver.CoDim(), false);

                for (i = solver.CoDim() - 1; i >= endCoDim; --i)
                    weights[i] = R.One;
            }
            else
            {
                Debug.Assert(type == SimplexType.Leave);

                if (solver.WeightsAreSetup)
                {
                    // check for added/removed rows and adapt norms accordingly
                    if (coWeights.Dim < solver.Dim())
                        endDim = coWeights.Dim;
                    else
                        endDim = solver.Dim();
                }

                coWeights.ReDim(solver.Dim(), false);

                for (i = solver.Dim() - 1; i >= endDim; --i)
                    coWeights[i] = R.One;
            }
        }
        else
        {
            solver.spxout?.Msg(SPxOut.Verbosity.Info1, " --- initializing steepest edge multipliers\n");

            if (type == SimplexType.Enter)
            {
                coWeights.ReDim(solver.Dim(), false);

                for (i = solver.Dim() - 1; i >= endDim; --i)
                    coWeights[i] = R.One;

                weights.ReDim(solver.CoDim(), false);

                for (i = solver.CoDim() - 1; i >= endCoDim; --i)
                    weights[i] = R.One + solver.Vector(i).Length2();
            }
            else
            {
                Debug.Assert(type == SimplexType.Leave);
                coWeights.ReDim(solver.Dim(), false);
                var tmp = new SSVectorBase<R>(solver.Dim(), solver.Tolerances);

                for (i = solver.Dim() - 1; i >= endDim && !solver.IsTimeLimitReached(); --i)
                {
                    solver._basis.CoSolve(tmp, solver.UnitVector(i));
                    coWeights[i] = tmp.Length2();
                }
            }
        }

        solver.WeightsAreSetup = true;
    }

    public override void SetRep(Representation rep)
    {
        SPxSolverBase<R> solver = _thesolver!;

        if (_workVec.Dim != solver.Dim())
        {
            var tmp = new VectorBase<R>(solver.Weights);
            solver.Weights.Assign(solver.CoWeights);
            solver.CoWeights.Assign(tmp);

            _workVec.Clear();
            _workVec.ReDim(solver.Dim());
        }
    }

    public override void Left4(int n, SPxId id)
    {
        SPxSolverBase<R> solver = _thesolver!;
        Debug.Assert(solver.Type == SimplexType.Leave);

        if (id.IsValid)
        {
            R delta = Num<R>.From(0.1) + R.One / R.CreateTruncating(solver._basis.Iteration());
            R[] coWeightsPtr = solver.CoWeights.Values;
            R[] workVecPtr = _workVec.Values;
            R[] rhoVec = solver.FVec().Delta.Values;
            R rhov1 = R.One / rhoVec[n];
            R betaQ = solver.CoPvec().Delta.Length2() * rhov1 * rhov1;

            IdxSet rhoIdx = solver.FVec().Idx;
            int len = solver.FVec().Idx.Size;

            for (int i = 0; i < len; ++i)
            {
                int j = rhoIdx.Index(i);
                coWeightsPtr[j] += rhoVec[j] * (betaQ * rhoVec[j] - Num<R>.From(2.0) * rhov1 * workVecPtr[j]);

                if (coWeightsPtr[j] < delta)
                    coWeightsPtr[j] = delta; // coWeights_ptr[j] = delta / (1+delta-x);
                else if (coWeightsPtr[j] >= Num<R>.Infinity)
                    coWeightsPtr[j] = R.One / _thetolerance;
            }

            coWeightsPtr[n] = betaQ;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static R ComputePrice(R viol, R weight, R tol)
    {
        if (weight < tol)
            return viol * viol / tol;
        else
            return viol * viol / weight;
    }

    private int BuildBestPriceVectorLeave(R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int idx;
        int nsorted;
        R x;
        R[] fTest = solver.FTest().Values;
        R[] cpen = solver.CoWeights.Values;
        IdxElement price;
        _prices.Clear();
        _bestPrices.Clear();

        // construct vector of all prices
        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = fTest[idx];

            if (x < -feastol)
            {
                // it might happen that we call the pricer with a tighter tolerance than what was used when
                // computing the violations
                solver.IsInfeasible[idx] = Violated;
                price.Val = ComputePrice(x, cpen[idx], feastol);
                price.Idx = idx;
                _prices.Append(price);
            }
        }

        // do a partial sort to move the best ones to the front
        nsorted = Sorter.QuickSortPart(_prices.Data.AsSpan(), _compare, 0, _prices.Size, HyperPricingSize);

        // copy indices of best values to bestPrices
        for (int i = 0; i < nsorted; ++i)
        {
            _bestPrices.AddIdx(_prices[i].Idx);
            solver.IsInfeasible[_prices[i].Idx] = ViolatedAndChecked;
        }

        if (nsorted > 0)
            return _prices[0].Idx;
        else
            return -1;
    }

    public override int SelectLeave()
    {
        Debug.Assert(IsConsistent());
        SPxSolverBase<R> solver = _thesolver!;

        int retid;

        if (solver.HyperPricingLeave && solver.SparsePricingLeave)
        {
            if (_bestPrices.Size < 2 || solver._basis.LastUpdate() == 0)
            {
                // call init method to build up price-vector and return index of largest price
                retid = BuildBestPriceVectorLeave(_thetolerance);
            }
            else
                retid = SelectLeaveHyper(_thetolerance);
        }
        else if (solver.SparsePricingLeave)
            retid = SelectLeaveSparse(_thetolerance);
        else
            retid = SelectLeaveX(_thetolerance);

        if (retid < 0 && !_refined)
        {
            _refined = true;
            solver.spxout?.Msg(SPxOut.Verbosity.Info3, "WSTEEP03 trying refinement step..\n");
            retid = SelectLeaveX(_thetolerance / Num<R>.From(SteepRefineTol));
        }

        if (retid >= 0)
        {
            Debug.Assert(solver.CoPvec().Delta.IsConsistent());
            // coPvec().delta() might be not setup after the solve when it contains too many nonzeros.
            // This is intended and forcing to keep the sparsity information leads to a slowdown
            // TODO implement a dedicated solve method for unitvectors
            solver._basis.CoSolve(solver.CoPvec().Delta, solver.UnitVector(retid));
            Debug.Assert(solver.CoPvec().Delta.IsConsistent());
            _workRhs.SetupAndAssign(solver.CoPvec().Delta);
            solver.Setup4solve(_workVec, _workRhs);
        }

        return retid;
    }

    private int SelectLeaveX(R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] coWeightsPtr = solver.CoWeights.Values;
        R[] fTest = solver.FTest().Values;
        R best = Num<R>.MinusInfinity;
        R x;
        int lastIdx = -1;

        for (int i = solver.Dim() - 1; i >= 0; --i)
        {
            x = fTest[i];

            if (x < -tol)
            {
                x = ComputePrice(x, coWeightsPtr[i], tol);

                if (x > best)
                {
                    best = x;
                    lastIdx = i;
                }
            }
        }

        return lastIdx;
    }

    private int SelectLeaveSparse(R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] coWeightsPtr = solver.CoWeights.Values;
        R[] fTest = solver.FTest().Values;
        R best = Num<R>.MinusInfinity;
        R x;
        int lastIdx = -1;
        int idx;

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = fTest[idx];

            if (x < -tol)
            {
                x = ComputePrice(x, coWeightsPtr[idx], tol);

                if (x > best)
                {
                    best = x;
                    lastIdx = idx;
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                Debug.Assert(solver.IsInfeasible[idx] == Violated || solver.IsInfeasible[idx] == ViolatedAndChecked);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        return lastIdx;
    }

    private int SelectLeaveHyper(R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] coPen = solver.CoWeights.Values;
        R[] fTest = solver.FTest().Values;
        R leastBest = Num<R>.MinusOne;
        R best = Num<R>.MinusInfinity;
        R x;
        int bestIdx = -1;
        int idx = 0;

        // find the best price from the short candidate list
        for (int i = _bestPrices.Size - 1; i >= 0; --i)
        {
            idx = _bestPrices.Index(i);
            x = fTest[idx];

            if (x < -tol)
            {
                Debug.Assert(solver.IsInfeasible[idx] == Violated || solver.IsInfeasible[idx] == ViolatedAndChecked);
                x = ComputePrice(x, coPen[idx], tol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    bestIdx = idx;
                }

                // update the smallest price of candidate list
                if (x < leastBest || leastBest < R.Zero)
                    leastBest = x;
            }
            else
            {
                _bestPrices.Remove(i);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        // scan the updated indices for a better price
        for (int i = solver.UpdateViols.Size - 1; i >= 0; --i)
        {
            idx = solver.UpdateViols.Index(i);

            // is this index a candidate for bestPrices?
            if (solver.IsInfeasible[idx] == Violated)
            {
                x = fTest[idx];
                Debug.Assert(x < -tol);
                x = ComputePrice(x, coPen[idx], tol);

                if (x > leastBest)
                {
                    if (x > best)
                    {
                        best = x;
                        bestIdx = idx;
                    }

                    solver.IsInfeasible[idx] = ViolatedAndChecked;
                    _bestPrices.AddIdx(idx);
                }
            }
        }

        return bestIdx;
    }

    public override void Entered4(SPxId id, int n)
    {
        SPxSolverBase<R> solver = _thesolver!;
        Debug.Assert(solver.Type == SimplexType.Enter);

        if (n >= 0 && n < solver.Dim())
        {
            R delta = Num<R>.From(2.0) + R.One / R.CreateTruncating(solver._basis.Iteration());
            R[] coWeightsPtr = solver.CoWeights.Values;
            R[] weightsPtr = solver.Weights.Values;
            R[] workVecPtr = _workVec.Values;
            R[] pVec = solver.PVec().Delta.Values;
            IdxSet pIdx = solver.PVec().Idx;
            R[] coPvec = solver.CoPvec().Delta.Values;
            IdxSet coPidx = solver.CoPvec().Idx;
            R xiP = R.One / solver.FVec().Delta[n];
            int i, j;
            R xiIp;

            Debug.Assert(solver.FVec().Delta[n] > Num<R>.From(solver.Epsilon())
                         || solver.FVec().Delta[n] < Num<R>.From(-solver.Epsilon()));

            for (j = coPidx.Size - 1; j >= 0; --j)
            {
                i = coPidx.Index(j);
                xiIp = xiP * coPvec[i];
                coWeightsPtr[i] += xiIp * (xiIp * _piP - Num<R>.From(2.0) * workVecPtr[i]);

                if (coWeightsPtr[i] < delta)
                    coWeightsPtr[i] = delta;
                else if (coWeightsPtr[i] > Num<R>.Infinity)
                    coWeightsPtr[i] = R.One / Num<R>.From(solver.Epsilon());
            }

            for (j = pIdx.Size - 1; j >= 0; --j)
            {
                i = pIdx.Index(j);
                xiIp = xiP * pVec[i];
                weightsPtr[i] += xiIp * (xiIp * _piP - Num<R>.From(2.0) * (solver.Vector(i) * _workVec));

                if (weightsPtr[i] < delta)
                    weightsPtr[i] = delta;
                else if (weightsPtr[i] > Num<R>.Infinity)
                    weightsPtr[i] = R.One / Num<R>.From(solver.Epsilon());
            }
        }
    }

    private SPxId BuildBestPriceVectorEnterDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] coTest = solver.CoTest().Values;
        R[] coWeightsPtr = solver.CoWeights.Values;
        int idx;
        int nsorted;
        R x;
        IdxElement price;

        _prices.Clear();
        _bestPrices.Clear();

        // construct vector of all prices
        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = coTest[idx];

            if (x < -feastol)
            {
                // it might happen that we call the pricer with a tighter tolerance than what was used when
                // computing the violations
                solver.IsInfeasible[idx] = Violated;
                price.Val = ComputePrice(x, coWeightsPtr[idx], feastol);
                price.Idx = idx;
                _prices.Append(price);
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        // do a partial sort to move the best ones to the front
        nsorted = Sorter.QuickSortPart(_prices.Data.AsSpan(), _compare, 0, _prices.Size, HyperPricingSize);

        // copy indices of best values to bestPrices
        for (int i = 0; i < nsorted; ++i)
        {
            _bestPrices.AddIdx(_prices[i].Idx);
            solver.IsInfeasible[_prices[i].Idx] = ViolatedAndChecked;
        }

        if (nsorted > 0)
        {
            best = _prices[0].Val;
            return solver.CoId(_prices[0].Idx);
        }
        else
            return new SPxId();
    }

    private SPxId BuildBestPriceVectorEnterCoDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] test = solver.Test().Values;
        R[] weightsPtr = solver.Weights.Values;
        int idx;
        int nsorted;
        R x;
        IdxElement price;

        _pricesCo.Clear();
        _bestPricesCo.Clear();

        // construct vector of all prices
        for (int i = solver.InfeasibilitiesCo.Size - 1; i >= 0; --i)
        {
            idx = solver.InfeasibilitiesCo.Index(i);
            x = test[idx];

            if (x < -feastol)
            {
                // it might happen that we call the pricer with a tighter tolerance than what was used when
                // computing the violations
                solver.IsInfeasibleCo[idx] = Violated;
                price.Val = ComputePrice(x, weightsPtr[idx], feastol);
                price.Idx = idx;
                _pricesCo.Append(price);
            }
            else
            {
                solver.InfeasibilitiesCo.Remove(i);
                solver.IsInfeasibleCo[idx] = NotViolated;
            }
        }

        // do a partial sort to move the best ones to the front
        nsorted = Sorter.QuickSortPart(_pricesCo.Data.AsSpan(), _compare, 0, _pricesCo.Size, HyperPricingSize);

        // copy indices of best values to bestPrices
        for (int i = 0; i < nsorted; ++i)
        {
            _bestPricesCo.AddIdx(_pricesCo[i].Idx);
            solver.IsInfeasibleCo[_pricesCo[i].Idx] = ViolatedAndChecked;
        }

        if (nsorted > 0)
        {
            best = _pricesCo[0].Val;
            return solver.Id(_pricesCo[0].Idx);
        }
        else
            return new SPxId();
    }

    public override SPxId SelectEnter()
    {
        Debug.Assert(_thesolver != null);
        SPxSolverBase<R> solver = _thesolver;

        SPxId enterId = SelectEnterX(_thetolerance);

        if (!enterId.IsValid && !_refined)
        {
            _refined = true;
            solver.spxout?.Msg(SPxOut.Verbosity.Info3, "WSTEEP05 trying refinement step..\n");
            enterId = SelectEnterX(_thetolerance / Num<R>.From(SteepRefineTol));
        }

        Debug.Assert(IsConsistent());

        if (enterId.IsValid)
        {
            SSVectorBase<R> delta = solver.FVec().Delta;

            solver._basis.Solve4update(delta, solver.Vector(enterId));

            _workRhs.SetupAndAssign(delta);
            _piP = R.One + delta.Length2();

            solver.Setup4coSolve(_workVec, _workRhs);
        }

        return enterId;
    }

    private SPxId SelectEnterX(R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId;
        SPxId enterCoId;
        R best;
        R bestCo;

        best = Num<R>.MinusInfinity;
        bestCo = Num<R>.MinusInfinity;

        if (solver.HyperPricingEnter && !_refined)
        {
            if (_bestPrices.Size < 2 || solver._basis.LastUpdate() == 0)
                enterCoId = solver.SparsePricingEnter ? BuildBestPriceVectorEnterDim(ref best, tol) : SelectEnterDenseDim(ref best, tol);
            else
                enterCoId = solver.SparsePricingEnter ? SelectEnterHyperDim(ref best, tol) : SelectEnterDenseDim(ref best, tol);

            if (_bestPricesCo.Size < 2 || solver._basis.LastUpdate() == 0)
                enterId = solver.SparsePricingEnterCo ? BuildBestPriceVectorEnterCoDim(ref bestCo, tol) : SelectEnterDenseCoDim(ref bestCo, tol);
            else
                enterId = solver.SparsePricingEnterCo ? SelectEnterHyperCoDim(ref bestCo, tol) : SelectEnterDenseCoDim(ref bestCo, tol);
        }
        else
        {
            enterCoId = (solver.SparsePricingEnter && !_refined) ? SelectEnterSparseDim(ref best, tol) : SelectEnterDenseDim(ref best, tol);
            enterId = (solver.SparsePricingEnterCo && !_refined) ? SelectEnterSparseCoDim(ref bestCo, tol) : SelectEnterDenseCoDim(ref bestCo, tol);
        }

        // prefer slack indices to reduce nonzeros in basis matrix
        if (enterCoId.IsValid && (best > Num<R>.From(SPxSolverBase<R>.SparsityTradeoff) * bestCo || !enterId.IsValid))
            return enterCoId;
        else
            return enterId;
    }

    private SPxId SelectEnterHyperDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] coTest = solver.CoTest().Values;
        R[] coWeightsPtr = solver.CoWeights.Values;

        R leastBest = Num<R>.MinusOne;
        R x;
        int enterIdx = -1;
        int idx;

        // find the best price from short candidate list
        for (int i = _bestPrices.Size - 1; i >= 0; --i)
        {
            idx = _bestPrices.Index(i);
            x = coTest[idx];

            if (x < -tol)
            {
                x = ComputePrice(x, coWeightsPtr[idx], tol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                }

                // update the smallest price of candidate list
                if (x < leastBest || leastBest < R.Zero)
                    leastBest = x;
            }
            else
            {
                _bestPrices.Remove(i);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        // scan the updated indices for a better price
        for (int i = solver.UpdateViols.Size - 1; i >= 0; --i)
        {
            idx = solver.UpdateViols.Index(i);

            // only look at indices that were not checked already
            if (solver.IsInfeasible[idx] == Violated)
            {
                x = coTest[idx];

                if (x < -tol)
                {
                    x = ComputePrice(x, coWeightsPtr[idx], tol);

                    if (x > leastBest)
                    {
                        if (x > best)
                        {
                            best = x;
                            enterIdx = idx;
                        }

                        // put index into candidate list
                        solver.IsInfeasible[idx] = ViolatedAndChecked;
                        _bestPrices.AddIdx(idx);
                    }
                }
                else
                {
                    solver.IsInfeasible[idx] = NotViolated;
                }
            }
        }

        if (enterIdx >= 0)
            return solver.CoId(enterIdx);
        else
            return new SPxId();
    }

    private SPxId SelectEnterHyperCoDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] test = solver.Test().Values;
        R[] weightsPtr = solver.Weights.Values;

        R leastBest = Num<R>.MinusOne;
        R x;
        int enterIdx = -1;
        int idx;

        // find the best price from short candidate list
        for (int i = _bestPricesCo.Size - 1; i >= 0; --i)
        {
            idx = _bestPricesCo.Index(i);
            x = test[idx];

            if (x < -tol)
            {
                x = ComputePrice(x, weightsPtr[idx], tol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                }

                // update the smallest price of candidate list
                if (x < leastBest || leastBest < R.Zero)
                    leastBest = x;
            }
            else
            {
                _bestPricesCo.Remove(i);
                solver.IsInfeasibleCo[idx] = NotViolated;
            }
        }

        // scan the updated indices for a better price
        for (int i = solver.UpdateViolsCo.Size - 1; i >= 0; --i)
        {
            idx = solver.UpdateViolsCo.Index(i);

            // only look at indices that were not checked already
            if (solver.IsInfeasibleCo[idx] == Violated)
            {
                x = test[idx];

                if (x < -tol)
                {
                    x = ComputePrice(x, weightsPtr[idx], tol);

                    if (x > leastBest)
                    {
                        if (x > best)
                        {
                            best = x;
                            enterIdx = idx;
                        }

                        // put index into candidate list
                        solver.IsInfeasibleCo[idx] = ViolatedAndChecked;
                        _bestPricesCo.AddIdx(idx);
                    }
                }
                else
                {
                    solver.IsInfeasibleCo[idx] = NotViolated;
                }
            }
        }

        if (enterIdx >= 0)
            return solver.Id(enterIdx);
        else
            return new SPxId();
    }

    private SPxId SelectEnterSparseDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId = new();
        R[] coTest = solver.CoTest().Values;
        R[] coWeightsPtr = solver.CoWeights.Values;

        int idx;
        R x;

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = coTest[idx];

            if (x < -tol)
            {
                x = ComputePrice(x, coWeightsPtr[idx], tol);

                if (x > best)
                {
                    best = x;
                    enterId = solver.CoId(idx);
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        return enterId;
    }

    private SPxId SelectEnterSparseCoDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId = new();
        R[] test = solver.Test().Values;
        R[] weightsPtr = solver.Weights.Values;

        int idx;
        R x;

        for (int i = solver.InfeasibilitiesCo.Size - 1; i >= 0; --i)
        {
            idx = solver.InfeasibilitiesCo.Index(i);
            x = test[idx];

            if (x < -tol)
            {
                x = ComputePrice(x, weightsPtr[idx], tol);

                if (x > best)
                {
                    best = x;
                    enterId = solver.Id(idx);
                }
            }
            else
            {
                solver.InfeasibilitiesCo.Remove(i);
                solver.IsInfeasibleCo[idx] = NotViolated;
            }
        }

        return enterId;
    }

    private SPxId SelectEnterDenseDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId = new();
        R[] coTest = solver.CoTest().Values;
        R[] coWeightsPtr = solver.CoWeights.Values;

        R x;

        for (int i = 0, end = solver.Dim(); i < end; ++i)
        {
            x = coTest[i];

            if (x < -tol)
            {
                x = ComputePrice(x, coWeightsPtr[i], tol);

                if (x > best)
                {
                    best = x;
                    enterId = solver.CoId(i);
                }
            }
        }

        return enterId;
    }

    private SPxId SelectEnterDenseCoDim(ref R best, R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId = new();
        R[] test = solver.Test().Values;
        R[] weightsPtr = solver.Weights.Values;

        R x;

        for (int i = 0, end = solver.CoDim(); i < end; ++i)
        {
            x = test[i];

            if (x < -tol)
            {
                x = ComputePrice(x, weightsPtr[i], tol);

                if (x > best)
                {
                    best = x;
                    enterId = solver.Id(i);
                }
            }
        }

        return enterId;
    }

    public override void AddedVecs(int n)
    {
        VectorBase<R> weights = _thesolver!.Weights;
        n = weights.Dim;
        weights.ReDim(_thesolver.CoDim());

        if (_thesolver.Type == SimplexType.Enter)
        {
            for (; n < weights.Dim; ++n)
                weights[n] = Num<R>.From(2.0);
        }
    }

    public override void AddedCoVecs(int n)
    {
        VectorBase<R> coWeights = _thesolver!.CoWeights;
        n = coWeights.Dim;

        _workVec.ReDim(_thesolver.Dim());
        coWeights.ReDim(_thesolver.Dim());

        for (; n < coWeights.Dim; ++n)
            coWeights[n] = R.One;
    }

    public override void RemovedVec(int i)
    {
        Debug.Assert(_thesolver != null);
        VectorBase<R> weights = _thesolver.Weights;
        // C++ reads weights[weights.dim()] (one past the end); the intended last element is used here
        weights[i] = weights[weights.Dim - 1];
        weights.ReDim(_thesolver.CoDim());
    }

    public override void RemovedVecs(ReadOnlySpan<int> perm)
    {
        Debug.Assert(_thesolver != null);
        VectorBase<R> weights = _thesolver.Weights;

        if (_thesolver.Type == SimplexType.Enter)
        {
            int i;
            int j = weights.Dim;

            for (i = 0; i < j; ++i)
            {
                if (perm[i] >= 0)
                    weights[perm[i]] = weights[i];
            }
        }

        weights.ReDim(_thesolver.CoDim());
    }

    public override void RemovedCoVec(int i)
    {
        Debug.Assert(_thesolver != null);
        VectorBase<R> coWeights = _thesolver.CoWeights;
        // C++ reads coWeights[coWeights.dim()] (one past the end); the intended last element is used here
        coWeights[i] = coWeights[coWeights.Dim - 1];
        coWeights.ReDim(_thesolver.Dim());
    }

    public override void RemovedCoVecs(ReadOnlySpan<int> perm)
    {
        Debug.Assert(_thesolver != null);
        VectorBase<R> coWeights = _thesolver.CoWeights;
        int i;
        int j = coWeights.Dim;

        for (i = 0; i < j; ++i)
        {
            if (perm[i] >= 0)
                coWeights[perm[i]] = coWeights[i];
        }

        coWeights.ReDim(_thesolver.Dim());
    }

    public override bool IsConsistent() => true;
}

/// <summary>Steepest edge pricer with exactly computed initial weights.</summary>
public sealed class SPxSteepExPR<R> : SPxSteepPR<R> where R : struct, INumber<R>
{
    public SPxSteepExPR() : base("SteepEx", SteepSetup.Exact) { }

    public SPxSteepExPR(SPxSteepExPR<R> old) : base(old) { }

    public override SPxPricer<R> Clone() => new SPxSteepExPR<R>(this);
}
