// Port of spxdevexpr.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Devex pricer: approximate steepest edge pricing with reference weights.</summary>
public sealed class SPxDevexPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    private const double DevexRefineTol = 2.0;

    /// <summary>penalty, selected at last iteration.</summary>
    private R _last;
    /// <summary>temporary array of precomputed pricing values</summary>
    private readonly DataArray<IdxElement> _prices = new();
    /// <summary>temporary array of precomputed pricing values</summary>
    private readonly DataArray<IdxElement> _pricesCo = new();
    /// <summary>set of best pricing candidates</summary>
    private readonly DIdxSet _bestPrices = new();
    /// <summary>set of best pricing candidates</summary>
    private readonly DIdxSet _bestPricesCo = new();
    /// <summary>has a refinement step already been tried?</summary>
    private bool _refined;

    public SPxDevexPR() : base("Devex")
    {
        _last = R.Zero;
        _refined = false;
    }

    public SPxDevexPR(SPxDevexPR<R> old) : base(old)
    {
        _last = old._last;
        _refined = false;
    }

    public override SPxPricer<R> Clone() => new SPxDevexPR<R>(this);

    public override void Load(SPxSolverBase<R> pBase)
    {
        _thesolver = pBase;
        SetRep(pBase.Rep);
        Debug.Assert(IsConsistent());
    }

    public override bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        if (_thesolver != null)
            if (_thesolver.Weights.Dim != _thesolver.CoDim() || _thesolver.CoWeights.Dim != _thesolver.Dim())
                return Spx.MsgInconsistent("SPxDevexPR");
#endif
        return true;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void SetupWeights(SimplexType tp)
    {
        int i;
        int coWeightSize = 0;
        int weightSize = 0;

        VectorBase<R> weights = _thesolver!.Weights;
        VectorBase<R> coWeights = _thesolver.CoWeights;

        if (tp == SimplexType.Enter)
        {
            coWeights.ReDim(_thesolver.Dim(), false);

            for (i = _thesolver.Dim() - 1; i >= coWeightSize; --i)
                coWeights[i] = Num<R>.From(2.0);

            weights.ReDim(_thesolver.CoDim(), false);

            for (i = _thesolver.CoDim() - 1; i >= weightSize; --i)
                weights[i] = Num<R>.From(2.0);
        }
        else
        {
            coWeights.ReDim(_thesolver.Dim(), false);

            for (i = _thesolver.Dim() - 1; i >= coWeightSize; --i)
                coWeights[i] = R.One;
        }

        _thesolver.WeightsAreSetup = true;
    }

    public override void SetType(SimplexType tp)
    {
        SetupWeights(tp);
        _refined = false;

        _bestPrices.Clear();
        _bestPrices.SetMax(_thesolver!.Dim());
        _prices.ReSize(_thesolver.Dim());

        if (tp == SimplexType.Enter)
        {
            _bestPricesCo.Clear();
            _bestPricesCo.SetMax(_thesolver.CoDim());
            _pricesCo.ReSize(_thesolver.CoDim());
        }

        Debug.Assert(IsConsistent());
    }

    public override void SetRep(Representation rep)
    {
        if (_thesolver != null)
        {
            // resize weights and initialize new entries
            AddedVecs(_thesolver.CoDim());
            AddedCoVecs(_thesolver.Dim());
            Debug.Assert(IsConsistent());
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
        R fTesti;
        R[] fTest = solver.FTest().Values;
        R[] cpen = solver.CoWeights.Values;
        IdxElement price;
        _prices.Clear();
        _bestPrices.Clear();

        // TODO we should check infeasiblities for duplicates or loop over dimension
        //      bestPrices may then also contain duplicates!
        // construct vector of all prices
        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            fTesti = fTest[idx];

            if (fTesti < -feastol)
            {
                solver.IsInfeasible[idx] = Violated;
                price.Idx = idx;
                price.Val = ComputePrice(fTesti, cpen[idx], feastol);
                _prices.Append(price);
            }
        }

        // do a partial sort to move the best ones to the front
        // TODO this can be done more efficiently, since we only need the indices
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
        int retid;
        SPxSolverBase<R> solver = _thesolver!;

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
            solver.spxout?.Msg(SPxOut.Verbosity.Info3, "WDEVEX02 trying refinement step..\n");
            retid = SelectLeaveX(_thetolerance / Num<R>.From(DevexRefineTol));
        }

        Debug.Assert(retid < solver.Dim());

        return retid;
    }

    private int SelectLeaveX(R feastol, int start = 0, int incr = 1)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R x;
        R[] fTest = solver.FTest().Values;
        R[] cpen = solver.CoWeights.Values;
        R best = R.Zero;
        int bstI = -1;
        int end = solver.CoWeights.Dim;

        for (; start < end; start += incr)
        {
            if (fTest[start] < -feastol)
            {
                x = ComputePrice(fTest[start], cpen[start], feastol);

                if (x > best)
                {
                    best = x;
                    bstI = start;
                    _last = cpen[start];
                }
            }
        }

        return bstI;
    }

    private int SelectLeaveSparse(R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R x;
        R[] fTest = solver.FTest().Values;
        R[] cpen = solver.CoWeights.Values;
        R best = R.Zero;
        int bstI = -1;
        int idx = -1;

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = fTest[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, cpen[idx], feastol);

                if (x > best)
                {
                    best = x;
                    bstI = idx;
                    _last = cpen[idx];
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                Debug.Assert(solver.IsInfeasible[idx] == Violated || solver.IsInfeasible[idx] == ViolatedAndChecked);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        return bstI;
    }

    private int SelectLeaveHyper(R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R x;
        R[] fTest = solver.FTest().Values;
        R[] cpen = solver.CoWeights.Values;
        R best = R.Zero;
        R leastBest = Num<R>.MinusOne;
        int bstI = -1;
        int idx = -1;

        // find the best price from the short candidate list
        for (int i = _bestPrices.Size - 1; i >= 0; --i)
        {
            idx = _bestPrices.Index(i);
            x = fTest[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, cpen[idx], feastol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    bstI = idx;
                    _last = cpen[idx];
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

            // only look at indeces that were not checked already
            if (solver.IsInfeasible[idx] == Violated)
            {
                x = fTest[idx];
                Debug.Assert(x < -feastol);
                x = ComputePrice(x, cpen[idx], feastol);

                if (x > leastBest)
                {
                    if (x > best)
                    {
                        best = x;
                        bstI = idx;
                        _last = cpen[idx];
                    }

                    // put index into candidate list
                    solver.IsInfeasible[idx] = ViolatedAndChecked;
                    _bestPrices.AddIdx(idx);
                }
            }
        }

        return bstI;
    }

    public override void Left4(int n, SPxId id)
    {
        SPxSolverBase<R> solver = _thesolver!;
        VectorBase<R> coWeights = solver.CoWeights;

        if (id.IsValid)
        {
            int i, j;
            R x;
            R[] rhoVec = solver.FVec().Delta.Values;
            R rhov1 = R.One / rhoVec[n];
            R betaQ = solver.CoPvec().Delta.Length2() * rhov1 * rhov1;

            //  Update #coPenalty# vector
            IdxSet rhoIdx = solver.FVec().Idx;
            int len = solver.FVec().Idx.Size;

            for (i = len - 1; i >= 0; --i)
            {
                j = rhoIdx.Index(i);
                x = rhoVec[j] * rhoVec[j] * betaQ;
                coWeights[j] += x;
            }

            coWeights[n] = betaQ;
        }
    }

    private SPxId BuildBestPriceVectorEnterDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int idx;
        int nsorted;
        R x;
        R[] coTest = solver.CoTest().Values;
        R[] cpen = solver.CoWeights.Values;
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
                solver.IsInfeasible[idx] = Violated;
                price.Idx = idx;
                price.Val = ComputePrice(x, cpen[idx], feastol);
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
        int idx;
        int nsorted;
        R x;
        R[] test = solver.Test().Values;
        R[] pen = solver.Weights.Values;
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
                solver.IsInfeasibleCo[idx] = Violated;
                price.Idx = idx;
                price.Val = ComputePrice(x, pen[idx], feastol);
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

        if (enterId.IsSPxColId && solver.IsBasic(new SPxColId(enterId)))
            enterId.Info = 0;

        if (enterId.IsSPxRowId && solver.IsBasic(new SPxRowId(enterId)))
            enterId.Info = 0;

        if (!enterId.IsValid && !_refined)
        {
            _refined = true;
            solver.spxout?.Msg(SPxOut.Verbosity.Info3, "WDEVEX02 trying refinement step..\n");
            enterId = SelectEnterX(_thetolerance / Num<R>.From(DevexRefineTol));

            if (enterId.IsSPxColId && solver.IsBasic(new SPxColId(enterId)))
                enterId.Info = 0;

            if (enterId.IsSPxRowId && solver.IsBasic(new SPxRowId(enterId)))
                enterId.Info = 0;
        }

        return enterId;
    }

    /// <summary>choose the best entering index among columns and rows but prefer sparsity</summary>
    private SPxId SelectEnterX(R tol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        SPxId enterId;
        SPxId enterCoId;
        R best;
        R bestCo;

        best = R.Zero;
        bestCo = R.Zero;
        _last = R.One;

        // avoid uninitialized value later on in entered4X()
        _last = R.One;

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

        // prefer coIds to increase the number of unit vectors in the basis matrix, i.e., rows in colrep and cols in rowrep
        if (enterCoId.IsValid && (best > Num<R>.From(SPxSolverBase<R>.SparsityTradeoff) * bestCo || !enterId.IsValid))
            return enterCoId;
        else
            return enterId;
    }

    private SPxId SelectEnterHyperDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] cTest = solver.CoTest().Values;
        R[] cpen = solver.CoWeights.Values;
        R leastBest = Num<R>.MinusOne;
        R x;
        int enterIdx = -1;
        int idx;

        // find the best price from short candidate list
        for (int i = _bestPrices.Size - 1; i >= 0; --i)
        {
            idx = _bestPrices.Index(i);
            x = cTest[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, cpen[idx], feastol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                    _last = cpen[idx];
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

        // scan the updated indeces for a better price
        for (int i = solver.UpdateViols.Size - 1; i >= 0; --i)
        {
            idx = solver.UpdateViols.Index(i);

            // only look at indeces that were not checked already
            if (solver.IsInfeasible[idx] == Violated)
            {
                x = cTest[idx];

                if (x < -feastol)
                {
                    x = ComputePrice(x, cpen[idx], feastol);

                    if (x > leastBest)
                    {
                        if (x > best)
                        {
                            best = x;
                            enterIdx = idx;
                            _last = cpen[idx];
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

    private SPxId SelectEnterHyperCoDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] test = solver.Test().Values;
        R[] pen = solver.Weights.Values;
        R leastBest = Num<R>.MinusOne;
        R x;
        int enterIdx = -1;
        int idx;

        // find the best price from short candidate list
        for (int i = _bestPricesCo.Size - 1; i >= 0; --i)
        {
            idx = _bestPricesCo.Index(i);
            x = test[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, pen[idx], feastol);

                Debug.Assert(x >= R.Zero);

                // update the best price of candidate list
                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                    _last = pen[idx];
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

        //scan the updated indeces for a better price
        for (int i = solver.UpdateViolsCo.Size - 1; i >= 0; --i)
        {
            idx = solver.UpdateViolsCo.Index(i);

            // only look at indeces that were not checked already
            if (solver.IsInfeasibleCo[idx] == Violated)
            {
                x = test[idx];

                if (x < -feastol)
                {
                    x = ComputePrice(x, pen[idx], feastol);

                    if (x > leastBest)
                    {
                        if (x > best)
                        {
                            best = x;
                            enterIdx = idx;
                            _last = pen[idx];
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

    private SPxId SelectEnterSparseDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] cTest = solver.CoTest().Values;
        R[] cpen = solver.CoWeights.Values;
        int enterIdx = -1;
        int idx;
        R x;

        Debug.Assert(solver.CoWeights.Dim == solver.CoTest().Dim);

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = cTest[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, cpen[idx], feastol);

                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                    _last = cpen[idx];
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                solver.IsInfeasible[idx] = NotViolated;
            }
        }

        if (enterIdx >= 0)
            return solver.CoId(enterIdx);

        return new SPxId();
    }

    private SPxId SelectEnterSparseCoDim(ref R best, R feastol)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] test = solver.Test().Values;
        R[] pen = solver.Weights.Values;
        int enterIdx = -1;
        int idx;
        R x;

        Debug.Assert(solver.Weights.Dim == solver.Test().Dim);

        for (int i = solver.InfeasibilitiesCo.Size - 1; i >= 0; --i)
        {
            idx = solver.InfeasibilitiesCo.Index(i);
            x = test[idx];

            if (x < -feastol)
            {
                x = ComputePrice(x, pen[idx], feastol);

                if (x > best)
                {
                    best = x;
                    enterIdx = idx;
                    _last = pen[idx];
                }
            }
            else
            {
                solver.InfeasibilitiesCo.Remove(i);
                solver.IsInfeasibleCo[idx] = NotViolated;
            }
        }

        if (enterIdx >= 0)
            return solver.Id(enterIdx);

        return new SPxId();
    }

    private SPxId SelectEnterDenseDim(ref R best, R feastol, int start = 0, int incr = 1)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] cTest = solver.CoTest().Values;
        R[] cpen = solver.CoWeights.Values;
        int end = solver.CoWeights.Dim;
        int enterIdx = -1;
        R x;

        Debug.Assert(end == solver.CoTest().Dim);

        for (; start < end; start += incr)
        {
            x = cTest[start];

            if (x < -feastol)
            {
                x = ComputePrice(x, cpen[start], feastol);

                if (x > best)
                {
                    best = x;
                    enterIdx = start;
                    _last = cpen[start];
                }
            }
        }

        if (enterIdx >= 0)
            return solver.CoId(enterIdx);

        return new SPxId();
    }

    private SPxId SelectEnterDenseCoDim(ref R best, R feastol, int start = 0, int incr = 1)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R[] test = solver.Test().Values;
        R[] pen = solver.Weights.Values;
        int end = solver.Weights.Dim;
        int enterIdx = -1;
        R x;

        Debug.Assert(end == solver.Test().Dim);

        for (; start < end; start += incr)
        {
            x = test[start];

            if (test[start] < -feastol)
            {
                x = ComputePrice(x, pen[start], feastol);

                if (x > best)
                {
                    best = x;
                    enterIdx = start;
                    _last = pen[start];
                }
            }
        }

        if (enterIdx >= 0)
            return solver.Id(enterIdx);

        return new SPxId();
    }

    /// <summary>
    /// The new weights are computed in O(|delta coPvec|+|delta pVec|) and reset if they get too large or small.
    /// </summary>
    public override void Entered4(SPxId id, int n)
    {
        SPxSolverBase<R> solver = _thesolver!;
        VectorBase<R> weights = solver.Weights;
        VectorBase<R> coWeights = solver.CoWeights;

        if (n >= 0 && n < solver.Dim())
        {
            R[] pVec = solver.PVec().Delta.Values;
            IdxSet pIdx = solver.PVec().Idx;
            R[] coPvec = solver.CoPvec().Delta.Values;
            IdxSet coPidx = solver.CoPvec().Idx;
            R xiP = R.One / solver.FVec().Delta[n];
            int i, j;

            Debug.Assert(solver.FVec().Delta[n] > Num<R>.From(solver.Epsilon())
                         || solver.FVec().Delta[n] < Num<R>.From(-solver.Epsilon()));

            xiP = xiP * xiP * _last;

            for (j = coPidx.Size - 1; j >= 0; --j)
            {
                i = coPidx.Index(j);
                coWeights[i] += xiP * coPvec[i] * coPvec[i];

                if (coWeights[i] <= R.One || coWeights[i] > Num<R>.From(1e+6))
                {
                    SetupWeights(SimplexType.Enter);
                    return;
                }
            }

            for (j = pIdx.Size - 1; j >= 0; --j)
            {
                i = pIdx.Index(j);
                weights[i] += xiP * pVec[i] * pVec[i];

                if (weights[i] <= R.One || weights[i] > Num<R>.From(1e+6))
                {
                    SetupWeights(SimplexType.Enter);
                    return;
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void AddedVecs(int n)
    {
        R initval = _thesolver!.Type == SimplexType.Enter ? Num<R>.From(2.0) : R.One;
        VectorBase<R> weights = _thesolver.Weights;
        n = weights.Dim;
        weights.ReDim(_thesolver.CoDim());

        for (int i = weights.Dim - 1; i >= n; --i)
            weights[i] = initval;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public override void AddedCoVecs(int n)
    {
        R initval = _thesolver!.Type == SimplexType.Enter ? Num<R>.From(2.0) : R.One;
        VectorBase<R> coWeights = _thesolver.CoWeights;
        n = coWeights.Dim;
        coWeights.ReDim(_thesolver.Dim());

        for (int i = coWeights.Dim - 1; i >= n; --i)
            coWeights[i] = initval;
    }
}
