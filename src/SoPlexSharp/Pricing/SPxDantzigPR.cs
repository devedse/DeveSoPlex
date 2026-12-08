// Port of spxdantzigpr.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Dantzig pricer: the simple textbook pricing rule (most violated variable).</summary>
public sealed class SPxDantzigPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    public SPxDantzigPR() : base("Dantzig") { }

    public SPxDantzigPR(SPxDantzigPR<R> old) : base(old) { }

    public override SPxPricer<R> Clone() => new SPxDantzigPR<R>(this);

    public override int SelectLeave()
    {
        Debug.Assert(_thesolver != null);
        SPxSolverBase<R> solver = _thesolver;

        if (solver.SparsePricingLeave)
            return SelectLeaveSparse();

        R best = -_thetolerance;
        int n = -1;
        VectorBase<R> fTest = solver.FTest();

        for (int i = solver.Dim() - 1; i >= 0; --i)
        {
            R x = fTest[i];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    n = i;
                    best = x;
                }
            }
        }

        return n;
    }

    private int SelectLeaveSparse()
    {
        Debug.Assert(_thesolver != null);
        SPxSolverBase<R> solver = _thesolver;

        R best = -_thetolerance;
        R x;
        int n = -1;
        int index;
        VectorBase<R> fTest = solver.FTest();

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            index = solver.Infeasibilities.Index(i);
            x = fTest[index];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    n = index;
                    best = x;
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                Debug.Assert(solver.IsInfeasible[index] > 0);
                solver.IsInfeasible[index] = 0;
            }
        }

        return n;
    }

    public override SPxId SelectEnter()
    {
        Debug.Assert(_thesolver != null);
        return SelectEnterX();
    }

    private SPxId SelectEnterX()
    {
        SPxId enterId = new();
        SPxId enterIdCo;
        R best;
        R bestCo;

        best = -_thetolerance;
        bestCo = -_thetolerance;
        enterId = _thesolver!.SparsePricingEnter ? SelectEnterSparseDim(ref best, ref enterId) : SelectEnterDenseDim(ref best, ref enterId);
        // C++ passes enterId (not a fresh id) to the codim selection as well
        enterIdCo = _thesolver.SparsePricingEnterCo ? SelectEnterSparseCoDim(ref bestCo, ref enterId) : SelectEnterDenseCoDim(ref bestCo, ref enterId);

        // prefer slack indices to reduce nonzeros in basis matrix
        if (enterId.IsValid && (best > Num<R>.From(SPxSolverBase<R>.SparsityTradeoff) * bestCo || !enterIdCo.IsValid))
            return enterId;
        else
            return enterIdCo;
    }

    private SPxId SelectEnterSparseDim(ref R best, ref SPxId enterId)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int idx;
        R x;
        VectorBase<R> coTest = solver.CoTest();

        for (int i = solver.Infeasibilities.Size - 1; i >= 0; --i)
        {
            idx = solver.Infeasibilities.Index(i);
            x = coTest[idx];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    enterId = solver.CoId(idx);
                    best = x;
                }
            }
            else
            {
                solver.Infeasibilities.Remove(i);
                Debug.Assert(solver.IsInfeasible[idx] != 0);
                solver.IsInfeasible[idx] = 0;
            }
        }

        return enterId;
    }

    private SPxId SelectEnterSparseCoDim(ref R best, ref SPxId enterId)
    {
        SPxSolverBase<R> solver = _thesolver!;
        int idx;
        R x;
        VectorBase<R> test = solver.Test();

        for (int i = solver.InfeasibilitiesCo.Size - 1; i >= 0; --i)
        {
            idx = solver.InfeasibilitiesCo.Index(i);
            x = test[idx];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    enterId = solver.Id(idx);
                    best = x;
                }
            }
            else
            {
                solver.InfeasibilitiesCo.Remove(i);
                Debug.Assert(solver.IsInfeasibleCo[idx] > 0);
                solver.IsInfeasibleCo[idx] = 0;
            }
        }

        return enterId;
    }

    private SPxId SelectEnterDenseDim(ref R best, ref SPxId enterId)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R x;
        VectorBase<R> coTest = solver.CoTest();

        for (int i = solver.Dim() - 1; i >= 0; --i)
        {
            x = coTest[i];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    enterId = solver.CoId(i);
                    best = x;
                }
            }
        }

        return enterId;
    }

    private SPxId SelectEnterDenseCoDim(ref R best, ref SPxId enterId)
    {
        SPxSolverBase<R> solver = _thesolver!;
        R x;
        VectorBase<R> test = solver.Test();

        for (int i = solver.CoDim() - 1; i >= 0; --i)
        {
            x = test[i];

            if (x < -_thetolerance)
            {
                if (x < best)
                {
                    enterId = solver.Id(i);
                    best = x;
                }
            }
        }

        return enterId;
    }
}
