// Port of spxparmultpr.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Partial multiple pricing: Dantzig rule on a subset of the variables (entering algorithm).</summary>
public sealed class SPxParMultPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    private struct SPxParMultPrTmp
    {
        public SPxId Id;
        public R Test;
    }

    private SPxParMultPrTmp[] _pricSet = [];
    private int _multiParts;
    private int _used;
    private int _min;
    private int _last;
    /// <summary>Set size for partial pricing.</summary>
    private int _partialSize;

    public SPxParMultPR() : base("ParMult")
    {
        _multiParts = 0;
        _used = 0;
        _min = 0;
        _last = 0;
        _partialSize = 17;
    }

    public SPxParMultPR(SPxParMultPR<R> old) : base(old)
    {
        _pricSet = (SPxParMultPrTmp[])old._pricSet.Clone();
        _multiParts = old._multiParts;
        _used = old._used;
        _min = old._min;
        _last = old._last;
        _partialSize = old._partialSize;
    }

    public override SPxPricer<R> Clone() => new SPxParMultPR<R>(this);

    public override void SetType(SimplexType tp)
    {
        if (tp == SimplexType.Enter)
        {
            _used = 0;
            _thesolver!.SetPricing(Pricing.Partial);
        }
        else
        {
            _thesolver!.SetPricing(Pricing.Full);
        }

        _thesolver.Weights.ReDim(0);
        _thesolver.CoWeights.ReDim(0);
        _thesolver.WeightsAreSetup = false;

        _last = 0;
        _min = _partialSize / 2;
    }

    public override void Load(SPxSolverBase<R> pSolver)
    {
        _thesolver = pSolver;
        _multiParts = (_thesolver.Dim() + _thesolver.CoDim()) / _partialSize + 1;
        Array.Resize(ref _pricSet, 10 * _partialSize);
    }

    public override SPxId SelectEnter()
    {
        SPxId id = new();
        R x;
        int i;
        int best = -1;

        Debug.Assert(_thesolver != null);
        SPxSolverBase<R> solver = _thesolver;
        int lastlast = -1;

        if (solver.Pricing == Pricing.Partial)
        {
            R val;
            R tol = -_thetolerance;
            lastlast = _last;

            for (i = _used - 1; i >= 0; --i)
            {
                int n = solver.Number(_pricSet[i].Id);

                if (solver.IsId(_pricSet[i].Id))
                {
                    solver.ComputePvec(n);
                    _pricSet[i].Test = val = solver.ComputeTest(n);
                }
                else
                    _pricSet[i].Test = val = solver.CoTest()[n];

                if (val >= tol)
                    _pricSet[i] = _pricSet[--_used];
            }

            while (_pricSet.Length - _used < _partialSize)
            {
                best = 0;

                for (i = 1; i < _used; ++i)
                {
                    if (_pricSet[i].Test > _pricSet[best].Test)
                        best = i;
                }

                _pricSet[best] = _pricSet[--_used];
            }

            do
            {
                _last = (_last + 1) % _multiParts;

                for (i = solver.CoDim() - _last - 1; i >= 0; i -= _multiParts)
                {
                    solver.ComputePvec(i);
                    x = solver.ComputeTest(i);

                    if (x < tol)
                    {
                        _pricSet[_used].Id = solver.Id(i);
                        _pricSet[_used].Test = x;
                        _used++;
                    }
                }

                for (i = solver.Dim() - _last - 1; i >= 0; i -= _multiParts)
                {
                    x = solver.CoTest()[i];

                    if (x < tol)
                    {
                        _pricSet[_used].Id = solver.CoId(i);
                        _pricSet[_used].Test = x;
                        _used++;
                    }
                }

                Debug.Assert(_used < _pricSet.Length);
            }
            while (_used < _min && _last != lastlast);

            if (_used > 0)
            {
                _min = (_used + 1);

                if (_min < 1)
                    _min = 1;

                if (_min > _partialSize)
                    _min = _partialSize;

                best = 0;

                for (i = 1; i < _used; ++i)
                {
                    if (_pricSet[i].Test < _pricSet[best].Test)
                        best = i;
                }

                id = _pricSet[best].Id;
            }

            return id;
        }
        else
        {
            Debug.Assert(solver.Pricing == Pricing.Full);
            R bestx = -_thetolerance;

            for (i = solver.Dim() - 1; i >= 0; --i)
            {
                x = solver.CoTest()[i];

                if (x < bestx)
                {
                    id = solver.CoId(i);
                    bestx = solver.CoTest()[i];
                }
            }

            for (i = solver.CoDim() - 1; i >= 0; --i)
            {
                x = solver.Test()[i];

                if (x < bestx)
                {
                    id = solver.Id(i);
                    bestx = solver.Test()[i];
                }
            }

            return id;
        }
    }

    public override int SelectLeave()
    {
        int i, n;
        R x;
        R best = -_thetolerance;

        Debug.Assert(_thesolver != null);
        n = -1;

        for (i = _thesolver.Dim() - 1; i >= 0; --i)
        {
            x = _thesolver.FTest()[i];

            if (x < best)
            {
                n = i;
                best = _thesolver.FTest()[i];
            }
        }

        return n;
    }
}
