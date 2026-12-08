// Port of solbase.h / sol.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>
/// Class for storing a primal-dual solution with basis information. The members are accessible by
/// <see cref="SoPlexBase{R}"/> (C++ friend).
/// </summary>
public sealed class SolBase<R> where R : struct, INumber<R>
{
    internal readonly VectorBase<R> _primal;
    internal readonly VectorBase<R> _slacks;
    internal readonly VectorBase<R> _primalRay;
    internal readonly VectorBase<R> _dual;
    internal readonly VectorBase<R> _redCost;
    internal readonly VectorBase<R> _dualFarkas;

    internal R _objVal;

    internal bool _isPrimalFeasible;
    internal bool _hasPrimalRay;
    internal bool _isDualFeasible;
    internal bool _hasDualFarkas;

    /// <summary>default constructor only for friends</summary>
    internal SolBase()
    {
        _primal = new VectorBase<R>();
        _slacks = new VectorBase<R>();
        _primalRay = new VectorBase<R>();
        _dual = new VectorBase<R>();
        _redCost = new VectorBase<R>();
        _dualFarkas = new VectorBase<R>();
        _objVal = R.Zero;
        Invalidate();
    }

    /// <summary>constructor from primal, dual and reduced cost vectors (copies them).</summary>
    public SolBase(VectorBase<R> primal, VectorBase<R> dual, VectorBase<R> reducedCosts) : this()
    {
        _primal.Assign(primal);
        _dual.Assign(dual);
        _redCost.Assign(reducedCosts);
        _hasDualFarkas = false;
        _hasPrimalRay = false;
    }

    /// <summary>is the stored solution primal feasible?</summary>
    public bool IsPrimalFeasible() => _isPrimalFeasible;

    /// <summary>gets the primal solution vector; returns true on success</summary>
    public bool GetPrimalSol(VectorBase<R> vector)
    {
        vector.Assign(_primal);
        return _isPrimalFeasible;
    }

    /// <summary>gets the vector of slack values; returns true on success</summary>
    public bool GetSlacks(VectorBase<R> vector)
    {
        vector.Assign(_slacks);
        return _isPrimalFeasible;
    }

    /// <summary>is a primal unbounded ray available?</summary>
    public bool HasPrimalRay() => _hasPrimalRay;

    /// <summary>gets the primal unbounded ray if available; returns true on success</summary>
    public bool GetPrimalRaySol(VectorBase<R> vector)
    {
        if (_hasPrimalRay)
            vector.Assign(_primalRay);

        return _hasPrimalRay;
    }

    /// <summary>is a dual solution available?</summary>
    public bool IsDualFeasible() => _isDualFeasible;

    /// <summary>gets the dual solution vector; returns true on success</summary>
    public bool GetDualSol(VectorBase<R> vector)
    {
        vector.Assign(_dual);
        return _isDualFeasible;
    }

    /// <summary>gets the vector of reduced cost values; returns true on success</summary>
    public bool GetRedCostSol(VectorBase<R> vector)
    {
        vector.Assign(_redCost);
        return _isDualFeasible;
    }

    /// <summary>is a dual farkas ray available?</summary>
    public bool HasDualFarkas() => _hasDualFarkas;

    /// <summary>gets the Farkas proof if available; returns true on success</summary>
    public bool GetDualFarkasSol(VectorBase<R> vector)
    {
        if (_hasDualFarkas)
            vector.Assign(_dualFarkas);

        return _hasDualFarkas;
    }

    private static ReadOnlySpan<Rational> AsRational(VectorBase<R> v)
    {
        if (typeof(R) != typeof(Rational))
            throw new InvalidOperationException("size statistics are only available for rational solutions");

        // R is Rational here: reinterpret the vector object (MemoryMarshal.Cast does not allow reference fields)
        return System.Runtime.CompilerServices.Unsafe.As<VectorBase<Rational>>(v).AsSpan();
    }

    /// <summary>returns total size of primal solution</summary>
    public int TotalSizePrimal(int @base = 2)
    {
        int size = 0;

        if (_isPrimalFeasible)
            size += Rational.TotalSizeRational(AsRational(_primal), _primal.Dim, @base);

        if (_hasPrimalRay)
            size += Rational.TotalSizeRational(AsRational(_primalRay), _primalRay.Dim, @base);

        return size;
    }

    /// <summary>returns total size of dual solution</summary>
    public int TotalSizeDual(int @base = 2)
    {
        int size = 0;

        if (_isDualFeasible)
            size += Rational.TotalSizeRational(AsRational(_dual), _dual.Dim, @base);

        if (_hasDualFarkas)
            size += Rational.TotalSizeRational(AsRational(_dualFarkas), _dualFarkas.Dim, @base);

        return size;
    }

    /// <summary>returns size of least common multiple of denominators in primal solution</summary>
    public int DlcmSizePrimal(int @base = 2)
    {
        int size = 0;

        if (_isPrimalFeasible)
            size += Rational.DlcmSizeRational(AsRational(_primal), _primal.Dim, @base);

        if (_hasPrimalRay)
            size += Rational.DlcmSizeRational(AsRational(_primalRay), _primalRay.Dim, @base);

        return size;
    }

    /// <summary>returns  size of least common multiple of denominators in dual solution</summary>
    public int DlcmSizeDual(int @base = 2)
    {
        int size = 0;

        if (_isDualFeasible)
            size += Rational.DlcmSizeRational(AsRational(_dual), _dual.Dim, @base);

        if (_hasDualFarkas)
            size += Rational.DlcmSizeRational(AsRational(_dualFarkas), _dualFarkas.Dim, @base);

        return size;
    }

    /// <summary>returns size of largest denominator in primal solution</summary>
    public int DmaxSizePrimal(int @base = 2)
    {
        int size = 0;

        if (_isPrimalFeasible)
            size += Rational.DmaxSizeRational(AsRational(_primal), _primal.Dim, @base);

        if (_hasPrimalRay)
            size += Rational.DmaxSizeRational(AsRational(_primalRay), _primalRay.Dim, @base);

        return size;
    }

    /// <summary>returns size of largest denominator in dual solution</summary>
    public int DmaxSizeDual(int @base = 2)
    {
        int size = 0;

        if (_isDualFeasible)
            size += Rational.DmaxSizeRational(AsRational(_dual), _dual.Dim, @base);

        if (_hasDualFarkas)
            size += Rational.DmaxSizeRational(AsRational(_dualFarkas), _dualFarkas.Dim, @base);

        return size;
    }

    /// <summary>invalidate solution</summary>
    public void Invalidate()
    {
        _isPrimalFeasible = false;
        _hasPrimalRay = false;
        _isDualFeasible = false;
        _hasDualFarkas = false;
    }

    /// <summary>assignment operator (also between number types).</summary>
    internal SolBase<R> Assign<S>(SolBase<S> sol) where S : struct, INumber<S>
    {
        if (!ReferenceEquals(this, sol))
        {
            _isPrimalFeasible = sol._isPrimalFeasible;
            _primal.Assign(sol._primal);
            _slacks.Assign(sol._slacks);
            _objVal = R.CreateTruncating(sol._objVal);

            _hasPrimalRay = sol._hasPrimalRay;

            if (_hasPrimalRay)
                _primalRay.Assign(sol._primalRay);

            _isDualFeasible = sol._isDualFeasible;
            _dual.Assign(sol._dual);
            _redCost.Assign(sol._redCost);

            _hasDualFarkas = sol._hasDualFarkas;

            if (_hasDualFarkas)
                _dualFarkas.Assign(sol._dualFarkas);
        }

        return this;
    }
}
