// Port of spxautopr.h/.hpp and spxhybridpr.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Automatic pricer: starts with Devex and switches to steepest edge after <c>switchIters</c> iterations.</summary>
public sealed class SPxAutoPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    /// <summary>number of iterations before switching pricers</summary>
    private readonly int _switchIters;
    /// <summary>internal Devex pricer</summary>
    private readonly SPxDevexPR<R> _devex;
    /// <summary>internal Steepest edge pricer</summary>
    private readonly SPxSteepExPR<R> _steep;
    /// <summary>currently selected pricer</summary>
    private SPxPricer<R> _activepricer;

    public SPxAutoPR() : base("Auto")
    {
        _switchIters = 10000;
        _devex = new SPxDevexPR<R>();
        _steep = new SPxSteepExPR<R>();
        _activepricer = _devex;
    }

    public SPxAutoPR(SPxAutoPR<R> old) : base(old)
    {
        _switchIters = old._switchIters;
        _devex = new SPxDevexPR<R>(old._devex);
        _steep = new SPxSteepExPR<R>(old._steep);
        Debug.Assert(ReferenceEquals(old._activepricer, old._devex) || ReferenceEquals(old._activepricer, old._steep));
        _activepricer = ReferenceEquals(old._activepricer, old._devex) ? _devex : _steep;
    }

    public override SPxPricer<R> Clone() => new SPxAutoPR<R>(this);

    public override void Load(SPxSolverBase<R> pSolver)
    {
        _steep.Load(pSolver);
        _devex.Load(pSolver);
        _thesolver = pSolver;
        SetType(pSolver.Type);
    }

    public override void Clear()
    {
        _steep.Clear();
        _devex.Clear();
        _thesolver = null;
    }

    public override void SetPricingTolerance(R tol)
    {
        _steep.SetPricingTolerance(tol);
        _devex.SetPricingTolerance(tol);
        _thetolerance = tol;
    }

    public override void SetType(SimplexType tp) => _activepricer.SetType(tp);

    public override void SetRep(Representation rep)
    {
        _steep.SetRep(rep);
        _devex.SetRep(rep);
    }

    /// <summary>switches active pricing method</summary>
    private bool SetActivePricer(SimplexType type)
    {
        // switch to steep as soon as switchIters is reached
        if (ReferenceEquals(_activepricer, _devex) && _thesolver!.Iterations() >= _switchIters)
        {
            _activepricer = _steep;
            _activepricer.SetType(type);
            return true;
        }
        // use devex for the iterations < switchIters
        else if (ReferenceEquals(_activepricer, _steep) && _thesolver!.Iterations() < _switchIters)
        {
            _activepricer = _devex;
            _activepricer.SetType(type);
            return true;
        }

        return false;
    }

    public override int SelectLeave()
    {
        if (SetActivePricer(SimplexType.Leave))
            _thesolver!.spxout?.Msg(SPxOut.Verbosity.Info1, " --- active pricer: " + _activepricer.GetName() + "\n");

        return _activepricer.SelectLeave();
    }

    public override void Left4(int n, SPxId id) => _activepricer.Left4(n, id);

    public override SPxId SelectEnter()
    {
        if (SetActivePricer(SimplexType.Enter))
            _thesolver!.spxout?.Msg(SPxOut.Verbosity.Info1, " --- active pricer: " + _activepricer.GetName() + "\n");

        return _activepricer.SelectEnter();
    }

    public override void Entered4(SPxId id, int n) => _activepricer.Entered4(id, n);
}

/// <summary>Hybrid pricer: chooses between steepest edge and partial multiple pricing.</summary>
public sealed class SPxHybridPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    /// <summary>steepest edge pricer</summary>
    private readonly SPxSteepPR<R> _steep;
    /// <summary>partial multiple pricer</summary>
    private readonly SPxParMultPR<R> _parmult;
    /// <summary>devex pricer</summary>
    private readonly SPxDevexPR<R> _devex;
    /// <summary>the currently used pricer</summary>
    private SPxPricer<R>? _thepricer;
    /// <summary>factor between dim and coDim of the problem to decide about the pricer</summary>
    private readonly R _hybridFactor;

    public SPxHybridPR() : base("Hybrid")
    {
        _steep = new SPxSteepPR<R>();
        _parmult = new SPxParMultPR<R>();
        _devex = new SPxDevexPR<R>();
        _thepricer = null;
        _hybridFactor = Num<R>.From(3.0); // we want the ParMult pricer
    }

    public SPxHybridPR(SPxHybridPR<R> old) : base(old)
    {
        _steep = new SPxSteepPR<R>(old._steep);
        _parmult = new SPxParMultPR<R>(old._parmult);
        _devex = new SPxDevexPR<R>(old._devex);
        _hybridFactor = old._hybridFactor;

        if (ReferenceEquals(old._thepricer, old._steep))
            _thepricer = _steep;
        else if (ReferenceEquals(old._thepricer, old._parmult))
            _thepricer = _parmult;
        else if (ReferenceEquals(old._thepricer, old._devex))
            _thepricer = _devex;
        else // old.thepricer should be nullptr
            _thepricer = null;
    }

    public override SPxPricer<R> Clone() => new SPxHybridPR<R>(this);

    public override bool IsConsistent() => true;

    public override void Load(SPxSolverBase<R> pSolver)
    {
        _steep.Load(pSolver);
        _devex.Load(pSolver);
        _parmult.Load(pSolver);
        _thesolver = pSolver;
        SetType(pSolver.Type);
    }

    public override void Clear()
    {
        _steep.Clear();
        _devex.Clear();
        _parmult.Clear();
        _thesolver = null;
    }

    public override void SetPricingTolerance(R tol)
    {
        _steep.SetPricingTolerance(tol);
        _devex.SetPricingTolerance(tol);
        _parmult.SetPricingTolerance(tol);
    }

    public override void SetType(SimplexType tp)
    {
        if (tp == SimplexType.Leave)
        {
            _thepricer = _steep;
            _thesolver!.SetPricing(Pricing.Full);
        }
        else
        {
            if (R.CreateTruncating(_thesolver!.Dim()) > _hybridFactor * R.CreateTruncating(_thesolver.CoDim()))
            {
                // thepricer = &devex;
                _thepricer = _steep;
                _thesolver.SetPricing(Pricing.Full);
            }
            else
            {
                _thepricer = _parmult;
                _thesolver.SetPricing(Pricing.Partial);
            }
        }

        _thesolver.spxout?.Msg(SPxOut.Verbosity.Info1, "IPRHYB01 switching to " + _thepricer.GetName() + "\n");

        _thepricer.SetType(tp);
    }

    public override void SetRep(Representation rep)
    {
        _steep.SetRep(rep);
        _devex.SetRep(rep);
        _parmult.SetRep(rep);
    }

    public override int SelectLeave() => _thepricer!.SelectLeave();

    public override void Left4(int n, SPxId id) => _thepricer!.Left4(n, id);

    public override SPxId SelectEnter() => _thepricer!.SelectEnter();

    public override void Entered4(SPxId id, int n) => _thepricer!.Entered4(id, n);

    public override void AddedVecs(int n)
    {
        _steep.AddedVecs(n);
        _devex.AddedVecs(n);
        _parmult.AddedVecs(n);
    }

    public override void AddedCoVecs(int n)
    {
        _steep.AddedCoVecs(n);
        _devex.AddedCoVecs(n);
        _parmult.AddedCoVecs(n);
    }
}
