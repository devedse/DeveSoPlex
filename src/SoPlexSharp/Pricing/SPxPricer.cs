// Port of spxpricer.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Abstract pricer base class: selects the entering/leaving variable of the simplex.</summary>
public abstract class SPxPricer<R> where R : struct, INumber<R>
{
    /// <summary>name of the pricer</summary>
    protected string _name;
    /// <summary>the solver</summary>
    protected SPxSolverBase<R>? _thesolver;
    /// <summary>violation bound</summary>
    protected R _thetolerance;
    protected Tolerances? _tolerances;

    /// <summary>Element of a price list (C++ SPxPricer::IdxElement).</summary>
    public struct IdxElement
    {
        public int Idx;
        public R Val;
    }

    /// <summary>Compare class to sort idx/val pairs, used for hypersparse pricing leaving (descending).</summary>
    public readonly struct IdxCompare : ISpxComparator<IdxElement>
    {
        public int Compare(IdxElement a, IdxElement b)
        {
            if (a.Val > b.Val)
                return -1;
            if (a.Val < b.Val)
                return 1;
            return 0;
        }
    }

    protected IdxCompare _compare;

    /// <summary>violation types (C++ SPxPricer::ViolationType) as stored in isInfeasible arrays</summary>
    protected const int NotViolated = (int)ViolationType.NotViolated;
    protected const int Violated = (int)ViolationType.Violated;
    protected const int ViolatedAndChecked = (int)ViolationType.ViolatedAndChecked;
    /// <summary>size of initial candidate list for hyper pricing (SOPLEX_HYPERPRICINGSIZE)</summary>
    protected const int HyperPricingSize = 100;

    protected SPxPricer(string name)
    {
        _name = name;
        _thesolver = null;
        _thetolerance = R.Zero;
    }

    protected SPxPricer(SPxPricer<R> old)
    {
        _name = old._name;
        _thesolver = old._thesolver;
        _thetolerance = old._thetolerance;
        _tolerances = old._tolerances;
    }

    /// <summary>get name of pricer.</summary>
    public virtual string GetName() => _name;

    /// <summary>loads LP.</summary>
    public virtual void Load(SPxSolverBase<R> pSolver) => _thesolver = pSolver;

    /// <summary>unloads LP.</summary>
    public virtual void Clear() => _thesolver = null;

    /// <summary>returns loaded SPxSolverBase object.</summary>
    public virtual SPxSolverBase<R>? Solver() => _thesolver;

    /// <summary>sets pricing tolerance.</summary>
    public virtual void SetPricingTolerance(R tol)
    {
        Debug.Assert(tol >= R.Zero);
        _thetolerance = tol;
    }

    /// <summary>returns violation bound.</summary>
    public virtual R PricingTolerance() => _thetolerance;

    /// <summary>set the tolerances</summary>
    public virtual void SetTolerances(Tolerances? newTolerances) => _tolerances = newTolerances;

    /// <summary>sets pricing type.</summary>
    public virtual void SetType(SimplexType type)
    {
        _thesolver!.Weights.ReDim(0);
        _thesolver.CoWeights.ReDim(0);
        _thesolver.WeightsAreSetup = false;
    }

    /// <summary>sets representation.</summary>
    public virtual void SetRep(Representation rep) { }

    /// <summary>returns selected index to leave basis.</summary>
    public abstract int SelectLeave();

    /// <summary>performs leaving pivot.</summary>
    public virtual void Left4(int n, SPxId id) { }

    /// <summary>selects Id to enter basis.</summary>
    public abstract SPxId SelectEnter();

    /// <summary>performs entering pivot.</summary>
    public virtual void Entered4(SPxId id, int n) { }

    /// <summary>n vectors have been added to loaded LP.</summary>
    public virtual void AddedVecs(int n) { }

    /// <summary>n covectors have been added to loaded LP.</summary>
    public virtual void AddedCoVecs(int n) { }

    /// <summary>vector i was removed from loaded LP.</summary>
    public virtual void RemovedVec(int i) { }

    /// <summary>vectors given by perm have been removed from loaded LP.</summary>
    public virtual void RemovedVecs(ReadOnlySpan<int> perm) { }

    /// <summary>covector i was removed from loaded LP.</summary>
    public virtual void RemovedCoVec(int i) { }

    /// <summary>covectors given by perm have been removed from loaded LP.</summary>
    public virtual void RemovedCoVecs(ReadOnlySpan<int> perm) { }

    /// <summary>consistency check</summary>
    public virtual bool IsConsistent() => true;

    /// <summary>clone function for polymorphism</summary>
    public abstract SPxPricer<R> Clone();
}
