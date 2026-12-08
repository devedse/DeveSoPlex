// Port of spxsimplifier.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Result of the simplification (C++ SPxSimplifier::Result).</summary>
public enum SimplifierResult
{
    /// <summary>simplification could be done</summary>
    Okay = 0,
    /// <summary>primal infeasibility was detected</summary>
    Infeasible = 1,
    /// <summary>dual infeasibility was detected</summary>
    DualInfeasible = 2,
    /// <summary>primal unboundedness was detected</summary>
    Unbounded = 3,
    /// <summary>the problem was so much simplified that it vanished</summary>
    Vanished = 4,
}

public static class SimplifierResultText
{
    /// <summary>Pretty-printing of simplifier status.</summary>
    public static string ToText(this SimplifierResult status) => status switch
    {
        SimplifierResult.Okay => "SUCCESS",
        SimplifierResult.Infeasible => "INFEASIBLE",
        SimplifierResult.DualInfeasible => "DUAL_INFEASIBLE",
        SimplifierResult.Unbounded => "UNBOUNDED",
        SimplifierResult.Vanished => "VANISHED",
        _ => "UNKNOWN",
    };
}

/// <summary>LP simplification abstract base class.</summary>
public abstract class SPxSimplifier<R> where R : struct, INumber<R>
{
    /// <summary>name of the simplifier</summary>
    protected string _name;
    /// <summary>user time used for simplification</summary>
    protected Timer _timeUsed;
    protected Timer.TimerType _timerType;
    /// <summary>number of removed rows</summary>
    protected int _remRows;
    /// <summary>number of removed columns</summary>
    protected int _remCols;
    /// <summary>number of removed nonzero coefficients</summary>
    protected int _remNzos;
    /// <summary>number of changed bounds</summary>
    protected int _chgBnds;
    /// <summary>number of change right-hand sides</summary>
    protected int _chgLRhs;
    /// <summary>number of kept bounds</summary>
    protected int _keptBnds;
    /// <summary>number of kept left- and right-hand sides</summary>
    protected int _keptLRhs;
    /// <summary>objective offset</summary>
    protected R _objoffset;
    /// <summary>minimal reduction (sum of removed rows/cols) to continue simplification</summary>
    protected R _minReduction;
    /// <summary>message handler</summary>
    protected SPxOut? spxout;
    /// <summary>tolerances used by the solver</summary>
    protected Tolerances? _tolerances;

    protected SPxSimplifier(string name, Timer.TimerType ttype = Timer.TimerType.UserTime)
    {
        _name = name;
        _timerType = ttype;
        _remRows = 0;
        _remCols = 0;
        _remNzos = 0;
        _chgBnds = 0;
        _chgLRhs = 0;
        _keptBnds = 0;
        _keptLRhs = 0;
        _objoffset = R.Zero;
        _minReduction = Num<R>.From(1e-4);
        spxout = null;
        _timeUsed = TimerFactory.CreateTimer(ttype);
    }

    protected SPxSimplifier(SPxSimplifier<R> old)
    {
        _name = old._name;
        _timerType = old._timerType;
        _remRows = old._remRows;
        _remCols = old._remCols;
        _remNzos = old._remNzos;
        _chgBnds = old._chgBnds;
        _chgLRhs = old._chgLRhs;
        _keptBnds = old._keptBnds;
        _keptLRhs = old._keptLRhs;
        _objoffset = old._objoffset;
        _minReduction = old._minReduction;
        spxout = old.spxout;
        _tolerances = old._tolerances;
        _timeUsed = TimerFactory.CreateTimer(_timerType);
    }

    /// <summary>clone function for polymorphism</summary>
    public abstract SPxSimplifier<R> Clone();

    /// <summary>get name of simplifier.</summary>
    public virtual string GetName() => _name;

    public virtual double TimeUsed() => _timeUsed.Time();

    /// <summary>simplify SPxLP <paramref name="lp"/></summary>
    public abstract SimplifierResult Simplify(SPxLPBase<R> lp, double remainingTime, bool keepbounds = false,
        uint seed = 0);

    /// <summary>reconstructs an optimal solution for the unsimplified LP.</summary>
    public abstract void Unsimplify(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
        ReadOnlySpan<VarStatus> rows, ReadOnlySpan<VarStatus> cols, bool isOptimal = true);

    /// <summary>returns result status of the simplification</summary>
    public abstract SimplifierResult Result();

    /// <summary>specifies whether an optimal solution has already been unsimplified.</summary>
    public virtual bool IsUnsimplified() => false;

    /// <summary>returns a reference to the unsimplified primal solution.</summary>
    public abstract VectorBase<R> UnsimplifiedPrimal();

    /// <summary>returns a reference to the unsimplified dual solution.</summary>
    public abstract VectorBase<R> UnsimplifiedDual();

    /// <summary>returns a reference to the unsimplified slack values.</summary>
    public abstract VectorBase<R> UnsimplifiedSlacks();

    /// <summary>returns a reference to the unsimplified reduced costs.</summary>
    public abstract VectorBase<R> UnsimplifiedRedCost();

    /// <summary>gets basis status for a single row.</summary>
    public abstract VarStatus GetBasisRowStatus(int i);

    /// <summary>gets basis status for a single column.</summary>
    public abstract VarStatus GetBasisColStatus(int j);

    /// <summary>get optimal basis.</summary>
    public abstract void GetBasis(Span<VarStatus> rows, Span<VarStatus> cols, int rowsSize = -1, int colsSize = -1);

    /// <summary>get objective offset.</summary>
    public virtual R GetObjoffset() => _objoffset;

    /// <summary>add objective offset.</summary>
    public virtual void AddObjoffset(R val) => _objoffset += val;

    /// <summary>set minimal reduction threshold to continue simplification</summary>
    public virtual void SetMinReduction(R minRed) => _minReduction = minRed;

    /// <summary>consistency check</summary>
    public virtual bool IsConsistent() => true;

    public void SetOutstream(SPxOut newOutstream) => spxout = newOutstream;

    /// <summary>set the _tolerances member variable</summary>
    public virtual void SetTolerances(Tolerances? newTolerances) => _tolerances = newTolerances;

    /// <summary>get the _tolerances member variable</summary>
    public Tolerances? Tolerances => _tolerances;
}
