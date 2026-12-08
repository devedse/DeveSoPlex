// Port of spxratiotester.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Abstract ratio test base class.</summary>
public abstract class SPxRatioTester<R> where R : struct, INumber<R>
{
    /// <summary>the solver</summary>
    protected SPxSolverBase<R>? _thesolver;
    /// <summary>name of the ratio tester</summary>
    protected string _name;
    /// <summary>internal storage of type</summary>
    protected SimplexType _type;
    /// <summary>allowed bound violation</summary>
    protected R _delta;
    protected Tolerances? _tolerances;

    protected SPxRatioTester(string name)
    {
        _thesolver = null;
        _name = name;
        _type = SimplexType.Leave;
        _delta = Num<R>.From(1e-6);
    }

    protected SPxRatioTester(SPxRatioTester<R> old)
    {
        _thesolver = old._thesolver;
        _name = old._name;
        _type = old._type;
        _delta = old._delta;
        _tolerances = old._tolerances;
    }

    /// <summary>get name of ratio tester.</summary>
    public virtual string GetName() => _name;

    /// <summary>loads LP.</summary>
    public virtual void Load(SPxSolverBase<R> pSolver) => _thesolver = pSolver;

    /// <summary>unloads LP.</summary>
    public virtual void Clear() => _thesolver = null;

    /// <summary>returns loaded LP solver.</summary>
    public virtual SPxSolverBase<R>? Solver() => _thesolver;

    /// <summary>set allowed bound violation</summary>
    public virtual void SetDelta(R newDelta)
    {
        R eps = Num<R>.From(_tolerances!.Epsilon);
        if (newDelta <= eps)
            _delta = eps;
        else
            _delta = newDelta;
    }

    /// <summary>get allowed bound violation</summary>
    public virtual R GetDelta() => _delta;

    /// <summary>set the tolerances</summary>
    public virtual void SetTolerances(Tolerances? newTolerances) => _tolerances = newTolerances;

    /// <summary>get the tolerances</summary>
    public Tolerances? Tolerances => _tolerances;

    /// <summary>selects index to leave the basis.</summary>
    public abstract int SelectLeave(ref R val, R enterTest, bool polish = false);

    /// <summary>selects variable Id to enter the basis.</summary>
    public abstract SPxId SelectEnter(ref R val, int leaveIdx, bool polish = false);

    /// <summary>sets Simplex type.</summary>
    public virtual void SetType(SimplexType type) { }

    /// <summary>clone function for polymorphism</summary>
    public abstract SPxRatioTester<R> Clone();
}
