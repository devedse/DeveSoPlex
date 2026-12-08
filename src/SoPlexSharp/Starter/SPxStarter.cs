// Port of spxstarter.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>SoPlex start basis generation base class.</summary>
public abstract class SPxStarter<R> where R : struct, INumber<R>
{
    /// <summary>name of the starter</summary>
    protected string _name;
    protected Tolerances? _tolerances;

    protected SPxStarter(string name) => _name = name;

    protected SPxStarter(SPxStarter<R> old)
    {
        _name = old._name;
        _tolerances = old._tolerances;
    }

    /// <summary>clone function for polymorphism</summary>
    public abstract SPxStarter<R> Clone();

    /// <summary>get name of starter.</summary>
    public virtual string GetName() => _name;

    /// <summary>generates start basis for loaded basis.</summary>
    public abstract void Generate(SPxSolverBase<R> @base);

    /// <summary>set the tolerances</summary>
    public virtual void SetTolerances(Tolerances? tolerances) => _tolerances = tolerances;

    /// <summary>get the tolerances</summary>
    public virtual Tolerances? Tolerances => _tolerances;

    /// <summary>checks consistency.</summary>
    public virtual bool IsConsistent() => true;
}
