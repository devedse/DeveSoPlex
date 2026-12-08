// Port of spxpapilo.h (SoPlex 9.0.0) for builds without PaPILO. Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>
/// PaPILO presolver interface. PaPILO is an external C++ library and is not part of this port, so this is the
/// stub used by SoPlex builds without PaPILO: it must never be called.
/// </summary>
public sealed class Presol<R> : SPxSimplifier<R> where R : struct, INumber<R>
{
    public Presol(Timer.TimerType ttype = Timer.TimerType.UserTime) : base("PaPILO", ttype) { }

    public Presol(Presol<R> old) : base(old) { }

    public override SPxSimplifier<R> Clone() => new Presol<R>(this);

    public override SimplifierResult Simplify(SPxLPBase<R> lp, double remainingTime, bool keepbounds = false, uint seed = 0)
    {
        Debug.Fail("PaPILO is not available");
        return SimplifierResult.Okay;
    }

    public override void Unsimplify(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
        ReadOnlySpan<VarStatus> rows, ReadOnlySpan<VarStatus> cols, bool isOptimal = true)
        => Debug.Fail("PaPILO is not available");

    public override SimplifierResult Result()
    {
        Debug.Fail("PaPILO is not available");
        return SimplifierResult.Okay;
    }

    public override bool IsUnsimplified()
    {
        Debug.Fail("PaPILO is not available");
        return false;
    }

    public override VectorBase<R> UnsimplifiedPrimal()
    {
        Debug.Fail("PaPILO is not available");
        return new VectorBase<R>();
    }

    public override VectorBase<R> UnsimplifiedDual()
    {
        Debug.Fail("PaPILO is not available");
        return new VectorBase<R>();
    }

    public override VectorBase<R> UnsimplifiedSlacks()
    {
        Debug.Fail("PaPILO is not available");
        return new VectorBase<R>();
    }

    public override VectorBase<R> UnsimplifiedRedCost()
    {
        Debug.Fail("PaPILO is not available");
        return new VectorBase<R>();
    }

    public override VarStatus GetBasisRowStatus(int i)
    {
        Debug.Fail("PaPILO is not available");
        return VarStatus.Undefined;
    }

    public override VarStatus GetBasisColStatus(int j)
    {
        Debug.Fail("PaPILO is not available");
        return VarStatus.Undefined;
    }

    public override void GetBasis(Span<VarStatus> rows, Span<VarStatus> cols, int rowsSize = -1, int colsSize = -1)
        => Debug.Fail("PaPILO is not available");
}
