// Port of stablesum.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Summation with compensation for floating point types (Kahan/Neumaier style as in SoPlex's
/// <c>StableSum&lt;double&gt;</c>); plain summation for all other number types.
/// </summary>
public struct StableSum<T> where T : INumberBase<T>
{
    private T _sum;
    private T _c;

    public StableSum(T init)
    {
        _sum = init;
        _c = T.Zero;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(T input)
    {
        if (typeof(T) == typeof(double))
        {
            T t = _sum + input;
            T z = t - _sum;
            T y = (_sum - (t - z)) + (input - z);
            _c += y;
            _sum = t;
        }
        else
        {
            _sum += input;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Sub(T input)
    {
        if (typeof(T) == typeof(double))
            Add(-input);
        else
            _sum -= input;
    }

    /// <summary>The value of the sum.</summary>
    public readonly T Value
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => typeof(T) == typeof(double) ? _sum + _c : _sum;
    }

    public static implicit operator T(StableSum<T> s) => s.Value;

    public override readonly string ToString() => Value.ToString() ?? "";
}
