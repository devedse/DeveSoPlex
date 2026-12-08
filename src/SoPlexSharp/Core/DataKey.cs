// Port of datakey.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

/// <summary>
/// Entry identifier class for items of a <see cref="DataSet{T}"/>. A DataKey consists of an integer
/// <see cref="Idx"/> (non-negative for valid keys) and a user information field <see cref="Info"/>.
/// </summary>
public struct DataKey : IEquatable<DataKey>
{
    /// <summary>user information to store values -1, 0, +1</summary>
    public int Info;
    /// <summary>(locally) unique key index</summary>
    public int Idx;

    /// <summary>Default constructor; constructs an invalid key.</summary>
    public DataKey()
    {
        Info = 0;
        Idx = -1;
    }

    public DataKey(int info, int idx)
    {
        Debug.Assert(info <= 1 && info >= -1);
        Info = info;
        Idx = idx;
    }

    /// <summary>gets the index number (Idx) of the DataKey.</summary>
    public readonly int GetIdx() => Idx;

    /// <summary>sets the index number (Idx) of the DataKey.</summary>
    public void SetIdx(int idx) => Idx = idx;

    /// <summary>returns true iff the DataKey is valid.</summary>
    public readonly bool IsValid => Idx >= 0;

    /// <summary>makes the DataKey invalid and clears the Info field.</summary>
    public void Invalidate()
    {
        Idx = -1;
        Info = 0;
    }

    public readonly bool Equals(DataKey other) => Info == other.Info && Idx == other.Idx;
    public override readonly bool Equals(object? obj) => obj is DataKey k && Equals(k);
    public override readonly int GetHashCode() => HashCode.Combine(Info, Idx);
    public static bool operator ==(DataKey a, DataKey b) => a.Equals(b);
    public static bool operator !=(DataKey a, DataKey b) => !a.Equals(b);
}
