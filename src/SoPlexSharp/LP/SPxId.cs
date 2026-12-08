// Port of spxid.h/.cpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Ids for LP columns.</summary>
public struct SPxColId
{
    public int Info;
    public int Idx;

    public SPxColId()
    {
        Info = 0;
        Idx = -1;
    }

    /// <summary>Constructs a column id from a DataKey.</summary>
    public SPxColId(DataKey pKey)
    {
        Idx = pKey.Idx;
        Info = (int)SPxId.IdType.ColId;
    }

    /// <summary>Constructs a column id from an SPxId (must not be a row id).</summary>
    public SPxColId(SPxId pKey)
    {
        Debug.Assert(!pKey.IsSPxRowId);
        Idx = pKey.Idx;
        Info = (int)SPxId.IdType.ColId;
    }

    public readonly int GetIdx() => Idx;
    public readonly bool IsValid => Idx >= 0;

    public static implicit operator DataKey(SPxColId id) => new() { Info = id.Info, Idx = id.Idx };
}

/// <summary>Ids for LP rows.</summary>
public struct SPxRowId
{
    public int Info;
    public int Idx;

    public SPxRowId()
    {
        Info = 0;
        Idx = -1;
    }

    /// <summary>Constructs a row id from a DataKey.</summary>
    public SPxRowId(DataKey pKey)
    {
        Idx = pKey.Idx;
        Info = (int)SPxId.IdType.RowId;
    }

    /// <summary>Constructs a row id from an SPxId (must not be a column id).</summary>
    public SPxRowId(SPxId pKey)
    {
        Debug.Assert(!pKey.IsSPxColId);
        Idx = pKey.Idx;
        Info = (int)SPxId.IdType.RowId;
    }

    public readonly int GetIdx() => Idx;
    public readonly bool IsValid => Idx >= 0;

    public static implicit operator DataKey(SPxRowId id) => new() { Info = id.Info, Idx = id.Idx };
}

/// <summary>
/// Generic Ids for LP rows or columns. Both SPxColIds and SPxRowIds may be treated as SPxIds.
/// Note: the C++ equality operators compare object addresses and are therefore not provided.
/// </summary>
public struct SPxId
{
    /// <summary>type of the id.</summary>
    public enum IdType
    {
        /// <summary>row identifier.</summary>
        RowId = -1,
        /// <summary>invalid id.</summary>
        Invalid = 0,
        /// <summary>column identifier.</summary>
        ColId = 1,
    }

    public int Info;
    public int Idx;

    /// <summary>default constructor. Constructs an invalid id.</summary>
    public SPxId()
    {
        Info = (int)IdType.Invalid;
        Idx = -1;
    }

    /// <summary>constructs an id out of a column identifier.</summary>
    public SPxId(SPxColId cid)
    {
        Info = (int)IdType.ColId;
        Idx = cid.Idx;
    }

    /// <summary>constructs an id out of a row identifier.</summary>
    public SPxId(SPxRowId rid)
    {
        Info = (int)IdType.RowId;
        Idx = rid.Idx;
    }

    public static implicit operator SPxId(SPxColId cid) => new(cid);
    public static implicit operator SPxId(SPxRowId rid) => new(rid);
    public static implicit operator DataKey(SPxId id) => new() { Info = id.Info, Idx = id.Idx };

    /// <summary>returns the type of the id.</summary>
    public readonly IdType Type
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => Info != 0 ? (Info < 0 ? IdType.RowId : IdType.ColId) : IdType.Invalid;
    }

    /// <summary>returns TRUE iff the id is a valid column or row identifier.</summary>
    public readonly bool IsValid => Info != 0;

    /// <summary>makes the id invalid.</summary>
    public void Invalidate() => Info = 0;

    /// <summary>is id a row id?</summary>
    public readonly bool IsSPxRowId
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => Info < 0;
    }

    /// <summary>is id a column id?</summary>
    public readonly bool IsSPxColId
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => Info > 0;
    }

    public readonly int GetIdx() => Idx;

    /// <summary>value comparison (not available in C++, which compares addresses).</summary>
    public readonly bool SameAs(SPxId other) => Info == other.Info && Idx == other.Idx;

    /// <summary>less-than operator (compares the index).</summary>
    public static bool operator <(SPxId a, SPxId b) => a.Idx < b.Idx;

    public static bool operator >(SPxId a, SPxId b) => a.Idx > b.Idx;

    public override readonly string ToString()
    {
        string t = Type switch
        {
            IdType.RowId => "row ",
            IdType.ColId => "col ",
            IdType.Invalid => "Invalid ",
            _ => throw new SPxInternalCodeException("XSPXID01 This should never happen."),
        };
        return t + Idx + " (" + Info + ")";
    }
}
