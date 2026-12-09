// Port of idxset.h/.cpp and didxset.h/.cpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Set of indices. Indices are implicitly numbered 0..Size-1. Unlike the C++ class, the memory is always owned
/// (a managed array); <see cref="DIdxSet"/> adds automatic growth.
/// </summary>
public class IdxSet
{
    /// <summary>number of used indices</summary>
    internal int _num;
    /// <summary>length of array _idx</summary>
    internal int _len;
    /// <summary>array of indices</summary>
    internal int[] _idx;

    /// <summary>Constructs an IdxSet using the given index memory (taking ownership) with the first <paramref name="l"/> indices used.</summary>
    public IdxSet(int n, int[] imem, int l = 0)
    {
        _num = l;
        _len = n;
        _idx = imem;
    }

    /// <summary>Empty index set without index space.</summary>
    public IdxSet()
    {
        _num = 0;
        _len = 0;
        _idx = [];
    }

    /// <summary>copy constructor</summary>
    public IdxSet(IdxSet old)
    {
        _len = old._len;
        _idx = new int[Math.Max(_len, 0)];
        Array.Copy(old._idx, _idx, old._num);
        _num = old._num;
    }

    /// <summary>access <paramref name="n"/>'th index.</summary>
    public int Index(int n)
    {
        Debug.Assert(n >= 0 && n < Size);
        return _idx[n];
    }

    /// <summary>returns the number of used indices.</summary>
    public int Size
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _num;
    }

    /// <summary>returns the maximal number of indices which can be stored.</summary>
    public int Max => _len;

    /// <summary>returns the maximal index (-1 if empty).</summary>
    public int Dim()
    {
        int ddim = -1;
        for (int i = 0; i < Size; i++)
            if (ddim < _idx[i])
                ddim = _idx[i];
        return ddim;
    }

    /// <summary>returns the position of the first index <paramref name="i"/>, or -1.</summary>
    public int Pos(int i)
    {
        for (int n = 0; n < Size; n++)
            if (_idx[n] == i)
                return n;
        return -1;
    }

    /// <summary>appends <paramref name="n"/> uninitialized indices.</summary>
    public virtual void Add(int n)
    {
        Debug.Assert(n >= 0 && n + Size <= Max);
        _num += n;
    }

    /// <summary>appends all indices of <paramref name="set"/>.</summary>
    public virtual void Add(IdxSet set) => Add(set.Size, set._idx);

    /// <summary>appends <paramref name="n"/> indices in <paramref name="i"/>.</summary>
    public virtual void Add(int n, ReadOnlySpan<int> i)
    {
        Debug.Assert(n >= 0 && Size + n <= Max);
        for (int j = 0; j < n; j++)
            _idx[Size + j] = i[j];
        _num += n;
    }

    /// <summary>appends index <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual void AddIdx(int i)
    {
        Debug.Assert(Size < Max);
        _idx[_num++] = i;
    }

    /// <summary>removes indices at position numbers <paramref name="n"/> through <paramref name="m"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(int n, int m)
    {
        Debug.Assert(n <= m && m < Size && n >= 0);
        ++m;

        int cpy = m - n;
        int newnum = _num - cpy;
        cpy = (Size - m >= cpy) ? cpy : Size - m;

        do
        {
            --_num;
            --cpy;
            _idx[n + cpy] = _idx[_num];
        }
        while (cpy > 0);

        _num = newnum;
    }

    /// <summary>removes <paramref name="n"/>'th index.</summary>
    public void Remove(int n)
    {
        Debug.Assert(n >= 0 && n < Size);
        _idx[n] = _idx[--_num];
    }

    /// <summary>removes all indices.</summary>
    public void Clear() => _num = 0;

    /// <summary>assignment operator: copies all indices of rhs; grows memory if required.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public IdxSet Assign(IdxSet rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            if (Max < rhs.Size)
            {
                _len = rhs.Size;
                _idx = new int[_len];
            }

            for (_num = 0; _num < rhs.Size; ++_num)
                _idx[_num] = rhs._idx[_num];
        }

        Debug.Assert(Size == rhs.Size);
        Debug.Assert(Size <= Max);
        return this;
    }

    /// <summary>Direct access to the index memory (C++ <c>idx</c> pointer).</summary>
    internal int[] IndexMem => _idx;

    /// <summary>consistency check</summary>
    public bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        if (_len > 0 && _idx == null)
            return Spx.MsgInconsistent("IdxSet");
        for (int i = 0; i < Size; ++i)
        {
            if (Index(i) < 0)
                return Spx.MsgInconsistent("IdxSet");
            for (int j = 0; j < i; j++)
                if (Index(i) == Index(j))
                    return Spx.MsgInconsistent("IdxSet");
        }
#endif
        return true;
    }
}

/// <summary>Dynamic index set: <see cref="IdxSet"/> with automatic memory management.</summary>
public sealed class DIdxSet : IdxSet
{
    public DIdxSet(int n = 8) : base()
    {
        _len = n < 1 ? 1 : n;
        _idx = new int[_len];
    }

    public DIdxSet(IdxSet old) : base()
    {
        _len = old.Size < 1 ? 1 : old.Size;
        _idx = new int[_len];
        Assign(old);
    }

    public override void Add(int n)
    {
        if (Max - Size < n)
            SetMax(Size + n);
        base.Add(n);
    }

    public override void Add(IdxSet sv)
    {
        int n = sv.Size;
        if (Max - Size < n)
            SetMax(Size + n);
        base.Add(sv);
    }

    public override void Add(int n, ReadOnlySpan<int> i)
    {
        if (Max - Size < n)
            SetMax(Size + n);
        base.Add(n, i);
    }

    public override void AddIdx(int i)
    {
        if (Max <= Size)
            SetMax(Size + 1);
        base.AddIdx(i);
    }

    /// <summary>sets the maximum number of indices (not below Size, at least 1).</summary>
    public void SetMax(int newmax = 1)
    {
        Debug.Assert(Max > 0);
        _len = newmax < Size ? Size : newmax;
        _len = _len < 1 ? 1 : _len;

        // C++ uses realloc (often in place); grow the physical array geometrically to keep repeated
        // addIdx() calls (which raise max by one) amortized O(1). Max (the logical capacity) is unchanged.
        if (_idx.Length < _len)
            Array.Resize(ref _idx, Math.Max(_len, 2 * _idx.Length));
    }

    public DIdxSet AssignFrom(IdxSet sv)
    {
        if (!ReferenceEquals(this, sv))
        {
            SetMax(sv.Size);
            Assign(sv);
        }
        return this;
    }
}
