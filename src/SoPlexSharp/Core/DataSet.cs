// Port of dataset.h and classset.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
// Both C++ classes implement the identical keyed-set algorithm; one generic C# class serves both.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Set of data objects with stable <see cref="DataKey"/>s and dense numbering 0..Num-1.
/// Elements are stored in slots (<c>theitem</c>); unused slots form a free list.
/// </summary>
public class DataSet<T>
{
    /// <summary>array of elements in the DataSet</summary>
    private T[] _itemData;
    /// <summary>element number (&gt;=0) or free list link (&lt;0) per slot</summary>
    private int[] _itemInfo;
    /// <summary>DataKey::idx's of elements</summary>
    private DataKey[] _key;
    /// <summary>length of arrays theitem and thekey</summary>
    private int _max;
    /// <summary>highest used element in theitem</summary>
    private int _size;
    /// <summary>number of elements in DataSet</summary>
    private int _num;
    /// <summary>first unused element in theitem</summary>
    private int _firstfree;

    public DataSet(int pmax = 8)
    {
        _max = pmax < 1 ? 8 : pmax;
        _size = 0;
        _num = 0;
        _firstfree = -_max - 1;
        _itemData = new T[_max];
        _itemInfo = new int[_max];
        _key = new DataKey[_max];
    }

    /// <summary>copy constructor</summary>
    public DataSet(DataSet<T> old)
    {
        _max = old._max;
        _size = old._size;
        _num = old._num;
        _firstfree = old._firstfree == -old._max - 1 ? -_max - 1 : old._firstfree;
        _itemData = (T[])old._itemData.Clone();
        _itemInfo = (int[])old._itemInfo.Clone();
        _key = (DataKey[])old._key.Clone();
    }

    /// <summary>adds an element and returns its key.</summary>
    public void Add(out DataKey newkey, T item) => Create(out newkey) = item;

    /// <summary>adds an element.</summary>
    public void Add(T item) => Create(out _) = item;

    /// <summary>creates a new data element and returns a reference to its slot.</summary>
    public ref T Create(out DataKey newkey)
    {
        Debug.Assert(Num < Max);
        newkey = new DataKey();

        if (_firstfree != -_max - 1)
        {
            newkey.Idx = -_firstfree - 1;
            _firstfree = _itemInfo[newkey.Idx];
        }
        else
            newkey.Idx = _size++;

        _key[_num] = newkey;
        _itemInfo[newkey.Idx] = _num;
        ++_num;

        return ref _itemData[newkey.Idx];
    }

    /// <summary>creates a new (uninitialized) data element and returns a reference to its slot.</summary>
    public ref T Create() => ref Create(out _);

    /// <summary>removes the <paramref name="removenum"/>'th element.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(int removenum)
    {
        if (Has(removenum))
        {
            int idx = _key[removenum].Idx;

            _itemInfo[idx] = _firstfree;
            _firstfree = -idx - 1;

            while (-_firstfree == _size)
            {
                _firstfree = _itemInfo[-_firstfree - 1];
                --_size;
            }

            --_num;

            if (removenum != _num)
            {
                _key[removenum] = _key[_num];
                _itemInfo[_key[removenum].Idx] = removenum;
            }
        }
    }

    /// <summary>removes element with key <paramref name="removekey"/>.</summary>
    public void Remove(DataKey removekey) => Remove(Number(removekey));

    /// <summary>
    /// remove multiple elements: all elements with perm[i] &lt; 0 are removed; on return perm[i] is the new
    /// number of element i.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(Span<int> perm)
    {
        int k, j, first = -1;

        // setup permutation and remove items
        for (k = j = 0; k < Num; ++k)
        {
            if (perm[k] >= 0) // j has not been removed ...
                perm[k] = j++;
            else
            {
                int idx = _key[k].Idx;
                _itemInfo[idx] = _firstfree;
                _firstfree = -idx - 1;

                if (first < 0)
                    first = k;
            }
        }

        if (first >= 0) // move remaining items
        {
            for (k = first, j = Num; k < j; ++k)
            {
                if (perm[k] >= 0)
                {
                    _key[perm[k]] = _key[k];
                    _itemInfo[_key[k].Idx] = perm[k];
                    _key[k].Idx = -1;
                }
                else
                    --_num;
            }
        }
    }

    /// <summary>remove <paramref name="n"/> elements given by <paramref name="keys"/> and <paramref name="perm"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(ReadOnlySpan<DataKey> keys, int n, Span<int> perm)
    {
        for (int i = Num - 1; i >= 0; --i)
            perm[i] = i;

        while (--n >= 0)
            perm[Number(keys[n])] = -1;

        Remove(perm);
    }

    /// <summary>remove <paramref name="n"/> elements given by <paramref name="keys"/>.</summary>
    public void Remove(ReadOnlySpan<DataKey> keys, int n) => Remove(keys, n, new int[Num]);

    /// <summary>remove <paramref name="n"/> elements given by numbers <paramref name="nums"/> and <paramref name="perm"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(ReadOnlySpan<int> nums, int n, Span<int> perm)
    {
        for (int i = Num - 1; i >= 0; --i)
            perm[i] = i;

        while (--n >= 0)
            perm[nums[n]] = -1;

        Remove(perm);
    }

    /// <summary>remove <paramref name="n"/> elements given by numbers <paramref name="nums"/>.</summary>
    public void Remove(ReadOnlySpan<int> nums, int n) => Remove(nums, n, new int[Num]);

    /// <summary>remove all elements.</summary>
    public void Clear()
    {
        _size = 0;
        _num = 0;
        _firstfree = -_max - 1;
    }

    /// <summary>returns element number <paramref name="n"/>.</summary>
    public ref T this[int n]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            Debug.Assert(n >= 0 && n < _num);
            return ref _itemData[_key[n].Idx];
        }
    }

    /// <summary>returns element with DataKey <paramref name="k"/>.</summary>
    public ref T this[DataKey k]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            Debug.Assert(k.Idx < _size);
            return ref _itemData[k.Idx];
        }
    }

    /// <summary>returns element in slot <paramref name="slot"/> (the C++ item pointer).</summary>
    internal ref T Slot(int slot) => ref _itemData[slot];

    /// <summary>returns maximum number of elements that would fit into DataSet.</summary>
    public int Max => _max;

    /// <summary>returns number of elements currently in DataSet.</summary>
    public int Num
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _num;
    }

    /// <summary>returns the maximum DataKey::idx currently in DataSet.</summary>
    public int Size => _size;

    /// <summary>returns DataKey of the <paramref name="n"/>'th element.</summary>
    public DataKey Key(int n)
    {
        Debug.Assert(n >= 0 && n < Num);
        return _key[n];
    }

    /// <summary>returns DataKey of the element in slot <paramref name="slot"/>.</summary>
    internal DataKey KeyOfSlot(int slot)
    {
        Debug.Assert(NumberOfSlot(slot) >= 0);
        return _key[NumberOfSlot(slot)];
    }

    /// <summary>returns the number of the element with DataKey <paramref name="k"/>.</summary>
    public int Number(DataKey k)
    {
        if (k.Idx < 0 || k.Idx >= Size)
            throw new SPxException("Invalid index");
        return _itemInfo[k.Idx];
    }

    /// <summary>returns the number of the element in slot <paramref name="slot"/> (C++ number(const T*)).</summary>
    internal int NumberOfSlot(int slot)
    {
        if (slot < 0 || slot >= Size)
            throw new SPxException("Invalid index");
        return _itemInfo[slot];
    }

    /// <summary>is k a valid DataKey of an element in DataSet?</summary>
    public bool Has(DataKey k) => _itemInfo[k.Idx] >= 0;

    /// <summary>is n a valid number of an element in DataSet?</summary>
    public bool Has(int n) => n >= 0 && n < Num;

    /// <summary>does the element in slot <paramref name="slot"/> belong to the DataSet?</summary>
    internal bool HasSlot(int slot) => slot >= 0 && slot < Size && _itemInfo[slot] >= 0;

    /// <summary>
    /// resets max() to <paramref name="newmax"/>. Unlike C++ (where element addresses may move and the
    /// difference is returned) element storage moves are transparent in C#; always returns 0.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public long ReMax(int newmax = 0)
    {
        newmax = newmax < Size ? Size : newmax;

        // fix the terminating link of the free list to the new maximum
        // (the C++ code computes this pointer but never updates it; see PORTING.md)
        int oldTerm = -_max - 1;
        int newTerm = -newmax - 1;
        if (_firstfree == oldTerm)
            _firstfree = newTerm;
        else
        {
            int slot = -1 - _firstfree;
            while (_itemInfo[slot] != oldTerm)
                slot = -1 - _itemInfo[slot];
            _itemInfo[slot] = newTerm;
        }

        _max = newmax;
        Array.Resize(ref _itemData, _max);
        Array.Resize(ref _itemInfo, _max);
        Array.Resize(ref _key, _max);
        return 0;
    }

    /// <summary>assignment operator (element values are copied shallowly).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public DataSet<T> Assign(DataSet<T> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            int i;

            if (rhs.Size > Max)
                ReMax(rhs.Size);

            Clear();

            for (i = 0; i < rhs.Size; ++i)
            {
                _itemData[i] = rhs._itemData[i];
                _itemInfo[i] = rhs._itemInfo[i];
            }

            for (i = 0; i < rhs.Num; ++i)
                _key[i] = rhs._key[i];

            if (rhs._firstfree == -rhs._max - 1)
                _firstfree = -_max - 1;
            else
            {
                _firstfree = rhs._firstfree;
                i = rhs._firstfree;

                while (rhs._itemInfo[-i - 1] != -rhs._max - 1)
                    i = rhs._itemInfo[-i - 1];

                _itemInfo[-i - 1] = -_max - 1;
            }

            _num = rhs._num;
            _size = rhs._size;
        }

        return this;
    }

    /// <summary>consistency check</summary>
    public bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        if (_size > _max || _num > _max || _num > _size)
            return Spx.MsgInconsistent("DataSet");
        if (_size == _num && _firstfree != -_max - 1)
            return Spx.MsgInconsistent("DataSet");
        if (_size != _num && _firstfree == -_max - 1)
            return Spx.MsgInconsistent("DataSet");
        for (int i = 0; i < _num; ++i)
            if (_itemInfo[_key[i].Idx] != i)
                return Spx.MsgInconsistent("DataSet");
#endif
        return true;
    }
}
