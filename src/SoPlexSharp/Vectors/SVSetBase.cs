// Port of svsetbase.h (with the ClassArray/ClassSet/IdList machinery it uses) (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Sparse vector set: a set of <see cref="SVectorBase{R}"/>s sharing one big nonzero memory block. Each vector
/// has a stable <see cref="DataKey"/>; vectors are numbered 0..Num-1.
/// </summary>
public class SVSetBase<R> where R : struct, INumber<R>
{
    /// <summary>SVectorBase with prev/next links (C++ SVSetBase::DLPSV).</summary>
    internal sealed class DLPSV : SVectorBase<R>
    {
        internal DLPSV? _next;
        internal DLPSV? _prev;
        /// <summary>slot of this vector in the ClassSet (C++: its address).</summary>
        internal int _slot;
        internal readonly SVSetBase<R> _owner;

        internal DLPSV(SVSetBase<R> owner, int slot) : base()
        {
            _owner = owner;
            _slot = slot;
        }
    }

    // ------------------------------------------------------------------------------------------
    // ClassArray<Nonzero<R>> part (nonzero memory)
    // ------------------------------------------------------------------------------------------
    private Nonzero<R>[] _data;
    private int _thesize;
    private readonly double _memFactor;

    // ------------------------------------------------------------------------------------------
    // ClassSet<DLPSV> and IdList<DLPSV>
    // ------------------------------------------------------------------------------------------
    private readonly DataSet<DLPSV?> _set;
    private DLPSV? _first;
    private DLPSV? _last;

    /// <summary>an estimate of the unused memory</summary>
    private int _unusedMem;
    /// <summary>counter for how often unusedMem has been updated since last exact value</summary>
    private int _numUnusedMemUpdates;
    /// <summary>sparse vector memory enlargement factor</summary>
    private readonly double _factor;

    public SVSetBase(int pmax = -1, int pmemmax = -1, double pfac = 1.1, double pmemFac = 1.2)
    {
        int memmax = pmemmax > 0 ? pmemmax : 8 * (pmax > 0 ? pmax : 8);
        _thesize = 0;
        _data = new Nonzero<R>[memmax > 0 ? memmax : 1];
        _memFactor = pmemFac;
        _set = new DataSet<DLPSV?>(pmax > 0 ? pmax : 8);
        _unusedMem = 0;
        _numUnusedMemUpdates = 0;
        _factor = pfac;
    }

    /// <summary>Copy constructor.</summary>
    public SVSetBase(SVSetBase<R> old) : this(old.Max, old.MemMax, old._factor, old._memFactor)
    {
        _unusedMem = old._unusedMem;
        _numUnusedMemUpdates = old._numUnusedMemUpdates;
        Assign(old);
    }

    // ------------------------------------------------------------------------------------------
    // ClassArray helpers
    // ------------------------------------------------------------------------------------------

    /// <summary>ClassArray::reMax: returns true if the memory moved.</summary>
    private bool ArrayReMax(int newMax = 1, int newSize = -1)
    {
        if (newSize < 0)
            newSize = _thesize;
        if (newMax < 1)
            newMax = 1;
        if (newMax < newSize)
            newMax = newSize;
        if (newMax == _data.Length)
        {
            _thesize = newSize;
            return false;
        }

        var newMem = new Nonzero<R>[newMax];
        Array.Copy(_data, newMem, Math.Min(_thesize, newSize));
        _data = newMem;
        _thesize = newSize;
        return true;
    }

    /// <summary>ClassArray::reSize: returns true if the memory moved.</summary>
    private bool ArrayReSize(int newsize)
    {
        if (newsize > _data.Length)
            return ArrayReMax((int)(_memFactor * newsize), newsize);
        _thesize = newsize < 0 ? 0 : newsize;
        return false;
    }

    /// <summary>ClassArray::insert(i, n): returns true if the memory moved.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private bool ArrayInsert(int i, int n)
    {
        Debug.Assert(n >= 0 && i >= 0 && i <= _thesize);
        bool moved = false;
        if (n > 0)
        {
            int j = _thesize;
            moved = ArrayReSize(_thesize + n);
            while (j > i)
            {
                j--;
                _data[j + n] = _data[j];
            }
        }
        return moved;
    }

    private void ArrayRemoveLast(int m = 1)
    {
        Debug.Assert(m >= 0 && m <= _thesize);
        _thesize -= m;
    }

    // ------------------------------------------------------------------------------------------
    // IdList helpers
    // ------------------------------------------------------------------------------------------

    private DLPSV? ListNext(DLPSV elem) => elem == _last ? null : elem._next;

    private void ListAppend(DLPSV elem)
    {
        if (_last != null)
        {
            _last._next = elem;
            elem._prev = _last;
        }
        else
            _first = elem;
        _last = elem;
    }

    private void ListRemove(DLPSV elem)
    {
        if (elem == _first)
        {
            _first = ListNext(elem);
            if (_first == null)
                _last = null;
        }
        else if (elem == _last)
            _last = elem._prev;
        else
        {
            elem._next!._prev = elem._prev;
            elem._prev!._next = elem._next;
        }
    }

    // ------------------------------------------------------------------------------------------
    // private helpers
    // ------------------------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void CountUnusedMem()
    {
        _unusedMem = MemSize;
        for (DLPSV? ps = _first; ps != null; ps = ListNext(ps))
            _unusedMem -= ps.Size;
        _numUnusedMemUpdates = 0;
    }

    private void UpdateUnusedMemEstimation(int change)
    {
        _unusedMem += change;
        _numUnusedMemUpdates++;

        if (_unusedMem < 0 || _unusedMem > MemSize || _numUnusedMemUpdates >= 1000000)
            CountUnusedMem();
    }

    /// <summary>Provides enough vector memory for <paramref name="n"/> more SVectorBases.</summary>
    private void EnsurePSVec(int n)
    {
        if (Num + n > Max)
        {
            Debug.Assert(_factor > 1);
            ReMax((int)(_factor * Max) + 8 + n);
        }
    }

    /// <summary>Provides enough nonzero memory for <paramref name="n"/> more Nonzeros.</summary>
    private void EnsureMem(int n, bool shortenLast = true)
    {
        if (MemSize + n <= MemMax)
            return;

        if (_last != null && shortenLast)
        {
            // get last vector
            DLPSV ps = _last;
            int unusedPsMem = ps.Max - ps.Size;
            Debug.Assert(unusedPsMem >= 0);

            // decrease the used memory size by the unused memory of the last vector
            ArrayRemoveLast(unusedPsMem);

            // decrease the space of the last vector
            ps.SetMax(ps.Size);

            UpdateUnusedMemEstimation(-unusedPsMem);
        }

        // if the missing memory can be acquired by packing the memory, we prefer this to allocating new memory
        int missingMem = MemSize + n - MemMax;

        if (missingMem > 0 && missingMem <= _unusedMem && _unusedMem > (_memFactor - 1.0) * MemMax)
            MemPack();

        // if the unused memory was not sufficient, we have to reallocate
        if (MemSize + n > MemMax)
        {
            int newMax = (int)(_memFactor * MemMax);

            if (MemSize + n > newMax)
                newMax = MemSize + n;

            MemRemax(newMax);
        }
    }

    /// <summary>Deleting a vector from the data array and the list.</summary>
    private void DeleteVec(DLPSV ps)
    {
        // delete last entries
        if (ps == _last)
        {
            ArrayRemoveLast(ps.Max);
            UpdateUnusedMemEstimation(ps.Size - ps.Max);
        }
        // merge space of predecessor with position which will be deleted
        else if (ps != _first)
        {
            SVectorBase<R> prev = ps._prev!;
            int sz = prev.Size;
            prev.SetMem(prev.Max + ps.Max, prev._mem, prev._off);
            prev.SetSize(sz);
            UpdateUnusedMemEstimation(ps.Size);
        }
        // simply remove the front entries
        else
        {
            UpdateUnusedMemEstimation(ps.Size);
        }

        ListRemove(ps);
    }

    /// <summary>Repoints all vectors to the (reallocated) nonzero memory.</summary>
    private void RepointAll()
    {
        for (DLPSV? ps = _first; ps != null; ps = ListNext(ps))
            ps._mem = _data;
    }

    // ------------------------------------------------------------------------------------------
    // Extension
    // ------------------------------------------------------------------------------------------

    /// <summary>Adds <paramref name="svec"/> to the set.</summary>
    public void Add(SVectorBase<R> svec)
    {
        EnsurePSVec(1);
        SVectorBase<R> newSvec = Create(svec.Size);
        newSvec.Assign(svec);
    }

    /// <summary>Adds <paramref name="svec"/> to the set and returns its key.</summary>
    public void Add(out DataKey nkey, SVectorBase<R> svec)
    {
        EnsurePSVec(1);
        SVectorBase<R> newSvec = Create(out nkey, svec.Size);
        newSvec.Assign(svec);
    }

    /// <summary>Adds a vector given by value/index arrays to the set and returns its key.</summary>
    public void Add<S>(out DataKey nkey, ReadOnlySpan<S> rowValues, ReadOnlySpan<int> rowIndices, int rowSize)
        where S : struct, INumber<S>
    {
        EnsurePSVec(1);
        SVectorBase<R> newSvec = Create(out nkey, rowSize);
        if (rowSize > 0)
            newSvec.AssignArray(rowValues, rowIndices, rowSize);
    }

    /// <summary>Adds all <paramref name="n"/> vectors of <paramref name="svec"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(ReadOnlySpan<SVectorBase<R>> svec, int n)
    {
        Debug.Assert(n >= 0);
        int len = 0;
        for (int i = 0; i < n; ++i)
            len += svec[i].Size;

        EnsurePSVec(n);
        EnsureMem(len);

        for (int i = 0; i < n; ++i)
            Create(svec[i].Size).Assign(svec[i]);
    }

    /// <summary>Adds all vectors of <paramref name="pset"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add<S>(SVSetBase<S> pset) where S : struct, INumber<S>
    {
        int n = pset.Num;
        int len = 0;
        for (int i = 0; i < n; ++i)
            len += pset[i].Size;

        EnsurePSVec(n);
        EnsureMem(len);

        for (int i = 0; i < n; ++i)
            Create(pset[i].Size).Assign(pset[i]);
    }

    /// <summary>Adds all vectors of <paramref name="pset"/> and returns their keys.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add<S>(Span<DataKey> nkey, SVSetBase<S> pset) where S : struct, INumber<S>
    {
        Add(pset);
        int i = Num;
        int n = pset.Num;
        while (n > 0)
            nkey[--n] = Key(--i);
    }

    /// <summary>Creates new SVectorBase in set, ready to fit at least <paramref name="idxmax"/> nonzeros.</summary>
    public SVectorBase<R> Create(int idxmax = 0)
    {
        if (idxmax < 0)
            idxmax = 0;

        if (MemSize == 0 && idxmax <= 0)
            idxmax = 1;

        EnsureMem(idxmax);

        bool moved = ArrayReSize(MemSize + idxmax);
        Debug.Assert(!moved);
        if (moved)
            RepointAll();

        EnsurePSVec(1);
        ref DLPSV? slot = ref _set.Create(out DataKey key);
        slot ??= new DLPSV(this, key.Idx);
        DLPSV ps = slot;
        ps._slot = key.Idx;
        ListAppend(ps);
        ps.SetMem(idxmax, _data, _thesize - idxmax);

        return ps;
    }

    /// <summary>Creates new SVectorBase in set and returns its key.</summary>
    public SVectorBase<R> Create(out DataKey nkey, int idxmax = -1)
    {
        SVectorBase<R> ps = Create(idxmax);
        nkey = Key(Num - 1);
        return ps;
    }

    /// <summary>Extends <paramref name="svec"/> to fit <paramref name="newmax"/> nonzeros.</summary>
    public void Xtend(SVectorBase<R> svec, int newmax)
    {
        if (svec.Max < newmax)
        {
            Debug.Assert(Has(svec));
            DLPSV ps = (DLPSV)svec;
            int sz = ps.Size;

            if (ps == _last)
            {
                // because we want to extend the last vector we must not shrink its max memory usage
                EnsureMem(newmax - ps.Max, false);
                bool moved = ArrayInsert(MemSize, newmax - ps.Max);
                Debug.Assert(!moved);
                if (moved)
                    RepointAll();

                UpdateUnusedMemEstimation(sz - ps.Max);

                ps.SetMem(newmax, ps._mem, ps._off);
                ps.SetSize(sz);
            }
            else
            {
                EnsureMem(newmax);
                var newps = new SVectorBase<R>(0, null);

                if (_thesize > 0)
                    newps.SetMem(newmax, _data, _thesize);
                else
                    newps.SetMem(newmax, _data, 0);

                bool moved = ArrayInsert(MemSize, newmax);
                Debug.Assert(!moved);
                if (moved)
                    RepointAll();

                newps.Assign(svec);

                if (ps != _first)
                {
                    SVectorBase<R> prev = ps._prev!;
                    int prevsz = prev.Size;
                    prev.SetMem(prev.Max + ps.Max, prev._mem, prev._off);
                    prev.SetSize(prevsz);
                }

                UpdateUnusedMemEstimation(ps.Size);

                ListRemove(ps);
                ListAppend(ps);

                ps.SetMem(newmax, newps._mem, newps._off);
                ps.SetSize(sz);
            }
        }
    }

    /// <summary>Adds nonzero (<paramref name="idx"/>, <paramref name="val"/>) to <paramref name="svec"/> of this set.</summary>
    public void Add2(SVectorBase<R> svec, int idx, R val)
    {
        Xtend(svec, svec.Size + 1);
        svec.Add(idx, val);
    }

    /// <summary>Adds <paramref name="n"/> nonzeros to <paramref name="svec"/> of this set.</summary>
    public void Add2(SVectorBase<R> svec, int n, ReadOnlySpan<int> idx, ReadOnlySpan<R> val)
    {
        Xtend(svec, svec.Size + n);
        svec.Add(n, idx, val);
    }

    /// <summary>Adds <paramref name="n"/> nonzeros of another number type to <paramref name="svec"/> of this set.</summary>
    public void Add2<S>(SVectorBase<R> svec, int n, ReadOnlySpan<int> idx, ReadOnlySpan<S> val) where S : struct, INumber<S>
    {
        Xtend(svec, svec.Size + n);
        svec.Add(n, idx, val);
    }

    // ------------------------------------------------------------------------------------------
    // Shrinking
    // ------------------------------------------------------------------------------------------

    /// <summary>Removes the vector with key <paramref name="removekey"/>.</summary>
    public void Remove(DataKey removekey)
    {
        DeleteVec(_set[removekey]!);
        _set.Remove(removekey);
    }

    /// <summary>Removes the vector with number <paramref name="removenum"/>.</summary>
    public void Remove(int removenum) => Remove(Key(removenum));

    /// <summary>Removes <paramref name="svec"/>.</summary>
    public void Remove(SVectorBase<R> svec) => Remove(Key(svec));

    /// <summary>Removes all vectors with perm[i] &lt; 0; on return perm[i] is the new number of vector i.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(Span<int> perm)
    {
        int j = Num;

        // backwards loop for performance reasons
        for (int i = j - 1; i >= 0; --i)
        {
            if (perm[i] < 0)
                DeleteVec(_set[i]!);
        }

        _set.Remove(perm);
    }

    /// <summary>Removes <paramref name="n"/> vectors given by keys.</summary>
    public void Remove(ReadOnlySpan<DataKey> keys, int n) => Remove(keys, n, new int[Num]);

    /// <summary>Removes <paramref name="n"/> vectors given by numbers.</summary>
    public void Remove(ReadOnlySpan<int> nums, int n) => Remove(nums, n, new int[Num]);

    /// <summary>Removes <paramref name="n"/> vectors given by keys and returns the permutation.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(ReadOnlySpan<DataKey> keys, int n, Span<int> perm)
    {
        for (int i = Num - 1; i >= 0; --i)
            perm[i] = i;

        for (int k = 0; k < n; k++)
            perm[Number(keys[k])] = -1;

        Remove(perm);
    }

    /// <summary>Removes <paramref name="n"/> vectors given by numbers and returns the permutation.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Remove(ReadOnlySpan<int> nums, int n, Span<int> perm)
    {
        for (int i = Num - 1; i >= 0; --i)
            perm[i] = i;

        for (int k = 0; k < n; k++)
            perm[nums[k]] = -1;

        Remove(perm);
    }

    /// <summary>Removes all SVectorBases from the set.</summary>
    public void Clear(int minNewSize = -1)
    {
        _thesize = 0;

        if (minNewSize <= 0)
        {
            if (_data.Length > 10000)
                ArrayReMax(10000);
        }
        else
        {
            if (_data.Length > minNewSize + 10000)
                ArrayReMax(minNewSize);
        }

        _set.Clear();
        _first = _last = null;
        _unusedMem = 0;
        _numUnusedMemUpdates = 0;
    }

    // ------------------------------------------------------------------------------------------
    // Access
    // ------------------------------------------------------------------------------------------

    /// <summary>Gets SVectorBase by number.</summary>
    public SVectorBase<R> this[int n]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _set[n]!;
    }

    /// <summary>Gets SVectorBase by DataKey.</summary>
    public SVectorBase<R> this[DataKey k]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _set[k]!;
    }

    /// <summary>Current number of SVectorBases.</summary>
    public int Num
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _set.Num;
    }

    /// <summary>Current maximum number of SVectorBases.</summary>
    public int Max => _set.Max;

    /// <summary>Gets DataKey of vector number.</summary>
    public DataKey Key(int n) => _set.Key(n);

    /// <summary>Gets DataKey of vector.</summary>
    public DataKey Key(SVectorBase<R> svec) => _set.KeyOfSlot(((DLPSV)svec)._slot);

    /// <summary>Gets vector number of DataKey.</summary>
    public int Number(DataKey k) => _set.Number(k);

    /// <summary>Gets vector number of vector.</summary>
    public int Number(SVectorBase<R> svec) => _set.NumberOfSlot(((DLPSV)svec)._slot);

    /// <summary>True iff set contains vector for DataKey <paramref name="k"/>.</summary>
    public bool Has(DataKey k) => _set.Has(k);

    /// <summary>True iff set contains vector for vector number <paramref name="n"/>.</summary>
    public bool Has(int n) => _set.Has(n);

    /// <summary>Is an SVectorBase in the set?</summary>
    public bool Has(SVectorBase<R> svec)
        => svec is DLPSV d && ReferenceEquals(d._owner, this) && _set.HasSlot(d._slot) && ReferenceEquals(_set.Slot(d._slot), d);

    // ------------------------------------------------------------------------------------------
    // Memory Management
    // ------------------------------------------------------------------------------------------

    /// <summary>Used nonzero memory.</summary>
    public int MemSize => _thesize;

    /// <summary>Length of nonzero memory.</summary>
    public int MemMax => _data.Length;

    /// <summary>Reset length of nonzero memory.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void MemRemax(int newmax)
    {
        bool moved = ArrayReMax(newmax);

        if (moved)
        {
            int used = 0;
            for (DLPSV? ps = _first; ps != null; ps = ListNext(ps))
            {
                int sz = ps.Size;
                int lMax = ps.Max;
                Debug.Assert(lMax >= sz);
                ps.SetMem(lMax, _data, ps._off);
                ps.SetSize(sz);
                used += sz;
            }

            _unusedMem = MemSize - used;
            _numUnusedMemUpdates = 0;
        }
    }

    /// <summary>Garbage collection in nonzero memory: packs all vectors tightly (size == max afterwards).</summary>
    public void MemPack()
    {
        int used = 0;
        for (DLPSV? ps = _first; ps != null; ps = ListNext(ps))
        {
            int sz = ps.Size;

            if (ps._off != used)
            {
                // regions may overlap: copy forward (target precedes source)
                for (int j = 0; j < sz; ++j)
                    _data[used + j] = ps._mem[ps._off + j];

                ps.SetMem(sz, _data, used);
                ps.SetSize(sz);
            }
            else
                ps.SetMax(sz);

            used += sz;
        }

        bool moved = ArrayReSize(used);
        Debug.Assert(!moved);

        _unusedMem = 0;
        _numUnusedMemUpdates = 0;
    }

    // ------------------------------------------------------------------------------------------
    // Miscellaneous
    // ------------------------------------------------------------------------------------------

    /// <summary>Resets maximum number of SVectorBases.</summary>
    public void ReMax(int newmax = 0) => _set.ReMax(newmax);

    /// <summary>Consistency check.</summary>
    public virtual bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        for (DLPSV? ps = _first; ps != null;)
        {
            DLPSV? next = ListNext(ps);
            if (!ps.IsConsistent())
                return Spx.MsgInconsistent("SVSetBase");
            if (ps._off > _thesize - 1 && _thesize > 0)
                return Spx.MsgInconsistent("SVSetBase");
            if (next != null && ps._off + ps.Max != next._off)
                return Spx.MsgInconsistent("SVSetBase");
            ps = next;
        }
        return _set.IsConsistent();
#else
        return true;
#endif
    }

    /// <summary>Assignment operator (deep copy).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public SVSetBase<R> Assign(SVSetBase<R> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            Clear(rhs.MemSize);

            if (rhs.MemSize > 0)
            {
                // ClassArray::operator=
                ArrayReSize(rhs._thesize);
                Array.Copy(rhs._data, _data, rhs._thesize);

                // ClassSet::operator=: copy slots (creating own vector objects)
                CopySetFrom(rhs);

                for (DLPSV? ps = rhs._first; ps != null; ps = rhs.ListNext(ps))
                {
                    DLPSV newps = (DLPSV)this[rhs.Number(ps)];
                    ListAppend(newps);
                    newps.SetMem(ps.Max, _data, ps._off);
                    newps.SetSize(ps.Size);
                }
            }
        }

        return this;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void CopySetFrom(SVSetBase<R> rhs)
    {
        // structure (keys, numbering, free list) is copied exactly; vector objects are per set
        var tmp = new DataSet<DLPSV?>(rhs._set);
        _set.Assign(tmp);
        for (int i = 0; i < _set.Size; i++)
        {
            ref DLPSV? slot = ref _set.Slot(i);
            DLPSV? old = slot;
            slot = new DLPSV(this, i);
            if (old != null)
            {
                slot._prev = null;
                slot._next = null;
            }
        }
    }

    /// <summary>Assignment operator from another number type.</summary>
    public SVSetBase<R> Assign<S>(SVSetBase<S> rhs) where S : struct, INumber<S>
    {
        if (typeof(S) == typeof(R))
            return Assign(Unsafe.As<SVSetBase<R>>(rhs));

        Clear(rhs.MemSize);
        if (rhs.MemSize > 0)
            Add(rhs);
        return this;
    }
}
