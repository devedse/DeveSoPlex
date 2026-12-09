// Port of nameset.h/.cpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Text;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Set of strings (symbol table). Names are accessed via numbers 0..Num-1 and via <see cref="DataKey"/>s; the
/// numbering is kept synchronous with LP row/column sets (same <see cref="DataSet{T}"/> algorithm).
/// </summary>
public sealed class NameSet
{
    private const double HashtableFillFactor = 0.7;

    private DataSet<string> _set;
    private readonly Dictionary<string, DataKey> _hashtab;

    /// <summary>memory extension factor for entries</summary>
    public double Factor { get; set; }

    /// <summary>memory extension factor for names (kept for API compatibility)</summary>
    public double MemFactor { get; set; }

    public NameSet(int max = 10000, int mmax = 0, double fac = 2, double memFac = 2)
    {
        _set = new DataSet<string>(max);
        _hashtab = new Dictionary<string, DataKey>(StringComparer.Ordinal);
        Factor = fac;
        MemFactor = memFac;
    }

    public NameSet(NameSet old)
    {
        _set = new DataSet<string>(old._set);
        _hashtab = new Dictionary<string, DataKey>(old._hashtab, StringComparer.Ordinal);
        Factor = old.Factor;
        MemFactor = old.MemFactor;
    }

    /// <summary>returns <paramref name="pnum"/>'th name.</summary>
    public string this[int pnum] => _set[pnum];

    /// <summary>returns name for DataKey <paramref name="pkey"/>.</summary>
    public string this[DataKey pkey] => _set[pkey];

    /// <summary>returns nr. of names in NameSet.</summary>
    public int Num => _set.Num;

    /// <summary>returns maximum nr. of names that fit into NameSet.</summary>
    public int Max => _set.Max;

    /// <summary>returns maximum DataKey::idx used in NameSet.</summary>
    public int Size => _set.Size;

    /// <summary>returns DataKey of the <paramref name="pnum"/>'th name.</summary>
    public DataKey Key(int pnum) => _set.Key(pnum);

    /// <summary>returns DataKey of name <paramref name="str"/> (invalid key if not present).</summary>
    public DataKey Key(string str) => _hashtab.TryGetValue(str, out DataKey k) ? k : new DataKey();

    /// <summary>returns number of name with DataKey <paramref name="pkey"/>.</summary>
    public int Number(DataKey pkey) => _set.Number(pkey);

    /// <summary>returns number of name <paramref name="str"/> (-1 if not present).</summary>
    public int Number(string str) => _hashtab.TryGetValue(str, out DataKey k) ? Number(k) : -1;

    /// <summary>does NameSet have name with number <paramref name="pnum"/>?</summary>
    public bool Has(int pnum) => _set.Has(pnum);

    /// <summary>does NameSet have name <paramref name="str"/>?</summary>
    public bool Has(string str) => _hashtab.ContainsKey(str);

    /// <summary>does NameSet have name with DataKey <paramref name="pkey"/>?</summary>
    public bool Has(DataKey pkey) => _set.Has(pkey);

    /// <summary>adds name <paramref name="str"/>.</summary>
    public void Add(string str) => Add(out _, str);

    /// <summary>adds name <paramref name="str"/> and returns its DataKey (unchanged/invalid if already present).</summary>
    public void Add(out DataKey pKey, string str)
    {
        pKey = new DataKey();
        str = Truncate(str);

        if (!_hashtab.ContainsKey(str))
        {
            if (Size + 1 > Max * HashtableFillFactor)
            {
                Debug.Assert(Factor >= 1);
                ReMax((int)(Factor * Max + 8));
            }

            _set.Create(out pKey) = str;
            _hashtab.Add(str, pKey);
        }
    }

    /// <summary>adds all names of <paramref name="pSet"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(NameSet pSet)
    {
        for (int i = 0; i < pSet.Num; ++i)
        {
            if (!_hashtab.ContainsKey(pSet[i]))
                Add(pSet[i]);
        }
    }

    /// <summary>adds all names of <paramref name="pSet"/> and returns their keys.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void Add(Span<DataKey> pKey, NameSet pSet)
    {
        for (int i = 0; i < pSet.Num; ++i)
        {
            if (!_hashtab.ContainsKey(pSet[i]))
                Add(out pKey[i], pSet[i]);
        }
    }

    /// <summary>removes name with DataKey <paramref name="pKey"/>.</summary>
    public void Remove(DataKey pKey)
    {
        Debug.Assert(Has(pKey));
        _hashtab.Remove(_set[pKey]);
        _set.Remove(pKey);
    }

    /// <summary>removes <paramref name="pnum"/>'th name.</summary>
    public void Remove(int pnum) => Remove(Key(pnum));

    /// <summary>removes name <paramref name="str"/>.</summary>
    public void Remove(string str)
    {
        if (_hashtab.TryGetValue(str, out DataKey hkey))
        {
            _hashtab.Remove(str);
            _set.Remove(hkey);
        }
    }

    /// <summary>removes <paramref name="n"/> names with DataKeys <paramref name="keys"/>.</summary>
    public void Remove(ReadOnlySpan<DataKey> keys, int n)
    {
        for (int i = 0; i < n; ++i)
            Remove(keys[i]);
    }

    /// <summary>removes <paramref name="n"/> names with numbers <paramref name="nums"/>.</summary>
    public void Remove(ReadOnlySpan<int> nums, int n)
    {
        for (int i = 0; i < n; ++i)
            Remove(nums[i]);
    }

    /// <summary>remove all entries where <paramref name="dstat"/> is less than zero.</summary>
    public void Remove(Span<int> dstat)
    {
        for (int i = 0; i < _set.Num; i++)
        {
            if (dstat[i] < 0)
                _hashtab.Remove(_set[i]);
        }

        _set.Remove(dstat);
    }

    /// <summary>removes all names from NameSet.</summary>
    public void Clear()
    {
        _set.Clear();
        _hashtab.Clear();
    }

    /// <summary>resets max() to <paramref name="newmax"/>.</summary>
    public void ReMax(int newmax = 0) => _set.ReMax(newmax);

    /// <summary>garbage collection (no-op in C#, strings are managed).</summary>
    public void MemPack() { }

    /// <summary>assignment operator</summary>
    public NameSet Assign(NameSet rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            _set = new DataSet<string>(rhs._set);
            _hashtab.Clear();
            foreach (var kv in rhs._hashtab)
                _hashtab.Add(kv.Key, kv.Value);
            Factor = rhs.Factor;
            MemFactor = rhs.MemFactor;
        }
        return this;
    }

    /// <summary>consistency check</summary>
    public bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        for (int i = 0; i < Num; i++)
        {
            string t = this[i];
            if (!Has(t))
                return Spx.MsgInconsistent("NameSet");
            if (t != this[Key(t)])
                return Spx.MsgInconsistent("NameSet");
        }
        return _set.IsConsistent();
#else
        return true;
#endif
    }

    /// <summary>names are copied with snprintf(..., SPX_MAXSTRLEN, ...) in C++, i.e. truncated to 1023 chars.</summary>
    private static string Truncate(string s) => s.Length >= Spx.MaxStrLen ? s[..(Spx.MaxStrLen - 1)] : s;

    public override string ToString()
    {
        var sb = new StringBuilder();
        for (int i = 0; i < Num; i++)
            sb.Append(i).Append(' ').Append(Key(i).Info).Append('.').Append(Key(i).Idx).Append("= ").Append(this[i]).Append('\n');
        return sb.ToString();
    }
}
