// Port of dataarray.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Safe arrays of data objects: a growable array with explicit size (C++ DataArray).</summary>
public sealed class DataArray<T>
{
    private int _size;
    private T[] _data;
    /// <summary>memory extension factor.</summary>
    private readonly double _memFactor;

    public DataArray(int pSize = 0, int pMax = 0, double pFac = 1.2)
    {
        _memFactor = pFac;
        _size = pSize < 0 ? 0 : pSize;
        int max = pMax > _size ? pMax : (_size == 0 ? 1 : _size);
        _data = new T[max];
    }

    /// <summary>copy constructor</summary>
    public DataArray(DataArray<T> old)
    {
        _size = old._size;
        _memFactor = old._memFactor;
        _data = (T[])old._data.Clone();
    }

    /// <summary>reference <paramref name="n"/>'th element.</summary>
    public ref T this[int n]
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            Debug.Assert(n >= 0 && n < _data.Length);
            return ref _data[n];
        }
    }

    /// <summary>reference last element.</summary>
    public ref T Last() => ref _data[_size - 1];

    /// <summary>get the underlying array (C++ get_ptr()).</summary>
    public T[] Data
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _data;
    }

    /// <summary>the used part as span.</summary>
    public Span<T> AsSpan() => _data.AsSpan(0, _size);

    /// <summary>append element <paramref name="t"/>.</summary>
    public void Append(T t) => Insert(_size, 1, t);

    /// <summary>append <paramref name="n"/> elements with value <paramref name="t"/>.</summary>
    public void Append(int n, T t) => Insert(_size, n, t);

    /// <summary>append <paramref name="n"/> elements from <paramref name="t"/>.</summary>
    public void Append(int n, ReadOnlySpan<T> t) => Insert(_size, n, t);

    /// <summary>append all elements from <paramref name="t"/>.</summary>
    public void Append(DataArray<T> t) => Insert(_size, t);

    /// <summary>insert <paramref name="n"/> uninitialized elements before <paramref name="i"/>.</summary>
    public void Insert(int i, int n)
    {
        Debug.Assert(n >= 0 && i >= 0 && i <= _size);
        int j = _size;
        ReSize(_size + n);
        if (j > i)
            Array.Copy(_data, i, _data, i + n, j - i);
    }

    /// <summary>insert <paramref name="n"/> elements with value <paramref name="t"/> before <paramref name="i"/>.</summary>
    public void Insert(int i, int n, T t)
    {
        if (n > 0)
        {
            Insert(i, n);
            for (int j = 0; j < n; j++)
                _data[i + j] = t;
        }
    }

    /// <summary>insert <paramref name="n"/> elements from <paramref name="t"/> before <paramref name="i"/>.</summary>
    public void Insert(int i, int n, ReadOnlySpan<T> t)
    {
        if (n > 0)
        {
            Insert(i, n);
            t[..n].CopyTo(_data.AsSpan(i));
        }
    }

    /// <summary>insert all elements from <paramref name="t"/> before <paramref name="i"/>.</summary>
    public void Insert(int i, DataArray<T> t)
    {
        if (t.Size > 0)
        {
            int n = t.Size;
            Insert(i, n);
            Array.Copy(t._data, 0, _data, i, n);
        }
    }

    /// <summary>remove <paramref name="m"/> elements starting at <paramref name="n"/>.</summary>
    public void Remove(int n = 0, int m = 1)
    {
        Debug.Assert(n < Size && n >= 0);
        if (n + m < Size)
            Array.Copy(_data, n + m, _data, n, Size - (n + m));
        else
            m = Size - n;
        _size -= m;
    }

    /// <summary>remove <paramref name="m"/> last elements.</summary>
    public void RemoveLast(int m = 1)
    {
        Debug.Assert(m <= Size && m >= 0);
        _size -= m;
    }

    /// <summary>remove all elements.</summary>
    public void Clear() => _size = 0;

    /// <summary>return nr. of elements.</summary>
    public int Size
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _size;
    }

    /// <summary>reset size to <paramref name="newsize"/>.</summary>
    public void ReSize(int newsize)
    {
        if (newsize > _data.Length)
            ReMax((int)(_memFactor * newsize), newsize);
        else if (newsize < 0)
            _size = 0;
        else
            _size = newsize;
    }

    /// <summary>return maximum number of elements.</summary>
    public int Max => _data.Length;

    /// <summary>reset maximum number of elements.</summary>
    public void ReMax(int newMax = 1, int newSize = -1)
    {
        if (newSize >= 0)
            _size = newSize;
        if (newMax < newSize)
            newMax = newSize;
        if (newMax < 1)
            newMax = 1;
        if (newMax == _data.Length)
            return;

        if (_size <= 0)
            _data = new T[newMax];
        else
            Array.Resize(ref _data, newMax);
    }

    /// <summary>assignment operator</summary>
    public DataArray<T> Assign(DataArray<T> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            ReSize(rhs.Size);
            Array.Copy(rhs._data, _data, Size);
        }
        return this;
    }

    public bool IsConsistent() => true;
}
