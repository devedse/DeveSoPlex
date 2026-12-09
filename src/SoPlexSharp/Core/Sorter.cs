// Port of sorter.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Comparator for <see cref="Sorter"/>: returns &lt;0 if t1 is to appear before t2, 0 if any order, &gt;0 otherwise.
/// </summary>
public interface ISpxComparator<T>
{
    int Compare(T t1, T t2);
}

/// <summary>Generic QuickSort/ShellSort implementation of SoPlex (bit-identical element order).</summary>
public static class Sorter
{
    private const int ShellSortMax = 25;
    private static readonly int[] Incs = [1, 5, 19]; // sequence of increments

    /// <summary>shell-sort an array of data elements in [start, end] (inclusive end!).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static void ShellSort<T, TCmp>(Span<T> keys, int end, TCmp compare, int start = 0)
        where TCmp : ISpxComparator<T>
    {
        Debug.Assert(start >= 0);
        Debug.Assert(end >= start);

        for (int k = 2; k >= 0; --k)
        {
            int h = Incs[k];
            for (int i = start + h; i <= end; ++i)
            {
                if (compare.Compare(keys[i], keys[i - h]) < 0)
                {
                    T tmp = keys[i];
                    int j = i - h;
                    do
                    {
                        keys[j + h] = keys[j];
                        j -= h;
                    }
                    while (j >= start && compare.Compare(tmp, keys[j]) < 0);
                    keys[j + h] = tmp;
                }
            }
        }
    }

    /// <summary>Generic QuickSort implementation: sorts keys[start..end-1].</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static void QuickSort<T, TCmp>(Span<T> keys, int end, TCmp compare, int start = 0, bool type = true)
        where TCmp : ISpxComparator<T>
    {
        Debug.Assert(start >= 0);
        Debug.Assert(end >= start);

        // nothing to sort for at most one element
        if (end - start <= 1)
            return;

        // reduce end position to last element index
        --end;

        // use quick-sort for long lists
        while (end - start >= ShellSortMax)
        {
            int mid = start + (end - start) / 2;
            T pivotkey = keys[mid];
            int lo = start;
            int hi = end;

            for (;;)
            {
                if (type)
                {
                    while (compare.Compare(keys[lo], pivotkey) < 0)
                        ++lo;
                    while (hi > start && compare.Compare(keys[hi], pivotkey) >= 0)
                        --hi;
                }
                else
                {
                    while (lo < end && compare.Compare(pivotkey, keys[lo]) >= 0)
                        ++lo;
                    while (compare.Compare(pivotkey, keys[hi]) < 0)
                        --hi;
                }

                if (lo >= hi)
                    break;

                (keys[lo], keys[hi]) = (keys[hi], keys[lo]);
                ++lo;
                --hi;
            }

            Debug.Assert((hi == lo - 1) || (type && hi == start) || (!type && lo == end));

            // skip entries which are equal to the pivot element (three partitions, <, =, > than pivot)
            if (type)
            {
                while (lo < end && compare.Compare(pivotkey, keys[lo]) >= 0)
                    ++lo;

                // make sure that we have at least one element in the smaller partition
                if (lo == start)
                {
                    Debug.Assert(compare.Compare(keys[mid], pivotkey) == 0);
                    (keys[lo], keys[mid]) = (keys[mid], keys[lo]);
                    ++lo;
                }
            }
            else
            {
                while (hi > start && compare.Compare(keys[hi], pivotkey) >= 0)
                    --hi;

                if (hi == end)
                {
                    Debug.Assert(compare.Compare(keys[mid], pivotkey) == 0);
                    (keys[hi], keys[mid]) = (keys[mid], keys[hi]);
                    --hi;
                }
            }

            // sort the smaller partition by a recursive call, sort the larger part without recursion
            if (hi - start <= end - lo)
            {
                if (start < hi)
                    QuickSort(keys, hi + 1, compare, start, !type);
                start = lo;
            }
            else
            {
                if (lo < end)
                    QuickSort(keys, end + 1, compare, lo, !type);
                end = hi;
            }

            type = !type;
        }

        // use shell sort on the remaining small list
        if (end - start >= 1)
            ShellSort(keys, end, compare, start);
    }

    /// <summary>
    /// Generic implementation of Partial QuickSort: sorts the smallest <paramref name="size"/> elements of
    /// keys[start..end-1] to the front; returns the number of sorted elements.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static int QuickSortPart<T, TCmp>(Span<T> keys, TCmp compare, int start, int end, int size,
        int start2 = 0, int end2 = 0, bool type = true)
        where TCmp : ISpxComparator<T>
    {
        Debug.Assert(start >= 0);
        Debug.Assert(end >= start);
        Debug.Assert(start2 <= end);
        Debug.Assert(end2 <= end);

        // nothing to sort for at most one element
        if (end - start <= 1)
            return end;

        // skip sorted prefix
        if (start < start2)
            start = start2;

        // the two smaller/larger sub-ranges are processed by looping instead of recursing
        for (;;)
        {
            // if all remaining elements should be sorted, we simply call standard quicksort
            if (start >= end - size - 1)
            {
                QuickSort(keys, end, compare, start, type);
                return end;
            }

            // reduce end position to last element index
            --end;

            // select pivot element
            int mid = start + (end - start) / 2;
            T pivotkey = keys[mid];
            int lo = start;
            int hi = end;

            for (;;)
            {
                if (type)
                {
                    while (compare.Compare(keys[lo], pivotkey) < 0)
                        ++lo;
                    while (hi > start && compare.Compare(keys[hi], pivotkey) >= 0)
                        --hi;
                }
                else
                {
                    while (lo < end && compare.Compare(pivotkey, keys[lo]) >= 0)
                        ++lo;
                    while (compare.Compare(pivotkey, keys[hi]) < 0)
                        --hi;
                }

                if (lo >= hi)
                    break;

                (keys[lo], keys[hi]) = (keys[hi], keys[lo]);
                ++lo;
                --hi;
            }

            Debug.Assert((hi == lo - 1) || (type && hi == start) || (!type && lo == end));

            // skip entries which are equal to the pivot element (three partitions, <, =, > than pivot)
            if (type)
            {
                while (lo < end && compare.Compare(pivotkey, keys[lo]) >= 0)
                    ++lo;

                if (lo == start)
                {
                    Debug.Assert(compare.Compare(keys[mid], pivotkey) == 0);
                    (keys[lo], keys[mid]) = (keys[mid], keys[lo]);
                    ++lo;
                }
            }
            else
            {
                while (hi > start && compare.Compare(keys[hi], pivotkey) >= 0)
                    --hi;

                if (hi == end)
                {
                    Debug.Assert(compare.Compare(keys[mid], pivotkey) == 0);
                    (keys[hi], keys[mid]) = (keys[mid], keys[hi]);
                    --hi;
                }
            }

            // if we only need to sort less than half of the "<" part, use partial sort again
            if (start <= hi - 2 * size)
            {
                end = hi + 1;
                type = !type;
            }
            // otherwise, and if we do not need to sort the ">" part, use standard quicksort on the "<" part
            else if (start <= lo - size)
            {
                QuickSort(keys, hi + 1, compare, start, !type);
                return lo;
            }
            // otherwise we have to sort the "<" part fully (use standard quicksort) and the ">" part partially
            else
            {
                QuickSort(keys, hi + 1, compare, start, !type);
                size += start - lo;
                ++end;
                start = lo;
                type = !type;
            }

            // nothing to sort for at most one element
            if (end - start <= 1)
                return end;
        }
    }
}
