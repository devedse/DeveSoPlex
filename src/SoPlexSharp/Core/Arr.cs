// Unchecked array access for the innermost numerical loops (C++ pointer access). Bounds are asserted in Debug builds.
using System.Diagnostics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace SoPlexSharp;

internal static class Arr
{
    /// <summary>reference to element <paramref name="i"/> of <paramref name="a"/> without bounds check</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ref T At<T>(T[] a, int i)
    {
        Debug.Assert((uint)i < (uint)a.Length);
        return ref Unsafe.Add(ref MemoryMarshal.GetArrayDataReference(a), (nint)(uint)i);
    }
}
