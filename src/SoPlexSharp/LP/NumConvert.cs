// Conversions between number types (C++ converting constructors such as VectorRational(VectorBase<Real>)).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Helpers that convert vectors and LP rows/columns between number types (e.g. double and Rational).</summary>
public static class NumConvert
{
    /// <summary>new dense vector of type <typeparamref name="T"/> with the values of <paramref name="v"/>.</summary>
    public static VectorBase<T> Vector<T, S>(VectorBase<S> v)
        where T : struct, INumber<T> where S : struct, INumber<S>
    {
        var r = new VectorBase<T>(v.Dim);
        r.Assign(v);
        return r;
    }

    /// <summary>new sparse vector of type <typeparamref name="T"/> with the nonzeros of <paramref name="v"/>.</summary>
    public static DSVectorBase<T> SVector<T, S>(SVectorBase<S> v)
        where T : struct, INumber<T> where S : struct, INumber<S>
    {
        var r = new DSVectorBase<T>(v.Size);
        r.Assign(v);
        return r;
    }

    /// <summary>converts an LP row.</summary>
    public static LPRowBase<T> Row<T, S>(LPRowBase<S> row)
        where T : struct, INumber<T> where S : struct, INumber<S>
        => new(T.CreateTruncating(row.Lhs), SVector<T, S>(row.RowVector), T.CreateTruncating(row.Rhs), T.CreateTruncating(row.Obj));

    /// <summary>converts an LP column.</summary>
    public static LPColBase<T> Col<T, S>(LPColBase<S> col)
        where T : struct, INumber<T> where S : struct, INumber<S>
        => new(T.CreateTruncating(col.Obj), SVector<T, S>(col.ColVector), T.CreateTruncating(col.Upper), T.CreateTruncating(col.Lower));

    /// <summary>converts a set of LP rows.</summary>
    public static LPRowSetBase<T> RowSet<T, S>(LPRowSetBase<S> set)
        where T : struct, INumber<T> where S : struct, INumber<S>
    {
        var r = new LPRowSetBase<T>();
        r.Assign(set);
        return r;
    }

    /// <summary>converts a set of LP columns.</summary>
    public static LPColSetBase<T> ColSet<T, S>(LPColSetBase<S> set)
        where T : struct, INumber<T> where S : struct, INumber<S>
    {
        var r = new LPColSetBase<T>();
        r.Assign(set);
        return r;
    }
}
