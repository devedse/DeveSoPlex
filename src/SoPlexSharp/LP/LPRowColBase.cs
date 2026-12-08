// Port of lprowbase.h and lpcolbase.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;

namespace SoPlexSharp;

/// <summary>(In)Equality type of an LP row.</summary>
public enum LPRowType
{
    /// <summary>a &lt;= b</summary>
    LessEqual,
    /// <summary>a = b</summary>
    Equal,
    /// <summary>a &gt;= b</summary>
    GreaterEqual,
    /// <summary>lhs &lt;= a &lt;= rhs</summary>
    Range,
}

/// <summary>(In)equality for LPs: lhs &lt;= a*x &lt;= rhs with an objective coefficient.</summary>
public sealed class LPRowBase<R> where R : struct, INumber<R>
{
    private R _left;
    private R _right;
    private R _object;
    private readonly DSVectorBase<R> _vec;

    /// <summary>Constructs LPRowBase with a vector ready to hold <paramref name="defDim"/> nonzeros.</summary>
    public LPRowBase(int defDim = 0)
    {
        _left = R.Zero;
        _right = Num<R>.Infinity;
        _object = R.Zero;
        _vec = new DSVectorBase<R>(defDim);
    }

    /// <summary>Copy constructor.</summary>
    public LPRowBase(LPRowBase<R> row)
    {
        _left = row._left;
        _right = row._right;
        _object = row._object;
        _vec = new DSVectorBase<R>(row._vec);
    }

    /// <summary>Constructs LPRowBase with the given left-hand side, right-hand side and rowVector.</summary>
    public LPRowBase(R pLhs, SVectorBase<R> pRowVector, R pRhs, R pObj = default)
    {
        _left = pLhs;
        _right = pRhs;
        _object = pObj;
        _vec = new DSVectorBase<R>(pRowVector);
    }

    /// <summary>Constructs LPRowBase from passed rowVector, type and value.</summary>
    public LPRowBase(SVectorBase<R> pRowVector, LPRowType pType, R pValue, R pObj = default)
    {
        _object = pObj;
        _vec = new DSVectorBase<R>(pRowVector);
        switch (pType)
        {
            case LPRowType.LessEqual:
                _left = Num<R>.MinusInfinity;
                _right = pValue;
                break;
            case LPRowType.Equal:
                _left = pValue;
                _right = pValue;
                break;
            case LPRowType.GreaterEqual:
                _left = pValue;
                _right = Num<R>.Infinity;
                break;
            default:
                throw new SPxInternalCodeException("XLPROW03 This should never happen.");
        }
    }

    /// <summary>Converting copy.</summary>
    public static LPRowBase<R> From<S>(LPRowBase<S> row) where S : struct, INumber<S>
        => new(R.CreateTruncating(row.Lhs), DSVectorBase<R>.From(row.RowVector), R.CreateTruncating(row.Rhs), R.CreateTruncating(row.Obj));

    /// <summary>Gets type of row.</summary>
    public LPRowType Type
    {
        get
        {
            if (Rhs >= Num<R>.Infinity)
                return LPRowType.GreaterEqual;
            if (Lhs <= Num<R>.MinusInfinity)
                return LPRowType.LessEqual;
            if (Lhs == Rhs)
                return LPRowType.Equal;
            return LPRowType.Range;
        }
    }

    /// <summary>Sets type of (in)equality.</summary>
    public void SetType(LPRowType pType)
    {
        switch (pType)
        {
            case LPRowType.LessEqual:
                _left = Num<R>.MinusInfinity;
                break;
            case LPRowType.Equal:
                if (Lhs > Num<R>.MinusInfinity)
                    _right = Lhs;
                else
                    _left = Rhs;
                break;
            case LPRowType.GreaterEqual:
                _right = Num<R>.Infinity;
                break;
            case LPRowType.Range:
                SPxOut.Error("ELPROW01 RANGE not supported in LPRow::setType()\n");
                throw new SPxInternalCodeException("XLPROW01 This should never happen.");
            default:
                throw new SPxInternalCodeException("XLPROW02 This should never happen.");
        }
    }

    /// <summary>Right hand side value of (in)equality (for non-range rows).</summary>
    public R Value => Rhs < Num<R>.Infinity ? Rhs : Lhs;

    /// <summary>Left-hand side value.</summary>
    public R Lhs
    {
        get => _left;
        set => _left = value;
    }

    /// <summary>Right-hand side value.</summary>
    public R Rhs
    {
        get => _right;
        set => _right = value;
    }

    /// <summary>Objective coefficient value.</summary>
    public R Obj
    {
        get => _object;
        set => _object = value;
    }

    /// <summary>Constraint row vector.</summary>
    public SVectorBase<R> RowVector => _vec;

    /// <summary>access constraint row vector (writable).</summary>
    public DSVectorBase<R> RowVectorW => _vec;

    /// <summary>assign a row vector</summary>
    public void SetRowVector(SVectorBase<R> pVec) => _vec.Assign(pVec);

    public LPRowBase<R> Assign(LPRowBase<R> row)
    {
        if (!ReferenceEquals(this, row))
        {
            _left = row._left;
            _right = row._right;
            _object = row._object;
            _vec.Assign(row._vec);
        }
        return this;
    }

    public bool IsConsistent() => _vec.IsConsistent();
}

/// <summary>LP column: objective, bounds and column vector.</summary>
public sealed class LPColBase<R> where R : struct, INumber<R>
{
    private R _up;
    private R _low;
    private R _object;
    private readonly DSVectorBase<R> _vec;

    /// <summary>Default constructor: column with 0 objective, bounds [0, inf] and room for <paramref name="defDim"/> nonzeros.</summary>
    public LPColBase(int defDim = 0)
    {
        _up = Num<R>.Infinity;
        _low = R.Zero;
        _object = R.Zero;
        _vec = new DSVectorBase<R>(defDim);
    }

    /// <summary>Initializing constructor.</summary>
    public LPColBase(R pObj, SVectorBase<R> pVector, R pUpper, R pLower)
    {
        _up = pUpper;
        _low = pLower;
        _object = pObj;
        _vec = new DSVectorBase<R>(pVector);
    }

    /// <summary>Copy constructor.</summary>
    public LPColBase(LPColBase<R> old)
    {
        _up = old._up;
        _low = old._low;
        _object = old._object;
        _vec = new DSVectorBase<R>(old._vec);
    }

    /// <summary>Converting copy.</summary>
    public static LPColBase<R> From<S>(LPColBase<S> old) where S : struct, INumber<S>
        => new(R.CreateTruncating(old.Obj), DSVectorBase<R>.From(old.ColVector), R.CreateTruncating(old.Upper), R.CreateTruncating(old.Lower));

    /// <summary>Objective value.</summary>
    public R Obj
    {
        get => _object;
        set => _object = value;
    }

    /// <summary>Upper bound.</summary>
    public R Upper
    {
        get => _up;
        set => _up = value;
    }

    /// <summary>Lower bound.</summary>
    public R Lower
    {
        get => _low;
        set => _low = value;
    }

    /// <summary>Constraint column vector.</summary>
    public SVectorBase<R> ColVector => _vec;

    /// <summary>access constraint column vector (writable).</summary>
    public DSVectorBase<R> ColVectorW => _vec;

    /// <summary>Sets constraint column vector.</summary>
    public void SetColVector(SVectorBase<R> pVec) => _vec.Assign(pVec);

    public LPColBase<R> Assign(LPColBase<R> old)
    {
        if (!ReferenceEquals(this, old))
        {
            _up = old._up;
            _low = old._low;
            _object = old._object;
            _vec.Assign(old._vec);
        }
        return this;
    }

    public bool IsConsistent() => _vec.IsConsistent();
}
