// Port of SPxBasisBase::Desc (spxbasis.h, spxdesc.hpp) (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Basis descriptor: the status of all row and column variables. <c>Status(i)</c>/<c>CoStatus(i)</c> refer to the
/// vectors/covectors of the current representation.
/// </summary>
public sealed class BasisDesc
{
    internal readonly DataArray<DescStatus> _rowstat;
    internal readonly DataArray<DescStatus> _colstat;
    /// <summary>true: stat = rowstat, costat = colstat (row representation)</summary>
    internal bool _statIsRow;

    public BasisDesc()
    {
        _rowstat = new DataArray<DescStatus>();
        _colstat = new DataArray<DescStatus>();
        _statIsRow = false;
    }

    /// <summary>Creates a descriptor for the given solver (C++ Desc(const SPxSolverBase&amp;)).</summary>
    public static BasisDesc For<R>(SPxSolverBase<R> b) where R : struct, System.Numerics.INumber<R>
    {
        var d = new BasisDesc();
        d.ReSize(b.NRows, b.NCols);
        d._statIsRow = b.Rep == Representation.Row;
        return d;
    }

    /// <summary>copy constructor</summary>
    public BasisDesc(BasisDesc old)
    {
        _rowstat = new DataArray<DescStatus>(old._rowstat);
        _colstat = new DataArray<DescStatus>(old._colstat);
        _statIsRow = old._statIsRow;
    }

    /// <summary>assignment operator</summary>
    public BasisDesc Assign(BasisDesc rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            _rowstat.Assign(rhs._rowstat);
            _colstat.Assign(rhs._colstat);
            _statIsRow = rhs._statIsRow;
        }
        return this;
    }

    /// <summary>returns number of columns.</summary>
    public int NCols => _colstat.Size;

    /// <summary>returns number of rows.</summary>
    public int NRows => _rowstat.Size;

    /// <summary>returns dimension.</summary>
    public int Dim => _statIsRow ? _rowstat.Size : _colstat.Size;

    /// <summary>returns codimension.</summary>
    public int CoDim => _statIsRow ? _colstat.Size : _rowstat.Size;

    /// <summary>returns status of row <paramref name="i"/>.</summary>
    public ref DescStatus RowStatus(int i) => ref _rowstat[i];

    /// <summary>returns the array of row Status.</summary>
    public DescStatus[] RowStatuses => _rowstat.Data;

    /// <summary>returns status of column <paramref name="i"/>.</summary>
    public ref DescStatus ColStatus(int i) => ref _colstat[i];

    /// <summary>returns the array of column Status.</summary>
    public DescStatus[] ColStatuses => _colstat.Data;

    /// <summary>returns status of variable <paramref name="i"/> (vector of the current representation).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ref DescStatus Status(int i) => ref (_statIsRow ? _rowstat : _colstat)[i];

    /// <summary>returns the array of variable Status.</summary>
    public DescStatus[] Statuses => _statIsRow ? _rowstat.Data : _colstat.Data;

    /// <summary>returns status of covariable <paramref name="i"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ref DescStatus CoStatus(int i) => ref (_statIsRow ? _colstat : _rowstat)[i];

    /// <summary>returns the array of covariable Status.</summary>
    public DescStatus[] CoStatuses => _statIsRow ? _colstat.Data : _rowstat.Data;

    /// <summary>resets dimensions; new entries are D_UNDEFINED.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public void ReSize(int rowDim, int colDim)
    {
        int noldrows = _rowstat.Size;
        int noldcols = _colstat.Size;

        _rowstat.ReSize(rowDim);
        _colstat.ReSize(colDim);

        for (int i = rowDim - 1; i >= noldrows; i--)
            _rowstat[i] = DescStatus.DUndefined;

        for (int i = colDim - 1; i >= noldcols; i--)
            _colstat[i] = DescStatus.DUndefined;
    }

    /// <summary>Prints out status.</summary>
    public void Dump()
    {
        OStream os = OStream.Cout;
        int i;

        // Dump regular part
        os.Write("DBDESC01 Column status:");
        for (i = 0; i < NCols; ++i)
        {
            if (i % 10 == 0)
                os.Endl().Write("DBDESC02 ");
            os.Write('\t').Write((int)ColStatus(i));
        }
        os.Endl();

        os.Write("DBDESC03 Row status:");
        for (i = 0; i < NRows; ++i)
        {
            if (i % 10 == 0)
                os.Endl().Write("DBDESC04 ");
            os.Write('\t').Write((int)RowStatus(i));
        }
        os.Endl();
    }

    /// <summary>consistency check.</summary>
    public bool IsConsistent() => true;
}
