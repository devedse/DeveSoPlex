// Port of spxweightst.h/.hpp, spxvectorst.h/.hpp and spxsumst.h/.hpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Weighted start basis: builds a start basis from variable preferences (weights).</summary>
public class SPxWeightST<R> : SPxStarter<R> where R : struct, INumber<R>
{
    /// <summary>the sparsest row/column may only have a pivot of size STABLE*maxEntry</summary>
    private const double Stable = 1e-3;

    private readonly DataArray<int> _forbidden;

    /// <summary>weight value for LP rows.</summary>
    protected readonly DataArray<R> _rowWeight;
    /// <summary>weight value for LP columns.</summary>
    protected readonly DataArray<R> _colWeight;
    /// <summary>set variable to rhs?</summary>
    protected readonly DataArray<bool> _rowRight;
    /// <summary>set primal variable to upper bound.</summary>
    protected readonly DataArray<bool> _colUp;

    public SPxWeightST() : base("Weight")
    {
        _forbidden = new DataArray<int>();
        _rowWeight = new DataArray<R>();
        _colWeight = new DataArray<R>();
        _rowRight = new DataArray<bool>();
        _colUp = new DataArray<bool>();
    }

    public SPxWeightST(SPxWeightST<R> old) : base(old)
    {
        _forbidden = new DataArray<int>(old._forbidden);
        _rowWeight = new DataArray<R>(old._rowWeight);
        _colWeight = new DataArray<R>(old._colWeight);
        _rowRight = new DataArray<bool>(old._rowRight);
        _colUp = new DataArray<bool>(old._colUp);
    }

    public override SPxStarter<R> Clone() => new SPxWeightST<R>(this);

    private void SetPrimalStatus(BasisDesc desc, SPxSolverBase<R> baseSolver, SPxId id)
    {
        R eps = Num<R>.From(baseSolver.Epsilon());

        if (id.IsSPxRowId)
        {
            int n = baseSolver.Number(new SPxRowId(id));

            if (baseSolver.Rhs(n) >= Num<R>.Infinity)
            {
                if (baseSolver.Lhs(n) <= Num<R>.MinusInfinity)
                    desc.RowStatus(n) = DescStatus.PFree;
                else
                    desc.RowStatus(n) = DescStatus.POnLower;
            }
            else
            {
                if (baseSolver.Lhs(n) <= Num<R>.MinusInfinity)
                    desc.RowStatus(n) = DescStatus.POnUpper;
                else if (baseSolver.Lhs(n) >= baseSolver.Rhs(n) - eps)
                    desc.RowStatus(n) = DescStatus.PFixed;
                else if (_rowRight[n])
                    desc.RowStatus(n) = DescStatus.POnUpper;
                else
                    desc.RowStatus(n) = DescStatus.POnLower;
            }
        }
        else
        {
            int n = baseSolver.Number(new SPxColId(id));

            if (baseSolver.Upper(n) >= Num<R>.Infinity)
            {
                if (baseSolver.Lower(n) <= Num<R>.MinusInfinity)
                    desc.ColStatus(n) = DescStatus.PFree;
                else
                    desc.ColStatus(n) = DescStatus.POnLower;
            }
            else
            {
                if (baseSolver.Lower(n) <= Num<R>.MinusInfinity)
                    desc.ColStatus(n) = DescStatus.POnUpper;
                else if (baseSolver.Lower(n) >= baseSolver.Upper(n) - eps)
                    desc.ColStatus(n) = DescStatus.PFixed;
                else if (_colUp[n])
                    desc.ColStatus(n) = DescStatus.POnUpper;
                else
                    desc.ColStatus(n) = DescStatus.POnLower;
            }
        }
    }

    private static void SetDualStatus(BasisDesc desc, SPxSolverBase<R> baseSolver, SPxId id)
    {
        if (id.IsSPxRowId)
        {
            int n = baseSolver.Number(new SPxRowId(id));
            desc.RowStatus(n) = baseSolver._basis.DualRowStatus(n);
        }
        else
        {
            int n = baseSolver.Number(new SPxColId(id));
            desc.ColStatus(n) = baseSolver._basis.DualColStatus(n);
        }
    }

    /// <summary>Compare class for row weights, used for sorting.</summary>
    private readonly struct WeightCompare(R[] weight) : ISpxComparator<int>
    {
        public int Compare(int i1, int i2)
        {
            if (weight[i1] < weight[i2])
                return -1;

            if (weight[i1] > weight[i2])
                return 1;

            return 0;
        }
    }

    private static void InitPrefs(DataArray<SPxId> pref, SPxSolverBase<R> baseSolver, DataArray<R> rowWeight,
        DataArray<R> colWeight)
    {
        var row = new DataArray<int>(baseSolver.NRows);
        var col = new DataArray<int>(baseSolver.NCols);

        int i;
        int j;
        int k;

        for (i = 0; i < baseSolver.NRows; ++i)
            row[i] = i;

        Sorter.QuickSort(row.Data.AsSpan(), row.Size, new WeightCompare(rowWeight.Data)); // Sort rows

        for (i = 0; i < baseSolver.NCols; ++i)
            col[i] = i;

        Sorter.QuickSort(col.Data.AsSpan(), col.Size, new WeightCompare(colWeight.Data)); // Sort column

        i = 0;
        j = 0;
        k = 0;

        while (k < pref.Size) // merge sort
        {
            if (rowWeight[row[i]] < colWeight[col[j]])
            {
                pref[k++] = baseSolver.RId(row[i++]);

                if (i >= baseSolver.NRows)
                    while (k < pref.Size)
                        pref[k++] = baseSolver.CId(col[j++]);
            }
            else
            {
                pref[k++] = baseSolver.CId(col[j++]);

                if (j >= baseSolver.NCols)
                    while (k < pref.Size)
                        pref[k++] = baseSolver.RId(row[i++]);
            }
        }

        Debug.Assert(i == baseSolver.NRows);
        Debug.Assert(j == baseSolver.NCols);
    }

    /// <summary>generates start basis for loaded basis.</summary>
    public override void Generate(SPxSolverBase<R> baseSolver)
    {
        SPxId tmpId;

        _forbidden.ReSize(baseSolver.Dim());
        _rowWeight.ReSize(baseSolver.NRows);
        _colWeight.ReSize(baseSolver.NCols);
        _rowRight.ReSize(baseSolver.NRows);
        _colUp.ReSize(baseSolver.NCols);

        SetupWeights(baseSolver);

        BasisDesc desc = BasisDesc.For(baseSolver);

        var pref = new DataArray<SPxId>(baseSolver.NRows + baseSolver.NCols);
        InitPrefs(pref, baseSolver, _rowWeight, _colWeight);

        int i;
        int stepi;
        int j;
        int sel;

        for (i = 0; i < baseSolver.Dim(); ++i)
            _forbidden[i] = 0;

        if (baseSolver.Rep == Representation.Column)
        {
            // in COLUMN rep we scan from beginning to end
            i = 0;
            stepi = 1;
        }
        else
        {
            // in ROW rep we scan from end to beginning
            i = pref.Size - 1;
            stepi = -1;
        }

        int dim = baseSolver.Dim();
        R maxEntry = R.Zero;

        for (; i >= 0 && i < pref.Size; i += stepi)
        {
            tmpId = pref[i];
            SVectorBase<R> vec = baseSolver.Vector(tmpId);
            sel = -1;

            // column or row singleton ?
            if (vec.Size == 1)
            {
                int idx = vec.Index(0);

                if (_forbidden[idx] < 2)
                {
                    sel = idx;
                    dim += (_forbidden[idx] > 0) ? 1 : 0;
                }
            }
            else
            {
                maxEntry = vec.MaxAbs();

                // initialize the nonzero counter
                int minRowEntries = baseSolver.NRows;

                // find a stable index with a sparse row/column
                for (j = vec.Size; --j >= 0;)
                {
                    R x = vec.Value(j);
                    int k = vec.Index(j);
                    int nRowEntries = baseSolver.CoVector(k).Size;

                    if (_forbidden[k] == 0
                        && (R.Abs(x) > Num<R>.From(_tolerances!.ScaleAccordingToEpsilon(Stable)) * maxEntry)
                        && (nRowEntries < minRowEntries))
                    {
                        minRowEntries = nRowEntries;
                        sel = k;
                    }
                }
            }

            // we found a valid index
            if (sel >= 0)
            {
                _forbidden[sel] = 2;

                // put current column/row into basis
                if (baseSolver.Rep == Representation.Column)
                    SetDualStatus(desc, baseSolver, pref[i]);
                else
                    SetPrimalStatus(desc, baseSolver, pref[i]);

                for (j = vec.Size; --j >= 0;)
                {
                    R x = vec.Value(j);
                    int k = vec.Index(j);
                    R feastol = Num<R>.From(_tolerances!.FloatingPointFeastol);

                    if (_forbidden[k] == 0 && (x > feastol * maxEntry || -x > feastol * maxEntry))
                    {
                        _forbidden[k] = 1;
                        --dim;
                    }
                }

                if (--dim == 0)
                {
                    if (baseSolver.Rep == Representation.Column)
                    {
                        // set all remaining indeces to nonbasic status
                        for (i += stepi; i >= 0 && i < pref.Size; i += stepi)
                            SetPrimalStatus(desc, baseSolver, pref[i]);

                        // fill up the basis wherever linear independence is assured
                        for (i = _forbidden.Size; --i >= 0;)
                        {
                            if (_forbidden[i] < 2)
                                SetDualStatus(desc, baseSolver, baseSolver.CoId(i));
                        }
                    }
                    else
                    {
                        for (i += stepi; i >= 0 && i < pref.Size; i += stepi)
                            SetDualStatus(desc, baseSolver, pref[i]);

                        for (i = _forbidden.Size; --i >= 0;)
                        {
                            if (_forbidden[i] < 2)
                                SetPrimalStatus(desc, baseSolver, baseSolver.CoId(i));
                        }
                    }

                    break;
                }
            }
            // sel == -1
            else if (baseSolver.Rep == Representation.Column)
                SetPrimalStatus(desc, baseSolver, pref[i]);
            else
                SetDualStatus(desc, baseSolver, pref[i]);
        }

        Debug.Assert(dim == 0);

        baseSolver.LoadBasis(desc);
    }

    /// <summary>sets up variable weights.</summary>
    protected virtual void SetupWeights(SPxSolverBase<R> baseSolver)
    {
        VectorBase<R> obj = baseSolver.MaxObj();
        VectorBase<R> low = baseSolver.Lower();
        VectorBase<R> up = baseSolver.Upper();
        VectorBase<R> rhs = baseSolver.Rhs();
        VectorBase<R> lhs = baseSolver.Lhs();
        int i;

        R eps = Num<R>.From(baseSolver.Epsilon());
        R maxabs = R.One;

        // find absolut biggest entry in bounds and left-/right hand side
        for (i = 0; i < baseSolver.NCols; i++)
        {
            if ((up[i] < Num<R>.Infinity) && (R.Abs(up[i]) > maxabs))
                maxabs = R.Abs(up[i]);

            if ((low[i] > Num<R>.MinusInfinity) && (R.Abs(low[i]) > maxabs))
                maxabs = R.Abs(low[i]);
        }

        for (i = 0; i < baseSolver.NRows; i++)
        {
            if ((rhs[i] < Num<R>.Infinity) && (R.Abs(rhs[i]) > maxabs))
                maxabs = R.Abs(rhs[i]);

            if ((lhs[i] > Num<R>.MinusInfinity) && (R.Abs(lhs[i]) > maxabs))
                maxabs = R.Abs(lhs[i]);
        }

        if ((int)baseSolver.Rep * (int)baseSolver.Type > 0) // primal simplex
        {
            R ax = Num<R>.From(1e-3) / obj.MaxAbs();
            R bx = R.One / maxabs;
            R nne = ax / R.CreateTruncating(baseSolver.NRows); // 1e-4 * ax;
            R cFixed = Num<R>.From(1e+5);
            R rFixed = R.Zero; // TK20010103: was 1e+4 (maros-r7)
            R cDblBounded = Num<R>.From(1e+1);
            R rDblBounded = R.Zero;
            R cBounded = Num<R>.From(1e+1);
            R rBounded = R.Zero;
            R cFree = Num<R>.From(-1e+4);
            R rFree = Num<R>.From(-1e+5);

            for (i = baseSolver.NCols - 1; i >= 0; i--)
            {
                R n = nne * R.CreateTruncating(baseSolver.ColVector(i).Size - 1); // very small value that is zero for col singletons
                R x = ax * obj[i]; // this is at most 1e-3, probably a lot smaller
                R u = bx * up[i];  // this is at most 1, probably a lot smaller
                R l = bx * low[i]; // this is at most 1, probably a lot smaller

                if (up[i] < Num<R>.Infinity)
                {
                    if (R.Abs(low[i] - up[i]) < eps)
                        _colWeight[i] = cFixed + n + R.Abs(x);
                    else if (low[i] > Num<R>.MinusInfinity)
                    {
                        _colWeight[i] = cDblBounded + l - u + n;

                        l = R.Abs(l);
                        u = R.Abs(u);

                        if (u < l)
                        {
                            _colUp[i] = true;
                            _colWeight[i] += x;
                        }
                        else
                        {
                            _colUp[i] = false;
                            _colWeight[i] -= x;
                        }
                    }
                    else
                    {
                        _colWeight[i] = cBounded - u + x + n;
                        _colUp[i] = true;
                    }
                }
                else
                {
                    if (low[i] > Num<R>.MinusInfinity)
                    {
                        _colWeight[i] = cBounded + l + n - x;
                        _colUp[i] = false;
                    }
                    else
                    {
                        _colWeight[i] = cFree + n - R.Abs(x);
                    }
                }
            }

            for (i = baseSolver.NRows - 1; i >= 0; i--)
            {
                if (rhs[i] < Num<R>.Infinity)
                {
                    if (R.Abs(lhs[i] - rhs[i]) < eps)
                    {
                        _rowWeight[i] = rFixed;
                    }
                    else if (lhs[i] > Num<R>.MinusInfinity)
                    {
                        R u = bx * rhs[i];
                        R l = bx * lhs[i];

                        _rowWeight[i] = rDblBounded + l - u;
                        _rowRight[i] = R.Abs(u) < R.Abs(l);
                    }
                    else
                    {
                        _rowWeight[i] = rBounded - bx * rhs[i];
                        _rowRight[i] = true;
                    }
                }
                else
                {
                    if (lhs[i] > Num<R>.MinusInfinity)
                    {
                        _rowWeight[i] = rBounded + bx * lhs[i];
                        _rowRight[i] = false;
                    }
                    else
                    {
                        _rowWeight[i] = rFree;
                    }
                }
            }
        }
        else
        {
            Debug.Assert((int)baseSolver.Rep * (int)baseSolver.Type < 0); // dual simplex

            R ax = R.One / obj.MaxAbs();
            R bx = Num<R>.From(1e-2) / maxabs;
            R nne = Num<R>.From(1e-4) * bx;
            R cFixed = Num<R>.From(1e+5);
            R rFixed = Num<R>.From(1e+4);
            R cDblBounded = R.One;
            R rDblBounded = R.Zero;
            R cBounded = R.Zero;
            R rBounded = R.Zero;
            R cFree = Num<R>.From(-1e+4);
            R rFree = Num<R>.From(-1e+5);

            for (i = baseSolver.NCols - 1; i >= 0; i--)
            {
                R n = nne * R.CreateTruncating(baseSolver.ColVector(i).Size - 1);
                R x = ax * obj[i];
                R u = bx * up[i];
                R l = bx * low[i];

                if (up[i] < Num<R>.Infinity)
                {
                    if (R.Abs(low[i] - up[i]) < eps)
                        _colWeight[i] = cFixed + n + R.Abs(x);
                    else if (low[i] > Num<R>.MinusInfinity)
                    {
                        if (x > R.Zero)
                        {
                            _colWeight[i] = cDblBounded + x - u + n;
                            _colUp[i] = true;
                        }
                        else
                        {
                            _colWeight[i] = cDblBounded - x + l + n;
                            _colUp[i] = false;
                        }
                    }
                    else
                    {
                        _colWeight[i] = cBounded - u + x + n;
                        _colUp[i] = true;
                    }
                }
                else
                {
                    if (low[i] > Num<R>.MinusInfinity)
                    {
                        _colWeight[i] = cBounded - x + l + n;
                        _colUp[i] = false;
                    }
                    else
                        _colWeight[i] = cFree + n - R.Abs(x);
                }
            }

            for (i = baseSolver.NRows - 1; i >= 0; i--)
            {
                R len1 = R.One; // (base.rowVector(i).length() + base.epsilon());
                R n = R.Zero;  // nne * (base.rowVector(i).size() - 1);
                R u = bx * len1 * rhs[i];
                R l = bx * len1 * lhs[i];
                R x = ax * len1 * (obj * baseSolver.RowVector(i));

                if (rhs[i] < Num<R>.Infinity)
                {
                    if (R.Abs(lhs[i] - rhs[i]) < eps)
                        _rowWeight[i] = rFixed + n + R.Abs(x);
                    else if (lhs[i] > Num<R>.MinusInfinity)
                    {
                        if (x > R.Zero)
                        {
                            _rowWeight[i] = rDblBounded + x - u + n;
                            _rowRight[i] = true;
                        }
                        else
                        {
                            _rowWeight[i] = rDblBounded - x + l + n;
                            _rowRight[i] = false;
                        }
                    }
                    else
                    {
                        _rowWeight[i] = rBounded - u + n + x;
                        _rowRight[i] = true;
                    }
                }
                else
                {
                    if (lhs[i] > Num<R>.MinusInfinity)
                    {
                        _rowWeight[i] = rBounded + l + n - x;
                        _rowRight[i] = false;
                    }
                    else
                    {
                        _rowWeight[i] = rFree + n - R.Abs(x);
                    }
                }
            }
        }
    }

    public override bool IsConsistent() => true;
}

/// <summary>Solution vector based start basis: uses a given primal or dual vector to set up the weights.</summary>
public class SPxVectorST<R> : SPxWeightST<R> where R : struct, INumber<R>
{
    /// <summary>specifies whether to work on the primal, the dual, or not at all.</summary>
    private enum VectorState
    {
        None,
        PVec,
        DVec,
    }

    private VectorState _state;
    /// <summary>the current (approximate) primal or dual vector</summary>
    private readonly VectorBase<R> _vec;

    public SPxVectorST()
    {
        _state = VectorState.None;
        _vec = new VectorBase<R>();
        _name = "vector";
    }

    public SPxVectorST(SPxVectorST<R> old) : base(old)
    {
        _state = old._state;
        _vec = new VectorBase<R>(old._vec);
    }

    public override SPxStarter<R> Clone() => new SPxVectorST<R>(this);

    /// <summary>sets up primal solution vector.</summary>
    public void Primal(VectorBase<R> v)
    {
        _vec.Assign(v);
        _state = VectorState.PVec;
    }

    /// <summary>sets up dual solution vector.</summary>
    public void Dual(VectorBase<R> v)
    {
        _vec.Assign(v);
        _state = VectorState.DVec;
    }

    protected override void SetupWeights(SPxSolverBase<R> baseSolver)
    {
        if (_state == VectorState.PVec)
        {
            if (_vec.Dim != baseSolver.NCols)
            {
                base.SetupWeights(baseSolver);
                return;
            }

            VectorBase<R> obj = baseSolver.MaxObj();
            R eps = Num<R>.From(baseSolver.Epsilon());
            R bias = Num<R>.From(10000.0) * eps;
            R x, y;
            int i;

            for (i = baseSolver.NCols; i-- > 0;)
            {
                x = _vec[i] - baseSolver.Lower(i);
                y = baseSolver.Upper(i) - _vec[i];

                if (x < y)
                {
                    _colWeight[i] = -x - bias * obj[i];
                    _colUp[i] = false;
                }
                else
                {
                    _colWeight[i] = -y + bias * obj[i];
                    _colUp[i] = true;
                }
            }

            for (i = baseSolver.NRows; i-- > 0;)
            {
                SVectorBase<R> row = baseSolver.RowVector(i);
                y = _vec * row;
                x = (y - baseSolver.Lhs(i));
                y = (baseSolver.Rhs(i) - y);

                if (x < y)
                {
                    _rowWeight[i] = -x - eps * R.CreateTruncating(row.Size) - bias * (obj * row);
                    _rowRight[i] = false;
                }
                else
                {
                    _rowWeight[i] = -y - eps * R.CreateTruncating(row.Size) + bias * (obj * row);
                    _rowRight[i] = true;
                }
            }
        }
        else if (_state == VectorState.DVec)
        {
            if (_vec.Dim != baseSolver.NRows)
            {
                base.SetupWeights(baseSolver);
                return;
            }

            R x, y, len;
            int i, j;

            for (i = baseSolver.NRows; i-- > 0;)
                _rowWeight[i] += R.Abs(_vec[i]);

            for (i = baseSolver.NCols; i-- > 0;)
            {
                SVectorBase<R> col = baseSolver.ColVector(i);

                for (y = len = R.Zero, j = col.Size; j-- > 0;)
                {
                    x = col.Value(j);
                    y += _vec[col.Index(j)] * x;
                    len += x * x;
                }

                if (len > R.Zero)
                    _colWeight[i] += R.Abs(y / len - baseSolver.MaxObj(i));
            }
        }
        else
            base.SetupWeights(baseSolver);
    }
}

/// <summary>Simple heuristic start basis: approximates a primal solution by projections.</summary>
public sealed class SPxSumST<R> : SPxVectorST<R> where R : struct, INumber<R>
{
    public SPxSumST()
    {
        _name = "Sum";
    }

    public SPxSumST(SPxSumST<R> old) : base(old) { }

    public override SPxStarter<R> Clone() => new SPxSumST<R>(this);

    protected override void SetupWeights(SPxSolverBase<R> baseSolver)
    {
        int count;
        int i;
        R x;
        var work = new VectorBase<R>();
        var delta = new VectorBase<R>();
        var rowLen = new VectorBase<R>();

        Debug.Assert(baseSolver.NRows > 0);
        Debug.Assert(baseSolver.NCols > 0);

        rowLen.ReDim(baseSolver.NRows, true);
        work.ReDim(baseSolver.NCols, true);
        delta.ReDim(baseSolver.NCols, true);

        R[] wrk = work.Values;
        R[] lhs = baseSolver.Lhs().Values;
        R[] rhs = baseSolver.Rhs().Values;
        R[] up = baseSolver.Upper().Values;
        R[] low = baseSolver.Lower().Values;

        for (i = baseSolver.NRows; --i >= 0;)
        {
            rowLen[i] = baseSolver.RowVector(i).Length2();

            if (lhs[i] > R.Zero)
                delta.MultAdd(lhs[i] / rowLen[i], baseSolver.RowVector(i));
            else if (rhs[i] < R.Zero)
                delta.MultAdd(rhs[i] / rowLen[i], baseSolver.RowVector(i));
        }

        for (count = 0; ; count++)
        {
            work.PlusAssign(delta);

            for (i = baseSolver.NCols; --i >= 0;)
            {
                if (wrk[i] > up[i])
                    wrk[i] = up[i];

                if (wrk[i] < low[i])
                    wrk[i] = low[i];
            }

            if (count >= 12)
                break;

            delta.Clear();

            for (i = baseSolver.NRows; --i >= 0;)
            {
                x = baseSolver.RowVector(i) * work;

                if (lhs[i] > x)
                    delta.MultAdd((lhs[i] - x) / rowLen[i], baseSolver.RowVector(i));
                else if (rhs[i] < x)
                    delta.MultAdd((rhs[i] - x) / rowLen[i], baseSolver.RowVector(i));
            }
        }

        Primal(work);
        base.SetupWeights(baseSolver);
    }
}
