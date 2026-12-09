// Port of spxscaler.h / spxscaler.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// LP scaler abstract base class. Scaling factors are powers of two, stored as exponents in the LP's
/// row/column sets.
/// </summary>
public abstract class SPxScaler<R> where R : struct, INumber<R>
{
    /// <summary>Name of scaler</summary>
    protected string _name;
    /// <summary>pointer to currently active column scaling factors (the LP's column set)</summary>
    protected LPColSetBase<R>? _activeCols;
    /// <summary>pointer to currently active row scaling factors (the LP's row set)</summary>
    protected LPRowSetBase<R>? _activeRows;
    /// <summary>do column scaling first</summary>
    protected bool _colFirst;
    /// <summary>do columns and rows</summary>
    protected bool _doBoth;
    /// <summary>message handler</summary>
    protected SPxOut? spxout;
    protected Tolerances? _tolerances;

    protected SPxScaler(string name, bool colFirst = false, bool doBoth = true, SPxOut? outstream = null)
    {
        _name = name;
        _colFirst = colFirst;
        _doBoth = doBoth;
        spxout = outstream;
    }

    protected SPxScaler(SPxScaler<R> old)
    {
        _name = old._name;
        _activeCols = old._activeCols;
        _activeRows = old._activeRows;
        _colFirst = old._colFirst;
        _doBoth = old._doBoth;
        spxout = old.spxout;
        _tolerances = old._tolerances;
    }

    /// <summary>clone function for polymorphism</summary>
    public abstract SPxScaler<R> Clone();

    /// <summary>Name of the scaler.</summary>
    public virtual string GetName() => _name;

    /// <summary>sets scaling order</summary>
    public virtual void SetOrder(bool colFirst) => _colFirst = colFirst;

    /// <summary>sets whether to scale both rows and columns</summary>
    public virtual void SetBoth(bool both) => _doBoth = both;

    /// <summary>set message handler</summary>
    public virtual void SetOutstream(SPxOut newOutstream) => spxout = newOutstream;

    /// <summary>set R parameter</summary>
    public virtual void SetRealParam(R param, string name = "realparam") { }

    /// <summary>set int parameter</summary>
    public virtual void SetIntParam(int param, string name = "intparam") { }

    /// <summary>set the tolerances</summary>
    public virtual void SetTolerances(Tolerances? tolerances) => _tolerances = tolerances;

    /// <summary>get the tolerances</summary>
    public Tolerances? Tolerances => _tolerances;

    private R Eps => Num<R>.From(_tolerances!.Epsilon);

    /// <summary>clear and setup scaling arrays in the LP</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    protected virtual void Setup(SPxLPBase<R> lp)
    {
        Debug.Assert(lp.IsConsistent());
        _activeCols = lp._cols;
        _activeRows = lp._rows;
        _activeCols.ScaleExpReSize(lp.NCols);
        _activeRows.ScaleExpReSize(lp.NRows);

        for (int i = 0; i < lp.NCols; ++i)
            _activeCols._scaleExp[i] = 0;

        for (int i = 0; i < lp.NRows; ++i)
            _activeRows._scaleExp[i] = 0;

        lp._lpScaler = this;
    }

    /// <summary>compute a single scaling vector, e.g. of a newly added row</summary>
    public virtual int ComputeScaleExp(SVectorBase<R> vec, int[] oldScaleExp)
    {
        R maxi = R.Zero;
        R eps = Eps;

        // find largest absolute value after applying existing scaling factors
        for (int i = 0; i < vec.Size; ++i)
        {
            R x = R.Abs(Spx.Ldexp(vec.Value(i), oldScaleExp[vec.Index(i)]));
            if (Spx.GT(x, maxi, eps))
                maxi = x;
        }

        // empty rows/cols are possible
        if (maxi == R.Zero)
            return 0;

        // get exponent corresponding to new scaling factor
        Spx.Frexp(R.One / maxi, out int scaleExp);
        return scaleExp - 1;
    }

    /// <summary>applies m_colscale and m_rowscale to the lp.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void ApplyScaling(SPxLPBase<R> lp)
    {
        int[] colscaleExp = lp._cols._scaleExp;
        int[] rowscaleExp = lp._rows._scaleExp;

        for (int i = 0; i < lp.NRows; ++i)
        {
            SVectorBase<R> vec = lp.RowVectorW(i);
            int exp2 = rowscaleExp[i];

            for (int j = vec.Size - 1; j >= 0; --j)
            {
                int exp1 = colscaleExp[vec.Index(j)];
                vec.Value(j) = Spx.Ldexp(vec.Value(j), exp1 + exp2);
                if (vec.Value(j) == R.Zero)
                    vec.Remove(j);
            }

            lp.MaxRowObjW(i) = Spx.Ldexp(lp.MaxRowObj(i), exp2);

            if (lp.Rhs(i) < Num<R>.Infinity)
                lp.RhsW(i) = Spx.Ldexp(lp.RhsW(i), exp2);

            if (lp.Lhs(i) > Num<R>.MinusInfinity)
                lp.LhsW(i) = Spx.Ldexp(lp.LhsW(i), exp2);
        }

        for (int i = 0; i < lp.NCols; ++i)
        {
            SVectorBase<R> vec = lp.ColVectorW(i);
            int exp2 = colscaleExp[i];

            for (int j = vec.Size - 1; j >= 0; --j)
            {
                int exp1 = rowscaleExp[vec.Index(j)];
                vec.Value(j) = Spx.Ldexp(vec.Value(j), exp1 + exp2);
                if (vec.Value(j) == R.Zero)
                    vec.Remove(j);
            }

            lp.MaxObjW(i) = Spx.Ldexp(lp.MaxObjW(i), exp2);

            if (lp.Upper(i) < Num<R>.Infinity)
                lp.UpperW(i) = Spx.Ldexp(lp.UpperW(i), -exp2);

            if (lp.Lower(i) > Num<R>.MinusInfinity)
                lp.LowerW(i) = Spx.Ldexp(lp.LowerW(i), -exp2);
        }

        lp.SetScalingInfo(true);
        Debug.Assert(lp.IsConsistent());
    }

    /// <summary>Scale the loaded SPxLP.</summary>
    public abstract void Scale(SPxLPBase<R> lp, bool persistent = true);

    /// <summary>unscale SPxLP</summary>
    public virtual void Unscale(SPxLPBase<R> lp)
    {
        Debug.Assert(lp.IsScaled);

        int[] colscaleExp = lp._cols._scaleExp;
        int[] rowscaleExp = lp._rows._scaleExp;

        for (int i = 0; i < lp.NRows; ++i)
        {
            SVectorBase<R> vec = lp.RowVectorW(i);
            int exp2 = rowscaleExp[i];

            for (int j = vec.Size - 1; j >= 0; --j)
            {
                int exp1 = colscaleExp[vec.Index(j)];
                vec.Value(j) = Spx.Ldexp(vec.Value(j), -exp1 - exp2);
                if (vec.Value(j) == R.Zero)
                    vec.Remove(j);
            }

            lp.MaxRowObjW(i) = Spx.Ldexp(lp.MaxRowObj(i), -exp2);

            if (lp.Rhs(i) < Num<R>.Infinity)
                lp.RhsW(i) = Spx.Ldexp(lp.RhsW(i), -exp2);

            if (lp.Lhs(i) > Num<R>.MinusInfinity)
                lp.LhsW(i) = Spx.Ldexp(lp.LhsW(i), -exp2);
        }

        for (int i = 0; i < lp.NCols; ++i)
        {
            SVectorBase<R> vec = lp.ColVectorW(i);
            int exp2 = colscaleExp[i];

            for (int j = vec.Size - 1; j >= 0; --j)
            {
                int exp1 = rowscaleExp[vec.Index(j)];
                vec.Value(j) = Spx.Ldexp(vec.Value(j), -exp1 - exp2);
                if (vec.Value(j) == R.Zero)
                    vec.Remove(j);
            }

            lp.MaxObjW(i) = Spx.Ldexp(lp.MaxObjW(i), -exp2);

            if (lp.Upper(i) < Num<R>.Infinity)
                lp.UpperW(i) = Spx.Ldexp(lp.UpperW(i), exp2);

            if (lp.Lower(i) > Num<R>.MinusInfinity)
                lp.LowerW(i) = Spx.Ldexp(lp.LowerW(i), exp2);
        }

        lp.SetScalingInfo(false);
        Debug.Assert(lp.IsConsistent());
    }

    /// <summary>returns scaling factor (exponent) for column <paramref name="i"/></summary>
    public virtual int GetColScaleExp(int i) => _activeCols!._scaleExp[i];

    /// <summary>returns scaling factor (exponent) for row <paramref name="i"/></summary>
    public virtual int GetRowScaleExp(int i) => _activeRows!._scaleExp[i];

    /// <summary>gets unscaled column <paramref name="i"/></summary>
    public virtual void GetColUnscaled(SPxLPBase<R> lp, int i, DSVectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && i < lp.NCols && i >= 0);
        int[] colscaleExp = lp._cols._scaleExp;
        int[] rowscaleExp = lp._rows._scaleExp;

        vec.Assign(lp._cols.ColVector(i));

        int exp2 = colscaleExp[i];
        SVectorBase<R> col = lp.ColVector(i);
        vec.SetMax(col.Size);
        vec.Clear();

        for (int j = 0; j < col.Size; j++)
        {
            int exp1 = rowscaleExp[col.Index(j)];
            vec.Add(col.Index(j), Spx.Ldexp(col.Value(j), -exp1 - exp2));
        }
    }

    /// <summary>returns maximum absolute value of unscaled column <paramref name="i"/></summary>
    public virtual R GetColMaxAbsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(i < lp.NCols && i >= 0);
        int[] colscaleExp = _activeCols!._scaleExp;
        int[] rowscaleExp = _activeRows!._scaleExp;
        SVectorBase<R> colVec = lp._cols.ColVector(i);

        R max = R.Zero;
        int exp2 = colscaleExp[i];

        for (int j = 0; j < colVec.Size; j++)
        {
            int exp1 = rowscaleExp[colVec.Index(j)];
            R abs = R.Abs(Spx.Ldexp(colVec.Value(j), -exp1 - exp2));
            if (abs > max)
                max = abs;
        }

        return max;
    }

    /// <summary>returns minimum absolute value of unscaled column <paramref name="i"/></summary>
    public virtual R GetColMinAbsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(i < lp.NCols && i >= 0);
        int[] colscaleExp = _activeCols!._scaleExp;
        int[] rowscaleExp = _activeRows!._scaleExp;
        SVectorBase<R> colVec = lp._cols.ColVector(i);

        R min = Num<R>.Infinity;
        int exp2 = colscaleExp[i];

        for (int j = 0; j < colVec.Size; j++)
        {
            int exp1 = rowscaleExp[colVec.Index(j)];
            R abs = R.Abs(Spx.Ldexp(colVec.Value(j), -exp1 - exp2));
            if (abs < min)
                min = abs;
        }

        return min;
    }

    /// <summary>returns unscaled upper bound <paramref name="i"/></summary>
    public virtual R UpperUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(lp.IsScaled && i < lp.NCols && i >= 0);
        if (lp._cols.Upper[i] < Num<R>.Infinity)
            return Spx.Ldexp(lp._cols.Upper[i], lp._cols._scaleExp[i]);
        return lp._cols.Upper[i];
    }

    /// <summary>returns unscaled upper bound vector of <paramref name="lp"/></summary>
    public virtual void GetUpperUnscaled(SPxLPBase<R> lp, VectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && lp._cols.Upper.Dim == vec.Dim);
        int[] colscaleExp = lp._cols._scaleExp;
        for (int i = 0; i < lp._cols.Upper.Dim; i++)
            vec[i] = Spx.Ldexp(lp._cols.Upper[i], colscaleExp[i]);
    }

    /// <summary>returns unscaled lower bound <paramref name="i"/></summary>
    public virtual R LowerUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(lp.IsScaled && i < lp.NCols && i >= 0);
        if (lp._cols.Lower[i] > Num<R>.MinusInfinity)
            return Spx.Ldexp(lp._cols.Lower[i], lp._cols._scaleExp[i]);
        return lp._cols.Lower[i];
    }

    /// <summary>gets unscaled lower bound vector</summary>
    public virtual void GetLowerUnscaled(SPxLPBase<R> lp, VectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && lp._cols.Lower.Dim == vec.Dim);
        int[] colscaleExp = lp._cols._scaleExp;
        for (int i = 0; i < lp._cols.Lower.Dim; i++)
            vec[i] = Spx.Ldexp(lp._cols.Lower[i], colscaleExp[i]);
    }

    /// <summary>returns unscaled objective function coefficient of <paramref name="i"/></summary>
    public virtual R MaxObjUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(lp.IsScaled && i < lp.NCols && i >= 0);
        return Spx.Ldexp(lp._cols.MaxObj[i], -lp._cols._scaleExp[i]);
    }

    /// <summary>gets unscaled objective function</summary>
    public virtual void GetMaxObjUnscaled(SPxLPBase<R> lp, VectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && lp._cols.MaxObj.Dim == vec.Dim);
        int[] colscaleExp = lp._cols._scaleExp;
        for (int i = 0; i < lp._cols.MaxObj.Dim; i++)
            vec[i] = Spx.Ldexp(lp._cols.MaxObj[i], -colscaleExp[i]);
    }

    /// <summary>returns unscaled row <paramref name="i"/></summary>
    public virtual void GetRowUnscaled(SPxLPBase<R> lp, int i, DSVectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && i < lp.NRows && i >= 0);
        int[] colscaleExp = lp._cols._scaleExp;
        int[] rowscaleExp = lp._rows._scaleExp;
        int exp2 = rowscaleExp[i];

        SVectorBase<R> row = lp.RowVector(i);
        vec.SetMax(row.Size);
        vec.Clear();

        for (int j = 0; j < row.Size; j++)
        {
            int exp1 = colscaleExp[row.Index(j)];
            vec.Add(row.Index(j), Spx.Ldexp(row.Value(j), -exp1 - exp2));
        }
    }

    /// <summary>returns maximum absolute value of unscaled row <paramref name="i"/></summary>
    public virtual R GetRowMaxAbsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(i < lp.NRows && i >= 0);
        int[] colscaleExp = _activeCols!._scaleExp;
        int[] rowscaleExp = _activeRows!._scaleExp;
        SVectorBase<R> rowVec = lp._rows.RowVector(i);

        R max = R.Zero;
        int exp2 = rowscaleExp[i];
        R eps = Eps;

        for (int j = 0; j < rowVec.Size; j++)
        {
            int exp1 = colscaleExp[rowVec.Index(j)];
            R abs = R.Abs(Spx.Ldexp(rowVec.Value(j), -exp1 - exp2));
            if (Spx.GT(abs, max, eps))
                max = abs;
        }

        return max;
    }

    /// <summary>returns minimum absolute value of unscaled row <paramref name="i"/></summary>
    public virtual R GetRowMinAbsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(i < lp.NRows && i >= 0);
        int[] colscaleExp = _activeCols!._scaleExp;
        int[] rowscaleExp = _activeRows!._scaleExp;
        SVectorBase<R> rowVec = lp._rows.RowVector(i);

        R min = Num<R>.Infinity;
        int exp2 = rowscaleExp[i];
        R eps = Eps;

        for (int j = 0; j < rowVec.Size; j++)
        {
            int exp1 = colscaleExp[rowVec.Index(j)];
            R abs = R.Abs(Spx.Ldexp(rowVec.Value(j), -exp1 - exp2));
            if (Spx.LT(abs, min, eps))
                min = abs;
        }

        return min;
    }

    /// <summary>returns unscaled right hand side <paramref name="i"/></summary>
    public virtual R RhsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(lp.IsScaled && i < lp.NRows && i >= 0);
        if (lp._rows.Rhs[i] < Num<R>.Infinity)
            return Spx.Ldexp(lp._rows.Rhs[i], -lp._rows._scaleExp[i]);
        return lp._rows.Rhs[i];
    }

    /// <summary>gets unscaled right hand side vector</summary>
    public virtual void GetRhsUnscaled(SPxLPBase<R> lp, VectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && lp._rows.Rhs.Dim == vec.Dim);
        for (int i = 0; i < lp._rows.Rhs.Dim; i++)
            vec[i] = Spx.Ldexp(lp._rows.Rhs[i], -lp._rows._scaleExp[i]);
    }

    /// <summary>returns unscaled left hand side <paramref name="i"/> of <paramref name="lp"/></summary>
    public virtual R LhsUnscaled(SPxLPBase<R> lp, int i)
    {
        Debug.Assert(lp.IsScaled && i < lp.NRows && i >= 0);
        if (lp._rows.Lhs[i] > Num<R>.MinusInfinity)
            return Spx.Ldexp(lp._rows.Lhs[i], -lp._rows._scaleExp[i]);
        return lp._rows.Lhs[i];
    }

    /// <summary>returns unscaled left hand side vector of <paramref name="lp"/></summary>
    public virtual void GetLhsUnscaled(SPxLPBase<R> lp, VectorBase<R> vec)
    {
        Debug.Assert(lp.IsScaled && lp._rows.Lhs.Dim == vec.Dim);
        int[] rowscaleExp = lp._rows._scaleExp;
        for (int i = 0; i < lp._rows.Lhs.Dim; i++)
            vec[i] = Spx.Ldexp(lp._rows.Lhs[i], -rowscaleExp[i]);
    }

    /// <summary>returns unscaled coefficient of <paramref name="lp"/></summary>
    public virtual R GetCoefUnscaled(SPxLPBase<R> lp, int row, int col)
    {
        Debug.Assert(lp.IsScaled && row < lp.NRows && col < lp.NCols);
        return Spx.Ldexp(lp.ColVector(col)[row], -lp._rows._scaleExp[row] - lp._cols._scaleExp[col]);
    }

    /// <summary>unscale dense primal solution vector given in <paramref name="x"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void UnscalePrimal(SPxLPBase<R> lp, VectorBase<R> x)
    {
        Debug.Assert(lp.IsScaled);
        int[] colscaleExp = lp._cols._scaleExp;
        Debug.Assert(x.Dim == lp._cols._scaleExpSize);
        for (int j = 0; j < x.Dim; ++j)
            x[j] = Spx.Ldexp(x[j], colscaleExp[j]);
    }

    /// <summary>unscale dense slack vector given in <paramref name="s"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void UnscaleSlacks(SPxLPBase<R> lp, VectorBase<R> s)
    {
        Debug.Assert(lp.IsScaled);
        int[] rowscaleExp = lp._rows._scaleExp;
        Debug.Assert(s.Dim == lp._rows._scaleExpSize);
        for (int i = 0; i < s.Dim; ++i)
            s[i] = Spx.Ldexp(s[i], -rowscaleExp[i]);
    }

    /// <summary>unscale dense dual solution vector given in <paramref name="pi"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void UnscaleDual(SPxLPBase<R> lp, VectorBase<R> pi)
    {
        Debug.Assert(lp.IsScaled);
        int[] rowscaleExp = lp._rows._scaleExp;
        Debug.Assert(pi.Dim == lp._rows._scaleExpSize);
        for (int i = 0; i < pi.Dim; ++i)
            pi[i] = Spx.Ldexp(pi[i], rowscaleExp[i]);
    }

    /// <summary>unscale dense reduced cost vector given in <paramref name="r"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual void UnscaleRedCost(SPxLPBase<R> lp, VectorBase<R> r)
    {
        Debug.Assert(lp.IsScaled);
        int[] colscaleExp = lp._cols._scaleExp;
        Debug.Assert(r.Dim == lp._cols._scaleExpSize);
        for (int j = 0; j < r.Dim; ++j)
            r[j] = Spx.Ldexp(r[j], -colscaleExp[j]);
    }

    /// <summary>unscale primal ray given in <paramref name="ray"/>.</summary>
    public virtual void UnscalePrimalray(SPxLPBase<R> lp, VectorBase<R> ray)
    {
        Debug.Assert(lp.IsScaled);
        int[] colscaleExp = lp._cols._scaleExp;
        Debug.Assert(ray.Dim == lp._cols._scaleExpSize);
        for (int j = 0; j < ray.Dim; ++j)
            ray[j] = Spx.Ldexp(ray[j], colscaleExp[j]);
    }

    /// <summary>unscale dual ray given in <paramref name="ray"/>.</summary>
    public virtual void UnscaleDualray(SPxLPBase<R> lp, VectorBase<R> ray)
    {
        Debug.Assert(lp.IsScaled);
        int[] rowscaleExp = lp._rows._scaleExp;
        Debug.Assert(ray.Dim == lp._rows._scaleExpSize);
        for (int i = 0; i < ray.Dim; ++i)
            ray[i] = Spx.Ldexp(ray[i], rowscaleExp[i]);
    }

    /// <summary>apply scaling to objective function vector <paramref name="origObj"/>.</summary>
    public virtual void ScaleObj(SPxLPBase<R> lp, VectorBase<R> origObj)
    {
        Debug.Assert(lp.IsScaled);
        int[] colscaleExp = lp._cols._scaleExp;
        for (int i = 0; i < origObj.Dim; ++i)
            origObj[i] = Spx.Ldexp(origObj[i], colscaleExp[i]);
    }

    /// <summary>returns scaled objective function coefficient <paramref name="origObj"/>.</summary>
    public virtual R ScaleObj(SPxLPBase<R> lp, int i, R origObj)
    {
        Debug.Assert(lp.IsScaled && i < lp.NCols && i >= 0);
        return Spx.Ldexp(origObj, lp._cols._scaleExp[i]);
    }

    /// <summary>returns scaled LP element in <paramref name="row"/> and <paramref name="col"/>.</summary>
    public virtual R ScaleElement(SPxLPBase<R> lp, int row, int col, R val)
    {
        Debug.Assert(lp.IsScaled && col < lp.NCols && col >= 0 && row < lp.NRows && row >= 0);
        return Spx.Ldexp(val, lp._cols._scaleExp[col] + lp._rows._scaleExp[row]);
    }

    /// <summary>returns scaled lower bound of column <paramref name="col"/>.</summary>
    public virtual R ScaleLower(SPxLPBase<R> lp, int col, R lower)
    {
        Debug.Assert(lp.IsScaled && col < lp.NCols && col >= 0);
        return Spx.Ldexp(lower, -lp._cols._scaleExp[col]);
    }

    /// <summary>returns scaled upper bound of column <paramref name="col"/>.</summary>
    public virtual R ScaleUpper(SPxLPBase<R> lp, int col, R upper)
    {
        Debug.Assert(lp.IsScaled && col < lp.NCols && col >= 0);
        return Spx.Ldexp(upper, -lp._cols._scaleExp[col]);
    }

    /// <summary>returns scaled left hand side of row <paramref name="row"/>.</summary>
    public virtual R ScaleLhs(SPxLPBase<R> lp, int row, R lhs)
    {
        Debug.Assert(lp.IsScaled && row < lp.NRows && row >= 0);
        return Spx.Ldexp(lhs, lp._rows._scaleExp[row]);
    }

    /// <summary>returns scaled right hand side of row <paramref name="row"/>.</summary>
    public virtual R ScaleRhs(SPxLPBase<R> lp, int row, R rhs)
    {
        Debug.Assert(lp.IsScaled && row < lp.NRows && row >= 0);
        return Spx.Ldexp(rhs, lp._rows._scaleExp[row]);
    }

    /// <summary>absolute smallest column scaling factor</summary>
    public virtual R MinAbsColscale()
    {
        int[] colscaleExp = _activeCols!._scaleExp;
        R mini = Num<R>.Infinity;

        for (int i = 0; i < _activeCols._scaleExpSize; ++i)
        {
            R v = R.Abs(Spx.Ldexp(R.One, colscaleExp[i]));
            if (v < mini)
                mini = v;
        }

        return mini;
    }

    /// <summary>absolute biggest column scaling factor</summary>
    public virtual R MaxAbsColscale()
    {
        int[] colscaleExp = _activeCols!._scaleExp;
        R maxi = R.Zero;

        for (int i = 0; i < _activeCols._scaleExpSize; ++i)
        {
            R v = R.Abs(Spx.Ldexp(R.One, colscaleExp[i]));
            if (v > maxi)
                maxi = v;
        }

        return maxi;
    }

    /// <summary>absolute smallest row scaling factor</summary>
    public virtual R MinAbsRowscale()
    {
        int[] rowscaleExp = _activeRows!._scaleExp;
        int mini = int.MaxValue;

        for (int i = 0; i < _activeRows._scaleExpSize; ++i)
            if (rowscaleExp[i] < mini)
                mini = rowscaleExp[i];

        return Spx.Ldexp(R.One, mini);
    }

    /// <summary>absolute biggest row scaling factor</summary>
    public virtual R MaxAbsRowscale()
    {
        int[] rowscaleExp = _activeRows!._scaleExp;
        int maxi = int.MinValue;

        for (int i = 0; i < _activeRows._scaleExpSize; ++i)
            if (rowscaleExp[i] > maxi)
                maxi = rowscaleExp[i];

        return Spx.Ldexp(R.One, maxi);
    }

    /// <summary>maximum ratio between absolute biggest and smallest element in any column.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual R MaxColRatio(SPxLPBase<R> lp)
    {
        R pmax = R.Zero;
        R eps = Eps;

        for (int i = 0; i < lp.NCols; ++i)
        {
            SVectorBase<R> vec = lp.ColVector(i);
            R mini = Num<R>.Infinity;
            R maxi = R.Zero;

            for (int j = 0; j < vec.Size; ++j)
            {
                R x = R.Abs(vec.Value(j));

                if (Spx.IsZero(x, eps))
                    continue;

                if (x < mini)
                    mini = x;

                if (x > maxi)
                    maxi = x;
            }

            if (mini == Num<R>.Infinity)
                continue;

            R p = maxi / mini;

            if (p > pmax)
                pmax = p;
        }

        return pmax;
    }

    /// <summary>maximum ratio between absolute biggest and smallest element in any row.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public virtual R MaxRowRatio(SPxLPBase<R> lp)
    {
        R pmax = R.Zero;
        R eps = Eps;

        for (int i = 0; i < lp.NRows; ++i)
        {
            SVectorBase<R> vec = lp.RowVector(i);
            R mini = Num<R>.Infinity;
            R maxi = R.Zero;

            for (int j = 0; j < vec.Size; ++j)
            {
                R x = R.Abs(vec.Value(j));

                if (Spx.IsZero(x, eps))
                    continue;

                if (x < mini)
                    mini = x;

                if (x > maxi)
                    maxi = x;
            }

            if (mini == Num<R>.Infinity)
                continue;

            R p = maxi / mini;

            if (p > pmax)
                pmax = p;
        }

        return pmax;
    }

    /// <summary>round vector entries to power of 2 (exponents)</summary>
    public void ComputeExpVec(IReadOnlyList<R> vec, int[] vecExp)
    {
        Debug.Assert(vec.Count <= vecExp.Length);
        for (int i = 0; i < vec.Count; ++i)
        {
            Spx.Frexp(vec[i], out vecExp[i]);
            vecExp[i] -= 1;
        }
    }

    /// <summary>consistency check</summary>
    public virtual bool IsConsistent() => true;

    public override string ToString()
    {
        var sb = new StringBuilder();
        sb.Append(GetName()).Append(" scaler:\n");
        sb.Append("colscale = [ ");
        if (_activeCols != null)
            for (int ci = 0; ci < _activeCols._scaleExpSize; ++ci)
                sb.Append(_activeCols._scaleExp[ci]).Append(' ');
        sb.Append("]\n");
        sb.Append("rowscale = [ ");
        if (_activeRows != null)
            for (int ri = 0; ri < _activeRows._scaleExpSize; ++ri)
                sb.Append(_activeRows._scaleExp[ri]).Append(' ');
        sb.Append("]\n");
        return sb.ToString();
    }
}
