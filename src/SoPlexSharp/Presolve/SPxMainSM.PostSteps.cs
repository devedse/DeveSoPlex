// Port of the post-solve steps of spxmainsm.h/.hpp (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public sealed partial class SPxMainSM<R>
{
    /// <summary>Base class for postsolving operations (immutable after construction).</summary>
    private abstract class PostStep
    {
        private readonly string _name;
        /// <summary>number of cols</summary>
        private readonly int _nCols;
        /// <summary>number of rows</summary>
        private readonly int _nRows;
        private readonly Tolerances? _tolerances;

        protected PostStep(string name, Tolerances? tols, int nR = 0, int nC = 0)
        {
            _name = name;
            _nCols = nC;
            _nRows = nR;
            _tolerances = tols;
        }

        /// <summary>get name of simplifying step.</summary>
        public string GetName() => _name;

        /// <summary>executes the postsolving.</summary>
        public abstract void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal);

        /// <summary>checks the number of basic variables (debug builds only, C++ SOPLEX_CHECK_BASIS_DIM).</summary>
        [Conditional("DEBUG")]
        protected void CheckBasisDim(DataArray<VarStatus> rows, DataArray<VarStatus> cols, string code)
        {
            int numBasis = 0;

            for (int rs = 0; rs < _nRows; ++rs)
            {
                if (rows[rs] == VarStatus.Basic)
                    numBasis++;
            }

            for (int cs = 0; cs < _nCols; ++cs)
            {
                if (cols[cs] == VarStatus.Basic)
                    numBasis++;
            }

            if (numBasis != _nRows)
                throw new SPxInternalCodeException(code + " Dimension doesn't match after this step.");
        }

        protected R Feastol() => Num<R>.From(_tolerances!.FloatingPointFeastol);

        protected R Epsilon() => Num<R>.From(_tolerances!.Epsilon);
    }

    /// <summary>Postsolves row objectives.</summary>
    private sealed class RowObjPS(SPxLPBase<R> lp, int i, int j, Tolerances? tols)
        : PostStep("RowObj", tols, lp.NRows, lp.NCols)
    {
        /// <summary>row index</summary>
        private readonly int _i = i;
        /// <summary>slack column index</summary>
        private readonly int _j = j;

        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            s[_i] = s[_i] - x[_j];

            Debug.Assert(rStatus[_i] != VarStatus.Undefined);
            Debug.Assert(cStatus[_j] != VarStatus.Undefined);
            Debug.Assert(rStatus[_i] != VarStatus.Basic || cStatus[_j] != VarStatus.Basic);

            if (rStatus[_i] != VarStatus.Basic)
            {
                switch (cStatus[_j])
                {
                    case VarStatus.OnUpper:
                        rStatus[_i] = VarStatus.OnLower;
                        break;

                    case VarStatus.OnLower:
                        rStatus[_i] = VarStatus.OnUpper;
                        break;

                    default:
                        rStatus[_i] = cStatus[_j];
                        break;
                }

                // otherwise checkBasisDim() may fail
                cStatus[_j] = VarStatus.Zero;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM15");
        }
    }

    /// <summary>Postsolves unconstraint constraints.</summary>
    private sealed class FreeConstraintPS(SPxLPBase<R> lp, int i, Tolerances? tols)
        : PostStep("FreeConstraint", tols, lp.NRows, lp.NCols)
    {
        private readonly int _i = i;
        private readonly int _oldI = lp.NRows - 1;
        private readonly DSVectorBase<R> _row = new(lp.RowVector(i));
        private readonly R _rowObj = lp.RowObj(i);

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // primal:
            R slack = R.Zero;

            for (int k = 0; k < _row.Size; ++k)
                slack += _row.Value(k) * x[_row.Index(k)];

            s[_i] = slack;

            // dual:
            y[_i] = _rowObj;

            // basis:
            rStatus[_i] = VarStatus.Basic;

            CheckBasisDim(rStatus, cStatus, "XMAISM15");
        }
    }

    /// <summary>Postsolves empty constraints.</summary>
    private sealed class EmptyConstraintPS(SPxLPBase<R> lp, int i, Tolerances? tols)
        : PostStep("EmptyConstraint", tols, lp.NRows, lp.NCols)
    {
        private readonly int _i = i;
        private readonly int _oldI = lp.NRows - 1;
        private readonly R _rowObj = lp.RowObj(i);

        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // primal:
            s[_i] = R.Zero;

            // dual:
            y[_i] = _rowObj;

            // basis:
            rStatus[_i] = VarStatus.Basic;

            CheckBasisDim(rStatus, cStatus, "XMAISM16");
        }
    }

    /// <summary>Postsolves row singletons.</summary>
    private sealed class RowSingletonPS : PostStep
    {
        private readonly int _i;
        private readonly int _oldI;
        private readonly int _j;
        private readonly R _lhs;
        private readonly R _rhs;
        private readonly bool _strictLo;
        private readonly bool _strictUp;
        private readonly bool _maxSense;
        private readonly R _obj;
        private readonly DSVectorBase<R> _col;
        private readonly R _newLo;
        private readonly R _newUp;
        private readonly R _oldLo;
        private readonly R _oldUp;
        private readonly R _rowObj;

        public RowSingletonPS(SPxLPBase<R> lp, int i, int j, bool strictLo, bool strictUp, R newLo, R newUp,
            R oldLo, R oldUp, Tolerances? tols)
            : base("RowSingleton", tols, lp.NRows, lp.NCols)
        {
            _i = i;
            _oldI = lp.NRows - 1;
            _j = j;
            _lhs = lp.Lhs(i);
            _rhs = lp.Rhs(i);
            _strictLo = strictLo;
            _strictUp = strictUp;
            _maxSense = lp.SpxSense() == SPxSense.Maximize;
            _obj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _col = new DSVectorBase<R>(lp.ColVector(j));
            _newLo = newLo;
            _newUp = newUp;
            _oldLo = oldLo;
            _oldUp = oldUp;
            _rowObj = lp.RowObj(i);
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                y[_oldI] = y[_i];
                s[_oldI] = s[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            R aij = _col[_i];
            Debug.Assert(aij != R.Zero);

            // primal:
            s[_i] = aij * x[_j];

            // dual & basis:
            R val = _obj;

            for (int k = 0; k < _col.Size; ++k)
            {
                if (_col.Index(k) != _i)
                    val -= _col.Value(k) * y[_col.Index(k)];
            }

            R newLo = (aij > R.Zero) ? _lhs / aij : _rhs / aij; // implicit lhs
            R newUp = (aij > R.Zero) ? _rhs / aij : _lhs / aij; // implicit rhs
            R feastol = Feastol();

            switch (cStatus[_j])
            {
                case VarStatus.Fixed:
                    if (newLo <= _oldLo && newUp >= _oldUp)
                    {
                        // this row is totally redundant, has not changed bound of xj
                        rStatus[_i] = VarStatus.Basic;
                        y[_i] = _rowObj;
                    }
                    else if (Spx.EQrel(newLo, newUp, feastol))
                    {
                        // row is in the type  aij * xj = b
                        Debug.Assert(Spx.EQrel(newLo, x[_j], feastol));

                        if (Spx.EQrel(_oldLo, _oldUp, feastol))
                        {
                            // xj has been fixed in other row
                            rStatus[_i] = VarStatus.Basic;
                            y[_i] = _rowObj;
                        }
                        else if ((Spx.EQrel(_oldLo, x[_j], feastol) && r[_j] <= -feastol)
                                 || (Spx.EQrel(_oldUp, x[_j], feastol) && r[_j] >= feastol)
                                 || (!Spx.EQrel(_oldLo, x[_j], feastol) && !Spx.EQrel(_oldUp, x[_j], feastol)))
                        {
                            // if x_j on lower but reduced cost is negative, or x_j on upper but reduced cost is
                            // positive, or x_j not on bound: basic
                            rStatus[_i] = Spx.EQrel(_lhs, x[_j] * aij, feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                            cStatus[_j] = VarStatus.Basic;
                            y[_i] = val / aij;
                            r[_j] = R.Zero;
                        }
                        else
                        {
                            // set x_j on one of the bound
                            Debug.Assert(Spx.EQrel(_oldLo, x[_j], feastol) || Spx.EQrel(_oldUp, x[_j], feastol));

                            cStatus[_j] = Spx.EQrel(_oldLo, x[_j], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                            rStatus[_i] = VarStatus.Basic;
                            y[_i] = _rowObj;
                            r[_j] = val;
                        }
                    }
                    else if (Spx.EQrel(newLo, _oldUp, feastol))
                    {
                        // row is in the type  xj >= b/aij, try to set xj on upper
                        if (r[_j] >= feastol)
                        {
                            // the reduced cost is positive, xj should in the basic
                            Debug.Assert(Spx.EQrel(_rhs / aij, x[_j], feastol) || Spx.EQrel(_lhs / aij, x[_j], feastol));

                            rStatus[_i] = Spx.EQrel(_lhs / aij, x[_j], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                            cStatus[_j] = VarStatus.Basic;
                            y[_i] = val / aij;
                            r[_j] = R.Zero;
                        }
                        else
                        {
                            Debug.Assert(Spx.EQrel(_oldUp, x[_j], feastol));

                            cStatus[_j] = VarStatus.OnUpper;
                            rStatus[_i] = VarStatus.Basic;
                            y[_i] = _rowObj;
                            r[_j] = val;
                        }
                    }
                    else if (Spx.EQrel(newUp, _oldLo, feastol))
                    {
                        // row is in the type  xj <= b/aij, try to set xj on lower
                        if (r[_j] <= -feastol)
                        {
                            // the reduced cost is negative, xj should in the basic
                            Debug.Assert(Spx.EQrel(_rhs / aij, x[_j], feastol) || Spx.EQrel(_lhs / aij, x[_j], feastol));

                            rStatus[_i] = Spx.EQrel(_lhs / aij, x[_j], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                            cStatus[_j] = VarStatus.Basic;
                            y[_i] = val / aij;
                            r[_j] = R.Zero;
                        }
                        else
                        {
                            Debug.Assert(Spx.EQrel(_oldLo, x[_j], feastol));

                            cStatus[_j] = VarStatus.OnLower;
                            rStatus[_i] = VarStatus.Basic;
                            y[_i] = _rowObj;
                            r[_j] = val;
                        }
                    }
                    else
                    {
                        // the variable is set to FIXED by other constraints, i.e., this singleton row is redundant
                        rStatus[_i] = VarStatus.Basic;
                        y[_i] = _rowObj;
                    }

                    break;

                case VarStatus.Basic:
                    rStatus[_i] = VarStatus.Basic;
                    y[_i] = _rowObj;
                    r[_j] = R.Zero;
                    break;

                case VarStatus.OnLower:
                    if (Spx.EQrel(_oldLo, x[_j], feastol)) // xj may stay on lower
                    {
                        rStatus[_i] = VarStatus.Basic;
                        y[_i] = _rowObj;
                        r[_j] = val;
                    }
                    else // if reduced costs are negative or old lower bound not equal to xj, we need to change xj into the basis
                    {
                        Debug.Assert(!isOptimal || Spx.EQrel(_rhs / aij, x[_j], feastol) || Spx.EQrel(_lhs / aij, x[_j], feastol));

                        cStatus[_j] = VarStatus.Basic;
                        rStatus[_i] = Spx.EQrel(_lhs / aij, x[_j], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                        y[_i] = val / aij;
                        r[_j] = R.Zero;
                    }

                    break;

                case VarStatus.OnUpper:
                    if (Spx.EQrel(_oldUp, x[_j], feastol)) // xj may stay on upper
                    {
                        rStatus[_i] = VarStatus.Basic;
                        y[_i] = _rowObj;
                        r[_j] = val;
                    }
                    else // if reduced costs are positive or old upper bound not equal to xj, we need to change xj into the basis
                    {
                        Debug.Assert(!isOptimal || Spx.EQrel(_rhs / aij, x[_j], feastol) || Spx.EQrel(_lhs / aij, x[_j], feastol));

                        cStatus[_j] = VarStatus.Basic;
                        rStatus[_i] = Spx.EQrel(_lhs / aij, x[_j], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;
                        y[_i] = val / aij;
                        r[_j] = R.Zero;
                    }

                    break;

                case VarStatus.Zero:
                    rStatus[_i] = VarStatus.Basic;
                    y[_i] = _rowObj;
                    r[_j] = val;
                    break;

                default:
                    break;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM17");
        }
    }

    /// <summary>Postsolves forcing constraints.</summary>
    private sealed class ForceConstraintPS : PostStep
    {
        private readonly int _i;
        private readonly int _oldI;
        /// <summary>lhs or rhs, depending on m_lhsFixed</summary>
        private readonly R _lRhs;
        private readonly DSVectorBase<R> _row;
        private readonly R[] _objs;
        private readonly bool[] _fixed;
        private readonly DSVectorBase<R>[] _cols;
        private readonly bool _lhsFixed;
        private readonly bool _maxSense;
        private readonly R[] _oldLowers;
        private readonly R[] _oldUppers;
        private readonly R _lhs;
        private readonly R _rhs;
        private readonly R _rowobj;

        public ForceConstraintPS(SPxLPBase<R> lp, int i, bool lhsFixed, DataArray<bool> fixCols, DataArray<R> lo,
            DataArray<R> up, Tolerances? tols)
            : base("ForceConstraint", tols, lp.NRows, lp.NCols)
        {
            _i = i;
            _oldI = lp.NRows - 1;
            _lRhs = lhsFixed ? lp.Lhs(i) : lp.Rhs(i);
            _row = new DSVectorBase<R>(lp.RowVector(i));
            _objs = new R[lp.RowVector(i).Size];
            _fixed = fixCols.AsSpan().ToArray();
            _cols = new DSVectorBase<R>[lp.RowVector(i).Size];
            _lhsFixed = lhsFixed;
            _maxSense = lp.SpxSense() == SPxSense.Maximize;
            _oldLowers = lo.AsSpan().ToArray();
            _oldUppers = up.AsSpan().ToArray();
            _lhs = lp.Lhs(i);
            _rhs = lp.Rhs(i);
            _rowobj = lp.RowObj(i);

            for (int k = 0; k < _row.Size; ++k)
            {
                _objs[k] = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(_row.Index(k)) : -lp.Obj(_row.Index(k));
                _cols[k] = new DSVectorBase<R>(lp.ColVector(_row.Index(k)));
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // primal:
            s[_i] = _lRhs;

            // basis:
            int cBasisCandidate = -1;
            R maxViolation = Num<R>.MinusOne;
            int basK = -1;
            R feastol = Feastol();

            for (int k = 0; k < _row.Size; ++k)
            {
                int cIdx = _row.Index(k);
                R aij = _row.Value(k);
                R oldLo = _oldLowers[k];
                R oldUp = _oldUppers[k];

                switch (cStatus[cIdx])
                {
                    case VarStatus.Fixed:
                        if (_fixed[k])
                        {
                            Debug.Assert(Spx.EQrel(oldLo, x[cIdx], feastol) || Spx.EQrel(oldUp, x[cIdx], feastol));

                            R violation = R.Abs(r[cIdx] / aij);

                            cStatus[cIdx] = Spx.EQrel(oldLo, x[cIdx], feastol) ? VarStatus.OnLower : VarStatus.OnUpper;

                            if (violation > maxViolation && ((Spx.EQrel(oldLo, x[cIdx], feastol) && r[cIdx] < -feastol)
                                                              || (Spx.EQrel(oldUp, x[cIdx], feastol) && r[cIdx] > feastol)))
                            {
                                maxViolation = violation;
                                cBasisCandidate = cIdx;
                                basK = k;
                            }
                        } // do nothing, if the old bounds are equal, i.e. variable has been not fixed in this row

                        break;

                    default:
                        break;
                }
            }

            // dual and basis :
            if (cBasisCandidate >= 0) // one of the variable in the row should in the basis
            {
                Debug.Assert(Spx.EQrel(_lRhs, _rhs, feastol) || Spx.EQrel(_lRhs, _lhs, feastol));
                Debug.Assert(basK >= 0);
                Debug.Assert(cBasisCandidate == _row.Index(basK));

                cStatus[cBasisCandidate] = VarStatus.Basic;
                rStatus[_i] = Spx.EQrel(_lRhs, _lhs, feastol) ? VarStatus.OnLower : VarStatus.OnUpper;

                R aij = _row.Value(basK);
                R multiplier = r[cBasisCandidate] / aij;
                r[cBasisCandidate] = R.Zero;

                for (int k = 0; k < _row.Size; ++k) // update the reduced cost
                {
                    if (k == basK)
                        continue;

                    r[_row.Index(k)] -= _row.Value(k) * multiplier;
                }

                // compute the value of new dual variable (because we have a new row)
                R val = _objs[basK];
                DSVectorBase<R> basisCol = _cols[basK];

                for (int k = 0; k < basisCol.Size; ++k)
                {
                    if (basisCol.Index(k) != _i)
                        val -= basisCol.Value(k) * y[basisCol.Index(k)];
                }

                y[_i] = val / aij;
            }
            else // slack in the basis
            {
                rStatus[_i] = VarStatus.Basic;
                y[_i] = _rowobj;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM18");
        }
    }

    /// <summary>Postsolves variable fixing.</summary>
    private sealed class FixVariablePS : PostStep
    {
        private readonly int _j;
        private readonly int _oldJ;
        private readonly R _val;
        private readonly R _obj;
        private readonly R _lower;
        private readonly R _upper;
        /// <summary>does the index mapping have to be updated in postsolving?</summary>
        private readonly bool _correctIdx;
        private readonly DSVectorBase<R> _col;

        public FixVariablePS(SPxLPBase<R> lp, SPxMainSM<R> simplifier, int j, R val, Tolerances? tols,
            bool correctIdx = true)
            : base("FixVariable", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _oldJ = lp.NCols - 1;
            _val = val;
            _obj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _lower = lp.Lower(j);
            _upper = lp.Upper(j);
            _correctIdx = correctIdx;
            _col = new DSVectorBase<R>(lp.ColVector(j));
            simplifier.AddObjoffset(_val * lp.Obj(_j));
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // update the index mapping; if m_correctIdx is false, we assume that this has happened already
            if (_correctIdx)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            // primal:
            x[_j] = _val;

            for (int k = 0; k < _col.Size; ++k)
                s[_col.Index(k)] += _col.Value(k) * x[_j];

            // dual:
            R val = _obj;

            for (int k = 0; k < _col.Size; ++k)
                val -= _col.Value(k) * y[_col.Index(k)];

            r[_j] = val;

            // basis:
            if (_lower == _upper)
            {
                Debug.Assert(Spx.EQrel(_lower, _val, Epsilon()));

                cStatus[_j] = VarStatus.Fixed;
            }
            else
            {
                R eps = Epsilon();
                Debug.Assert(Spx.EQrel(_val, _lower, eps) || Spx.EQrel(_val, _upper, eps) || _val == R.Zero);

                cStatus[_j] = Spx.EQrel(_val, _lower, eps) ? VarStatus.OnLower
                    : (Spx.EQrel(_val, _upper, eps) ? VarStatus.OnUpper : VarStatus.Zero);
            }

            if (_correctIdx)
                CheckBasisDim(rStatus, cStatus, "XMAISM19");
        }
    }

    /// <summary>Postsolves variable bound fixing.</summary>
    private sealed class FixBoundsPS : PostStep
    {
        private readonly int _j;
        private readonly VarStatus _status;

        public FixBoundsPS(SPxLPBase<R> lp, int j, R val, Tolerances? tols)
            : base("FixBounds", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            R feastol = Feastol();

            if (Spx.EQrel(lp.Lower(j), lp.Upper(j), feastol))
                _status = VarStatus.Fixed;
            else if (Spx.EQrel(val, lp.Lower(j), feastol))
                _status = VarStatus.OnLower;
            else if (Spx.EQrel(val, lp.Upper(j), feastol))
                _status = VarStatus.OnUpper;
            else if (lp.Lower(j) <= Num<R>.MinusInfinity && lp.Upper(j) >= Num<R>.Infinity)
                _status = VarStatus.Zero;
            else
                throw new SPxInternalCodeException("XMAISM14 This should never happen.");
        }

        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // basis:
            cStatus[_j] = _status;
        }
    }

    /// <summary>Postsolves the case when constraints are removed due to a variable with zero objective that is
    /// free in one direction.</summary>
    private sealed class FreeZeroObjVariablePS : PostStep
    {
        private readonly int _j;
        private readonly int _oldJ;
        private readonly int _oldI;
        private readonly R _bnd;
        private readonly DSVectorBase<R> _col;
        private readonly DSVectorBase<R> _lRhs;
        private readonly DSVectorBase<R> _rowObj;
        private readonly DSVectorBase<R>[] _rows;
        private readonly bool _loFree;

        public FreeZeroObjVariablePS(SPxLPBase<R> lp, int j, bool loFree, DSVectorBase<R> colIdxSorted, Tolerances? tols)
            : base("FreeZeroObjVariable", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _oldJ = lp.NCols - 1;
            _oldI = lp.NRows - 1;
            _bnd = loFree ? lp.Upper(j) : lp.Lower(j);
            _col = new DSVectorBase<R>(colIdxSorted);
            _lRhs = new DSVectorBase<R>(lp.ColVector(j).Size);
            _rowObj = new DSVectorBase<R>(lp.ColVector(j).Size);
            _rows = new DSVectorBase<R>[lp.ColVector(j).Size];
            _loFree = loFree;

            for (int k = 0; k < _col.Size; ++k)
            {
                int r = _col.Index(k);

                if ((_loFree && _col.Value(k) > R.Zero) || (!_loFree && _col.Value(k) < R.Zero))
                    _lRhs.Add(k, lp.Rhs(r));
                else
                    _lRhs.Add(k, lp.Lhs(r));

                _rows[k] = new DSVectorBase<R>(lp.RowVector(r));
                _rowObj.Add(k, lp.RowObj(r));
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the column and corresponding rows:
            if (_j != _oldJ)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            int rIdx = _oldI - _col.Size + 1;

            for (int k = 0; k < _col.Size; ++k)
            {
                int rIdxNew = _col.Index(k);
                s[rIdx] = s[rIdxNew];
                y[rIdx] = y[rIdxNew];
                rStatus[rIdx] = rStatus[rIdxNew];
                rIdx++;
            }

            // primal:
            int domIdx = -1;
            var slack = new DSVectorBase<R>(_col.Size);
            R eps = Epsilon();

            if (_loFree)
            {
                R minRowUp = Num<R>.Infinity;

                for (int k = 0; k < _rows.Length; ++k)
                {
                    R val = R.Zero;
                    SVectorBase<R> row = _rows[k];

                    for (int l = 0; l < row.Size; ++l)
                    {
                        if (row.Index(l) != _j)
                            val += row.Value(l) * x[row.Index(l)];
                    }

                    R scale = Spx.MaxAbs(_lRhs[k], val);

                    if (scale < R.One)
                        scale = R.One;

                    R z = (_lRhs[k] / scale) - (val / scale);

                    if (Spx.IsZero(z, eps))
                        z = R.Zero;

                    R up = z * scale / row[_j];
                    slack.Add(k, val);

                    if (up < minRowUp)
                    {
                        minRowUp = up;
                        domIdx = k;
                    }
                }

                if (_bnd < minRowUp)
                {
                    x[_j] = _bnd;
                    domIdx = -1;
                }
                else
                    x[_j] = minRowUp;
            }
            else
            {
                R maxRowLo = Num<R>.MinusInfinity;

                for (int k = 0; k < _rows.Length; ++k)
                {
                    R val = R.Zero;
                    SVectorBase<R> row = _rows[k];

                    for (int l = 0; l < row.Size; ++l)
                    {
                        if (row.Index(l) != _j)
                            val += row.Value(l) * x[row.Index(l)];
                    }

                    R scale = Spx.MaxAbs(_lRhs[k], val);

                    if (scale < R.One)
                        scale = R.One;

                    R z = (_lRhs[k] / scale) - (val / scale);

                    if (Spx.IsZero(z, eps))
                        z = R.Zero;

                    R lo = z * scale / row[_j];
                    slack.Add(k, val);

                    if (lo > maxRowLo)
                    {
                        maxRowLo = lo;
                        domIdx = k;
                    }
                }

                if (_bnd > maxRowLo)
                {
                    x[_j] = _bnd;
                    domIdx = -1;
                }
                else
                    x[_j] = maxRowLo;
            }

            for (int k = 0; k < _col.Size; ++k)
                s[_col.Index(k)] = slack[k] + _col.Value(k) * x[_j];

            // dual:
            r[_j] = R.Zero;

            for (int k = 0; k < _col.Size; ++k)
            {
                int idx = _col.Index(k);
                // C++ looks up m_rowObj by the row index although it is keyed by position (upstream quirk)
                y[idx] = _rowObj[idx];
            }

            // basis:
            for (int k = 0; k < _col.Size; ++k)
            {
                if (k != domIdx)
                    rStatus[_col.Index(k)] = VarStatus.Basic;
                else
                {
                    cStatus[_j] = VarStatus.Basic;

                    if (_loFree)
                        rStatus[_col.Index(k)] = (_col.Value(k) > R.Zero) ? VarStatus.OnUpper : VarStatus.OnLower;
                    else
                        rStatus[_col.Index(k)] = (_col.Value(k) > R.Zero) ? VarStatus.OnLower : VarStatus.OnUpper;
                }
            }

            if (domIdx == -1)
            {
                if (_loFree)
                    cStatus[_j] = VarStatus.OnUpper;
                else
                    cStatus[_j] = VarStatus.OnLower;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM20");
        }
    }

    /// <summary>Postsolves column singletons with zero objective.</summary>
    private sealed class ZeroObjColSingletonPS : PostStep
    {
        private readonly int _j;
        private readonly int _i;
        private readonly int _oldJ;
        private readonly R _lhs;
        private readonly R _rhs;
        private readonly R _lower;
        private readonly R _upper;
        private readonly DSVectorBase<R> _row;

        public ZeroObjColSingletonPS(SPxLPBase<R> lp, int j, int i, Tolerances? tols)
            : base("ZeroObjColSingleton", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _i = i;
            _oldJ = lp.NCols - 1;
            _lhs = lp.Lhs(i);
            _rhs = lp.Rhs(i);
            _lower = lp.Lower(j);
            _upper = lp.Upper(j);
            _row = new DSVectorBase<R>(lp.RowVector(i));
        }

        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the column and corresponding rows:
            if (_j != _oldJ)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            // primal & basis:
            R aij = _row[_j];
            R eps = Epsilon();
            R feastol = Feastol();

            if (Spx.IsZero(s[_i], Num<R>.From(1e-6)))
                s[_i] = R.Zero;
            else if (s[_i] >= Num<R>.Infinity)
                // this is a fix for a highly ill conditioned instance that is "solved" in presolving (ilaser0 from MINLP, mittelmann)
                throw new SPxException("Simplifier: infinite activities - aborting unsimplification");

            R scale1 = Spx.MaxAbs(_lhs, s[_i]);
            R scale2 = Spx.MaxAbs(_rhs, s[_i]);

            if (scale1 < R.One)
                scale1 = R.One;

            if (scale2 < R.One)
                scale2 = R.One;

            R z1 = (_lhs / scale1) - (s[_i] / scale1);
            R z2 = (_rhs / scale2) - (s[_i] / scale2);

            if (Spx.IsZero(z1, eps))
                z1 = R.Zero;

            if (Spx.IsZero(z2, eps))
                z2 = R.Zero;

            R lo = (aij > R.Zero) ? z1 * scale1 / aij : z2 * scale2 / aij;
            R up = (aij > R.Zero) ? z2 * scale2 / aij : z1 * scale1 / aij;

            if (Spx.IsZero(lo, feastol))
                lo = R.Zero;

            if (Spx.IsZero(up, feastol))
                up = R.Zero;

            Debug.Assert(Spx.LErel(lo, up, eps));

            if (rStatus[_i] == VarStatus.OnLower)
            {
                if (_lower <= Num<R>.MinusInfinity && _upper >= Num<R>.Infinity)
                {
                    x[_j] = R.Zero;
                    cStatus[_j] = VarStatus.Zero;
                }
                else if (_lower == _upper)
                {
                    x[_j] = _lower;
                    cStatus[_j] = VarStatus.Fixed;
                }
                else if (aij > R.Zero)
                {
                    x[_j] = _upper;
                    cStatus[_j] = VarStatus.OnUpper;
                }
                else if (aij < R.Zero)
                {
                    x[_j] = _lower;
                    cStatus[_j] = VarStatus.OnLower;
                }
                else
                    throw new SPxInternalCodeException("XMAISM01 This should never happen.");
            }
            else if (rStatus[_i] == VarStatus.OnUpper)
            {
                if (_lower <= Num<R>.MinusInfinity && _upper >= Num<R>.Infinity)
                {
                    x[_j] = R.Zero;
                    cStatus[_j] = VarStatus.Zero;
                }
                else if (_lower == _upper)
                {
                    x[_j] = _lower;
                    cStatus[_j] = VarStatus.Fixed;
                }
                else if (aij > R.Zero)
                {
                    x[_j] = _lower;
                    cStatus[_j] = VarStatus.OnLower;
                }
                else if (aij < R.Zero)
                {
                    x[_j] = _upper;
                    cStatus[_j] = VarStatus.OnUpper;
                }
                else
                    throw new SPxInternalCodeException("XMAISM02 This should never happen.");
            }
            else if (rStatus[_i] == VarStatus.Fixed)
            {
                if (_lower <= Num<R>.MinusInfinity && _upper >= Num<R>.Infinity)
                {
                    x[_j] = R.Zero;
                    cStatus[_j] = VarStatus.Zero;
                }
                else
                {
                    Debug.Assert(Spx.EQrel(_lower, _upper, feastol));

                    x[_j] = (_lower + _upper) / Num<R>.From(2.0);
                    cStatus[_j] = VarStatus.Fixed;
                }
            }
            else if (rStatus[_i] == VarStatus.Basic)
            {
                if (Spx.GErel(_lower, lo, feastol) && _lower > Num<R>.MinusInfinity)
                {
                    x[_j] = _lower;
                    cStatus[_j] = (_lower == _upper) ? VarStatus.Fixed : VarStatus.OnLower;
                }
                else if (Spx.LErel(_upper, up, feastol) && _upper < Num<R>.Infinity)
                {
                    x[_j] = _upper;
                    cStatus[_j] = (_lower == _upper) ? VarStatus.Fixed : VarStatus.OnUpper;
                }
                else if (lo > Num<R>.MinusInfinity)
                {
                    // make m_i non-basic and m_j basic
                    x[_j] = lo;
                    cStatus[_j] = VarStatus.Basic;
                    rStatus[_i] = aij > R.Zero ? VarStatus.OnLower : VarStatus.OnUpper;
                }
                else if (up < Num<R>.Infinity)
                {
                    // make m_i non-basic and m_j basic
                    x[_j] = up;
                    cStatus[_j] = VarStatus.Basic;
                    rStatus[_i] = aij > R.Zero ? VarStatus.OnUpper : VarStatus.OnLower;
                }
                else
                    throw new SPxInternalCodeException("XMAISM03 This should never happen.");
            }
            else
                throw new SPxInternalCodeException("XMAISM04 This should never happen.");

            s[_i] += aij * x[_j];

            // dual:
            r[_j] = Num<R>.MinusOne * aij * y[_i];

            Debug.Assert(!isOptimal || (cStatus[_j] != VarStatus.Basic || Spx.IsZero(r[_j], feastol)));

            CheckBasisDim(rStatus, cStatus, "XMAISM21");
        }
    }

    /// <summary>Postsolves free column singletons.</summary>
    private sealed class FreeColSingletonPS : PostStep
    {
        private readonly int _j;
        private readonly int _i;
        private readonly int _oldJ;
        private readonly int _oldI;
        private readonly R _obj;
        private readonly R _lRhs;
        private readonly bool _onLhs;
        private readonly bool _eqCons;
        private readonly DSVectorBase<R> _row;

        public FreeColSingletonPS(SPxLPBase<R> lp, SPxMainSM<R> simplifier, int j, int i, R slackVal, Tolerances? tols)
            : base("FreeColSingleton", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _i = i;
            _oldJ = lp.NCols - 1;
            _oldI = lp.NRows - 1;
            _obj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _lRhs = slackVal;
            _onLhs = Spx.EQ(slackVal, lp.Lhs(i), Epsilon());
            _eqCons = Spx.EQ(lp.Lhs(i), lp.Rhs(i), Epsilon());
            _row = new DSVectorBase<R>(lp.RowVector(i));
            Debug.Assert(_row[_j] != R.Zero);
            simplifier.AddObjoffset(_lRhs * (lp.Obj(_j) / _row[_j]));
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // correcting the change of idx by deletion of the column:
            if (_j != _oldJ)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            // primal:
            R val = R.Zero;
            R aij = _row[_j];

            for (int k = 0; k < _row.Size; ++k)
            {
                if (_row.Index(k) != _j)
                    val += _row.Value(k) * x[_row.Index(k)];
            }

            R scale = Spx.MaxAbs(_lRhs, val);

            if (scale < R.One)
                scale = R.One;

            R z = (_lRhs / scale) - (val / scale);

            if (Spx.IsZero(z, Epsilon()))
                z = R.Zero;

            x[_j] = z * scale / aij;
            s[_i] = _lRhs;

            // dual:
            y[_i] = _obj / aij;
            r[_j] = R.Zero;

            // basis:
            cStatus[_j] = VarStatus.Basic;

            if (_eqCons)
                rStatus[_i] = VarStatus.Fixed;
            else if (_onLhs)
                rStatus[_i] = VarStatus.OnLower;
            else
                rStatus[_i] = VarStatus.OnUpper;

            CheckBasisDim(rStatus, cStatus, "XMAISM22");
        }
    }

    /// <summary>Postsolves doubleton equations combined with a column singleton.</summary>
    private sealed class DoubletonEquationPS : PostStep
    {
        private readonly int _j;
        private readonly int _k;
        private readonly int _i;
        private readonly bool _maxSense;
        private readonly bool _jFixed;
        private readonly R _jObj;
        private readonly R _kObj;
        private readonly R _aij;
        private readonly bool _strictLo;
        private readonly bool _strictUp;
        private readonly R _newLo;
        private readonly R _newUp;
        private readonly R _oldLo;
        private readonly R _oldUp;
        private readonly R _loJ;
        private readonly R _upJ;
        private readonly R _lhs;
        private readonly R _rhs;
        private readonly DSVectorBase<R> _col;

        public DoubletonEquationPS(SPxLPBase<R> lp, int j, int k, int i, R oldLo, R oldUp, Tolerances? tols)
            : base("DoubletonEquation", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _k = k;
            _i = i;
            _maxSense = lp.SpxSense() == SPxSense.Maximize;
            _jFixed = Spx.EQ(lp.Lower(j), lp.Upper(j), Epsilon());
            _jObj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _kObj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(k) : -lp.Obj(k);
            _aij = lp.ColVector(j).Value(0);
            _strictLo = lp.Lower(k) > oldLo;
            _strictUp = lp.Upper(k) < oldUp;
            _newLo = lp.Lower(k);
            _newUp = lp.Upper(k);
            _oldLo = oldLo;
            _oldUp = oldUp;
            _loJ = lp.Lower(j);
            _upJ = lp.Upper(j);
            _lhs = lp.Lhs(i);
            _rhs = lp.Rhs(i);
            _col = new DSVectorBase<R>(lp.ColVector(k));
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // dual:
            if ((cStatus[_k] != VarStatus.Basic) &&
                ((cStatus[_k] == VarStatus.OnLower && _strictLo) ||
                 (cStatus[_k] == VarStatus.OnUpper && _strictUp) ||
                 (cStatus[_k] == VarStatus.Fixed &&
                  ((_maxSense && ((r[_j] > R.Zero && _strictUp) || (r[_j] < R.Zero && _strictLo))) ||
                   (!_maxSense && ((r[_j] > R.Zero && _strictLo) || (r[_j] < R.Zero && _strictUp)))))))
            {
                R val = _kObj;
                R aik = _col[_i];

                for (int kk = 0; kk < _col.Size; ++kk)
                {
                    if (_col.Index(kk) != _i)
                        val -= _col.Value(kk) * y[_col.Index(kk)];
                }

                y[_i] = val / aik;
                r[_k] = R.Zero;

                r[_j] = _jObj - val * _aij / aik;

                R eps = Epsilon();

                // basis:
                if (_jFixed)
                    cStatus[_j] = VarStatus.Fixed;
                else
                {
                    if (Spx.GT(r[_j], R.Zero, eps) || (Spx.IsZero(r[_j], eps) && Spx.EQ(x[_j], _loJ, eps)))
                        cStatus[_j] = VarStatus.OnLower;
                    else
                        cStatus[_j] = VarStatus.OnUpper;
                }

                cStatus[_k] = VarStatus.Basic;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM23");
        }
    }

    /// <summary>Postsolves duplicated rows.</summary>
    private sealed class DuplicateRowsPS : PostStep
    {
        private readonly int _i;
        private readonly R _iRowObj;
        private readonly int _maxLhsIdx;
        private readonly int _minRhsIdx;
        private readonly bool _maxSense;
        private readonly bool _isFirst;
        private readonly bool _isLast;
        private readonly bool _fixed;
        private readonly int _nCols;
        private readonly DSVectorBase<R> _scale;
        private readonly DSVectorBase<R> _rowObj;
        private readonly int[] _rIdxLocalOld;
        private readonly int[] _perm;
        private readonly bool[] _isLhsEqualRhs;

        public DuplicateRowsPS(SPxLPBase<R> lp, int i, int maxLhsIdx, int minRhsIdx, DSVectorBase<R> dupRows,
            DataArray<R> scale, DataArray<int> perm, DataArray<bool> isLhsEqualRhs, bool isTheLast, bool isFixedRow,
            Tolerances? tols, bool isFirst = false)
            : base("DuplicateRows", tols, lp.NRows, lp.NCols)
        {
            _i = i;
            _iRowObj = lp.RowObj(i);
            _maxLhsIdx = (maxLhsIdx == -1) ? -1 : maxLhsIdx;
            _minRhsIdx = (minRhsIdx == -1) ? -1 : minRhsIdx;
            _maxSense = lp.SpxSense() == SPxSense.Maximize;
            _isFirst = isFirst;
            _isLast = isTheLast;
            _fixed = isFixedRow;
            _nCols = lp.NCols;
            _scale = new DSVectorBase<R>(dupRows.Size);
            _rowObj = new DSVectorBase<R>(dupRows.Size);
            _rIdxLocalOld = new int[dupRows.Size];
            _perm = perm.AsSpan().ToArray();
            _isLhsEqualRhs = isLhsEqualRhs.AsSpan().ToArray();

            R rowScale = scale[i];

            for (int k = 0; k < dupRows.Size; ++k)
            {
                _scale.Add(dupRows.Index(k), rowScale / scale[dupRows.Index(k)]);
                _rowObj.Add(dupRows.Index(k), lp.RowObj(dupRows.Index(k)));
                _rIdxLocalOld[k] = dupRows.Index(k);
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the duplicated rows:
            if (_isLast)
            {
                for (int i = _perm.Length - 1; i >= 0; --i)
                {
                    if (_perm[i] >= 0)
                    {
                        int rIdxNew = _perm[i];
                        int rIdx = i;
                        s[rIdx] = s[rIdxNew];
                        y[rIdx] = y[rIdxNew];
                        rStatus[rIdx] = rStatus[rIdxNew];
                    }
                }
            }

            // primal:
            for (int k = 0; k < _scale.Size; ++k)
            {
                if (_scale.Index(k) != _i)
                    s[_scale.Index(k)] = s[_i] / _scale.Value(k);
            }

            // dual & basis:
            bool haveSetBasis = false;

            for (int k = 0; k < _scale.Size; ++k)
            {
                int i = _scale.Index(k);

                if (rStatus[_i] == VarStatus.Basic || (haveSetBasis && i != _i))
                // if the row with tightest lower and upper bound in the basic, every duplicate row should in basic
                // or basis status of row m_i has been set, this row should be in basis
                {
                    y[i] = _rowObj.Value(k);
                    rStatus[i] = VarStatus.Basic;
                    continue;
                }

                if (rStatus[_i] == VarStatus.Fixed && (i == _maxLhsIdx || i == _minRhsIdx))
                {
                    // this row leads to the tightest lower or upper bound, slack should not be in the basis
                    y[i] = y[_i] * _scale.Value(k);
                    y[_i] = _iRowObj;

                    if (_isLhsEqualRhs[k])
                    {
                        rStatus[i] = VarStatus.Fixed;
                    }
                    else if (i == _maxLhsIdx)
                    {
                        rStatus[i] = _scale.Value(k) * _scale.Value(0) > R.Zero ? VarStatus.OnLower : VarStatus.OnUpper;
                    }
                    else
                    {
                        Debug.Assert(i == _minRhsIdx);

                        rStatus[i] = _scale.Value(k) * _scale.Value(0) > R.Zero ? VarStatus.OnUpper : VarStatus.OnLower;
                    }

                    if (i != _i)
                        rStatus[_i] = VarStatus.Basic;

                    haveSetBasis = true;
                }
                else if (i == _maxLhsIdx && rStatus[_i] == VarStatus.OnLower)
                {
                    // this row leads to the tightest lower bound, slack should not be in the basis
                    y[i] = y[_i] * _scale.Value(k);
                    y[_i] = _iRowObj;

                    rStatus[i] = _scale.Value(k) * _scale.Value(0) > R.Zero ? VarStatus.OnLower : VarStatus.OnUpper;

                    if (i != _i)
                        rStatus[_i] = VarStatus.Basic;

                    haveSetBasis = true;
                }
                else if (i == _minRhsIdx && rStatus[_i] == VarStatus.OnUpper)
                {
                    // this row leads to the tightest upper bound, slack should not be in the basis
                    y[i] = y[_i] * _scale.Value(k);
                    y[_i] = _iRowObj;

                    rStatus[i] = _scale.Value(k) * _scale.Value(0) > R.Zero ? VarStatus.OnUpper : VarStatus.OnLower;

                    if (i != _i)
                        rStatus[_i] = VarStatus.Basic;

                    haveSetBasis = true;
                }
                else if (i != _i)
                {
                    // this row does not lead to the tightest lower or upper bound, slack should be in the basis
                    y[i] = _rowObj.Value(k);
                    rStatus[i] = VarStatus.Basic;
                }
            }

            if (_isFirst)
                CheckBasisDim(rStatus, cStatus, "XMAISM24");

            // nothing to do for the reduced cost values
        }
    }

    /// <summary>Postsolves duplicated columns.</summary>
    private sealed class DuplicateColsPS : PostStep
    {
        private readonly int _j;
        private readonly int _k;
        private readonly R _loJ;
        private readonly R _upJ;
        private readonly R _loK;
        private readonly R _upK;
        private readonly R _scale;
        private readonly bool _isFirst;
        private readonly bool _isLast;
        private readonly int[] _perm;

        public DuplicateColsPS(SPxLPBase<R> lp, int j, int k, R scale, DataArray<int> perm, Tolerances? tols,
            bool isFirst = false, bool isTheLast = false)
            : base("DuplicateCols", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _k = k;
            _loJ = lp.Lower(j);
            _upJ = lp.Upper(j);
            _loK = lp.Lower(k);
            _upK = lp.Upper(k);
            _scale = scale;
            _isFirst = isFirst;
            _isLast = isTheLast;
            _perm = perm.AsSpan().ToArray();
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            if (_isFirst)
            {
                CheckBasisDim(rStatus, cStatus, "XMAISM25");
                return;
            }

            // correcting the change of idx by deletion of the columns:
            if (_isLast)
            {
                for (int i = _perm.Length - 1; i >= 0; --i)
                {
                    if (_perm[i] >= 0)
                    {
                        int cIdxNew = _perm[i];
                        int cIdx = i;
                        x[cIdx] = x[cIdxNew];
                        r[cIdx] = r[cIdxNew];
                        cStatus[cIdx] = cStatus[cIdxNew];
                    }
                }

                return;
            }

            R eps = Epsilon();

            // primal & basis:
            if (cStatus[_k] == VarStatus.OnLower)
            {
                x[_k] = _loK;

                if (_scale > R.Zero)
                {
                    x[_j] = _loJ;
                    cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                }
                else
                {
                    x[_j] = _upJ;
                    cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                }
            }
            else if (cStatus[_k] == VarStatus.OnUpper)
            {
                x[_k] = _upK;

                if (_scale > R.Zero)
                {
                    x[_j] = _upJ;
                    cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                }
                else
                {
                    x[_j] = _loJ;
                    cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                }
            }
            else if (cStatus[_k] == VarStatus.Fixed)
            {
                // => x[m_k] and x[m_j] are also fixed before the corresponding preprocessing step
                x[_j] = _loJ;
                cStatus[_j] = VarStatus.Fixed;
            }
            else if (cStatus[_k] == VarStatus.Zero)
            {
                /* we only aggregate duplicate columns if 0 is contained in their bounds, so we can handle this case properly */
                Debug.Assert(Spx.IsZero(x[_k], eps));
                Debug.Assert(Spx.LErel(_loJ, R.Zero, eps));
                Debug.Assert(Spx.GErel(_upJ, R.Zero, eps));
                Debug.Assert(Spx.LErel(_loK, R.Zero, eps));
                Debug.Assert(Spx.GErel(_upK, R.Zero, eps));

                if (Spx.IsZero(_loK, eps) && Spx.IsZero(_upK, eps) && _loK == _upK)
                    cStatus[_k] = VarStatus.Fixed;
                else if (Spx.IsZero(_loK, eps))
                    cStatus[_k] = VarStatus.OnLower;
                else if (Spx.IsZero(_upK, eps))
                    cStatus[_k] = VarStatus.OnUpper;
                else if (Spx.LErel(_loK, R.Zero, eps) && Spx.GErel(_upK, R.Zero, eps))
                    cStatus[_k] = VarStatus.Zero;
                else
                    throw new SPxInternalCodeException("XMAISM05 This should never happen.");

                x[_j] = R.Zero;

                if (Spx.IsZero(_loJ, eps) && Spx.IsZero(_upJ, eps) && _loJ == _upJ)
                    cStatus[_j] = VarStatus.Fixed;
                else if (Spx.IsZero(_loJ, eps))
                    cStatus[_j] = VarStatus.OnLower;
                else if (Spx.IsZero(_upJ, eps))
                    cStatus[_j] = VarStatus.OnUpper;
                else if (Spx.LErel(_loJ, R.Zero, eps) && Spx.GErel(_upJ, R.Zero, eps))
                    cStatus[_j] = VarStatus.Zero;
                else
                    throw new SPxInternalCodeException("XMAISM06 This should never happen.");
            }
            else if (cStatus[_k] == VarStatus.Basic)
            {
                R scale1 = Spx.MaxAbs(x[_k], _loK);
                R scale2 = Spx.MaxAbs(x[_k], _upK);

                if (scale1 < R.One)
                    scale1 = R.One;

                if (scale2 < R.One)
                    scale2 = R.One;

                R z1 = (x[_k] / scale1) - (_loK / scale1);
                R z2 = (x[_k] / scale2) - (_upK / scale2);

                if (Spx.IsZero(z1, eps))
                    z1 = R.Zero;

                if (Spx.IsZero(z2, eps))
                    z2 = R.Zero;

                if (_loJ <= Num<R>.MinusInfinity && _upJ >= Num<R>.Infinity && _loK <= Num<R>.MinusInfinity && _upK >= Num<R>.Infinity)
                {
                    cStatus[_j] = VarStatus.Zero;
                    x[_j] = R.Zero;
                }
                else if (_scale > R.Zero)
                {
                    if (Spx.GErel(x[_k], _upK + _scale * _upJ, eps))
                    {
                        Debug.Assert(_upJ < Num<R>.Infinity);
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_j] = _upJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _upJ, eps) && _upJ < Num<R>.Infinity)
                    {
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_j] = _upJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _upK + _scale * _loJ, eps) && _upK < Num<R>.Infinity)
                    {
                        cStatus[_k] = (_loK == _upK) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_k] = _upK;
                        cStatus[_j] = VarStatus.Basic;
                        x[_j] = z2 * scale2 / _scale;
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _loJ, eps) && _loJ > Num<R>.MinusInfinity)
                    {
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_j] = _loJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _loJ, eps) && _loK > Num<R>.MinusInfinity)
                    {
                        cStatus[_k] = (_loK == _upK) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_k] = _loK;
                        cStatus[_j] = VarStatus.Basic;
                        x[_j] = z1 * scale1 / _scale;
                    }
                    else if (Spx.LTrel(x[_k], _loK + _scale * _loJ, eps))
                    {
                        Debug.Assert(_loJ > Num<R>.MinusInfinity);
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_j] = _loJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else
                    {
                        throw new SPxInternalCodeException("XMAISM08 This should never happen.");
                    }
                }
                else
                {
                    Debug.Assert(_scale < R.Zero);

                    if (Spx.GErel(x[_k], _upK + _scale * _loJ, eps))
                    {
                        Debug.Assert(_loJ > Num<R>.MinusInfinity);
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_j] = _loJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _loJ, eps) && _loJ > Num<R>.MinusInfinity)
                    {
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_j] = _loJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _upK + _scale * _upJ, eps) && _upK < Num<R>.Infinity)
                    {
                        cStatus[_k] = (_loK == _upK) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_k] = _upK;
                        cStatus[_j] = VarStatus.Basic;
                        x[_j] = z2 * scale2 / _scale;
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _upJ, eps) && _upJ < Num<R>.Infinity)
                    {
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_j] = _upJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else if (Spx.GErel(x[_k], _loK + _scale * _upJ, eps) && _loK > Num<R>.MinusInfinity)
                    {
                        cStatus[_k] = (_loK == _upK) ? VarStatus.Fixed : VarStatus.OnLower;
                        x[_k] = _loK;
                        cStatus[_j] = VarStatus.Basic;
                        x[_j] = z1 * scale1 / _scale;
                    }
                    else if (Spx.LTrel(x[_k], _loK + _scale * _upJ, eps))
                    {
                        Debug.Assert(_upJ < Num<R>.Infinity);
                        cStatus[_j] = (_loJ == _upJ) ? VarStatus.Fixed : VarStatus.OnUpper;
                        x[_j] = _upJ;
                        x[_k] -= _scale * x[_j];
                    }
                    else
                    {
                        throw new SPxInternalCodeException("XMAISM09 This should never happen.");
                    }
                }
            }

            // dual:
            r[_j] = _scale * r[_k];
        }
    }

    /// <summary>Postsolves aggregation.</summary>
    private sealed class AggregationPS : PostStep
    {
        private readonly int _j;
        private readonly int _i;
        private readonly int _oldJ;
        private readonly int _oldI;
        private readonly R _upper;
        private readonly R _lower;
        private readonly R _obj;
        private readonly R _oldupper;
        private readonly R _oldlower;
        private readonly R _rhs;
        private readonly DSVectorBase<R> _row;
        private readonly DSVectorBase<R> _col;

        public AggregationPS(SPxLPBase<R> lp, int i, int j, R rhs, R oldupper, R oldlower, Tolerances? tols)
            : base("Aggregation", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _i = i;
            _oldJ = lp.NCols - 1;
            _oldI = lp.NRows - 1;
            _upper = lp.Upper(j);
            _lower = lp.Lower(j);
            _obj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _oldupper = oldupper;
            _oldlower = oldlower;
            _rhs = rhs;
            _row = new DSVectorBase<R>(lp.RowVector(i));
            _col = new DSVectorBase<R>(lp.ColVector(j));
            Debug.Assert(_row[_j] != R.Zero);
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // correcting the change of idx by deletion of the column:
            if (_j != _oldJ)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            // primal:
            R val = R.Zero;
            R aij = _row[_j];
            int activeIdx = -1;

            Debug.Assert(_row.Size == 2);

            for (int k = 0; k < 2; ++k)
            {
                if (_row.Index(k) != _j)
                {
                    activeIdx = _row.Index(k);
                    val = _row.Value(k) * x[activeIdx];
                }
            }

            Debug.Assert(activeIdx >= 0);

            R scale = Spx.MaxAbs(_rhs, val);

            if (scale < R.One)
                scale = R.One;

            R z = (_rhs / scale) - (val / scale);

            if (Spx.IsZero(z, Epsilon()))
                z = R.Zero;

            x[_j] = z * scale / aij;
            s[_i] = _rhs;

            for (int k = 0; k < _col.Size; ++k)
            {
                if (_col.Index(k) != _i)
                    s[_col.Index(k)] += _col.Value(k) * (_rhs / aij);
            }

            R feastol = Feastol();

            if (isOptimal && (Spx.LT(x[_j], _lower, feastol) || Spx.GT(x[_j], _upper, feastol)))
                SPxOut.Error("EMAISM: numerical violation after disaggregating variable\n");

            // dual:
            R dualVal = R.Zero;

            for (int k = 0; k < _col.Size; ++k)
            {
                if (_col.Index(k) != _i)
                    dualVal += _col.Value(k) * y[_col.Index(k)];
            }

            z = _obj - dualVal;

            y[_i] = z / aij;
            r[_j] = R.Zero;

            // basis:
            if (((cStatus[activeIdx] == VarStatus.OnUpper || cStatus[activeIdx] == VarStatus.Fixed)
                 && Spx.NE(x[activeIdx], _oldupper, feastol)) ||
                ((cStatus[activeIdx] == VarStatus.OnLower || cStatus[activeIdx] == VarStatus.Fixed)
                 && Spx.NE(x[activeIdx], _oldlower, feastol)))
            {
                cStatus[activeIdx] = VarStatus.Basic;
                r[activeIdx] = R.Zero;
                Debug.Assert(Spx.NE(_upper, _lower, Epsilon()));

                if (Spx.EQ(x[_j], _upper, feastol))
                    cStatus[_j] = VarStatus.OnUpper;
                else if (Spx.EQ(x[_j], _lower, feastol))
                    cStatus[_j] = VarStatus.OnLower;
                else if (_upper >= Num<R>.Infinity && _lower <= Num<R>.MinusInfinity)
                    cStatus[_j] = VarStatus.Zero;
                else
                    throw new SPxInternalCodeException("XMAISM unexpected basis status in aggregation unsimplifier.");
            }
            else
            {
                cStatus[_j] = VarStatus.Basic;
            }

            // sides may not be equal and we always only consider the rhs during aggregation, so set ON_UPPER
            // (in theory and with exact arithmetic setting it to FIXED would be correct)
            rStatus[_i] = VarStatus.OnUpper;

            CheckBasisDim(rStatus, cStatus, "XMAISM22");
        }
    }

    /// <summary>Postsolves multi aggregation.</summary>
    private sealed class MultiAggregationPS : PostStep
    {
        private readonly int _j;
        private readonly int _i;
        private readonly int _oldJ;
        private readonly int _oldI;
        private readonly R _upper;
        private readonly R _lower;
        private readonly R _obj;
        private readonly R _const;
        private readonly bool _onLhs;
        private readonly bool _eqCons;
        private readonly DSVectorBase<R> _row;
        private readonly DSVectorBase<R> _col;

        public MultiAggregationPS(SPxLPBase<R> lp, SPxMainSM<R> simplifier, int i, int j, R constant, Tolerances? tols)
            : base("MultiAggregation", tols, lp.NRows, lp.NCols)
        {
            _j = j;
            _i = i;
            _oldJ = lp.NCols - 1;
            _oldI = lp.NRows - 1;
            _upper = lp.Upper(j);
            _lower = lp.Lower(j);
            _obj = lp.SpxSense() == SPxSense.Minimize ? lp.Obj(j) : -lp.Obj(j);
            _const = constant;
            _onLhs = Spx.EQ(constant, lp.Lhs(i), Epsilon());
            _eqCons = Spx.EQ(lp.Lhs(i), lp.Rhs(i), Epsilon());
            _row = new DSVectorBase<R>(lp.RowVector(i));
            _col = new DSVectorBase<R>(lp.ColVector(j));
            Debug.Assert(_row[_j] != R.Zero);
            simplifier.AddObjoffset(_obj * _const / _row[_j]);
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            // correcting the change of idx by deletion of the row:
            if (_i != _oldI)
            {
                s[_oldI] = s[_i];
                y[_oldI] = y[_i];
                rStatus[_oldI] = rStatus[_i];
            }

            // correcting the change of idx by deletion of the column:
            if (_j != _oldJ)
            {
                x[_oldJ] = x[_j];
                r[_oldJ] = r[_j];
                cStatus[_oldJ] = cStatus[_j];
            }

            // primal:
            R val = R.Zero;
            R aij = _row[_j];

            for (int k = 0; k < _row.Size; ++k)
            {
                if (_row.Index(k) != _j)
                    val += _row.Value(k) * x[_row.Index(k)];
            }

            R scale = Spx.MaxAbs(_const, val);

            if (scale < R.One)
                scale = R.One;

            R z = (_const / scale) - (val / scale);

            if (Spx.IsZero(z, Epsilon()))
                z = R.Zero;

            x[_j] = z * scale / aij;
            s[_i] = R.Zero;

            for (int k = 0; k < _col.Size; ++k)
            {
                if (_col.Index(k) != _i)
                    s[_col.Index(k)] += _col.Value(k) * (_const / aij);
            }

#if DEBUG
            R feastol = Feastol();

            if (isOptimal && (Spx.LT(x[_j], _lower, feastol) || Spx.GT(x[_j], _upper, feastol)))
                SPxOut.Error("numerical violation in original space due to MultiAggregation\n");
#endif

            // dual:
            R dualVal = R.Zero;

            for (int k = 0; k < _col.Size; ++k)
            {
                if (_col.Index(k) != _i)
                    dualVal += _col.Value(k) * y[_col.Index(k)];
            }

            z = _obj - dualVal;

            y[_i] = z / aij;
            r[_j] = R.Zero;

            // basis:
            cStatus[_j] = VarStatus.Basic;

            if (_eqCons)
                rStatus[_i] = VarStatus.Fixed;
            else if (_onLhs)
                rStatus[_i] = VarStatus.OnLower;
            else
                rStatus[_i] = VarStatus.OnUpper;

            CheckBasisDim(rStatus, cStatus, "XMAISM22");
        }
    }

    /// <summary>Postsolves variable bound tightening.</summary>
    private sealed class TightenBoundsPS(SPxLPBase<R> lp, int j, R origupper, R origlower, Tolerances? tols)
        : PostStep("TightenBounds", tols, lp.NRows, lp.NCols)
    {
        private readonly int _j = j;
        private readonly R _origupper = origupper;
        private readonly R _origlower = origlower;

        public override void Execute(VectorBase<R> x, VectorBase<R> y, VectorBase<R> s, VectorBase<R> r,
            DataArray<VarStatus> cStatus, DataArray<VarStatus> rStatus, bool isOptimal)
        {
            R feastol = Feastol();

            // basis:
            switch (cStatus[_j])
            {
                case VarStatus.Fixed:
                    if (Spx.LT(x[_j], _origupper, feastol) && Spx.GT(x[_j], _origlower, feastol))
                        cStatus[_j] = VarStatus.Basic;
                    else if (Spx.LT(x[_j], _origupper, feastol))
                        cStatus[_j] = VarStatus.OnLower;
                    else if (Spx.GT(x[_j], _origlower, feastol))
                        cStatus[_j] = VarStatus.OnUpper;

                    break;

                case VarStatus.OnLower:
                    if (Spx.GT(x[_j], _origlower, feastol))
                        cStatus[_j] = VarStatus.Basic;

                    break;

                case VarStatus.OnUpper:
                    if (Spx.LT(x[_j], _origupper, feastol))
                        cStatus[_j] = VarStatus.Basic;

                    break;

                default:
                    break;
            }

            CheckBasisDim(rStatus, cStatus, "XMAISM22");
        }
    }
}
