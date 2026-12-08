// Port of spxweightpr.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Weighted pricing: prices with penalties derived from the objective function.</summary>
public sealed class SPxWeightPR<R> : SPxPricer<R> where R : struct, INumber<R>
{
    /// <summary>column penalties</summary>
    private readonly VectorBase<R> _cPenalty;
    /// <summary>row penalties</summary>
    private readonly VectorBase<R> _rPenalty;
    /// <summary>penalties for leaving alg</summary>
    private readonly VectorBase<R> _leavePenalty;
    private VectorBase<R>? _penalty;
    private VectorBase<R>? _coPenalty;
    /// <summary>length of objective vector.</summary>
    private R _objlength;

    public SPxWeightPR() : base("Weight")
    {
        _cPenalty = new VectorBase<R>();
        _rPenalty = new VectorBase<R>();
        _leavePenalty = new VectorBase<R>();
        _penalty = null;
        _coPenalty = null;
        _objlength = R.Zero;
    }

    public SPxWeightPR(SPxWeightPR<R> old) : base(old)
    {
        _cPenalty = new VectorBase<R>(old._cPenalty);
        _rPenalty = new VectorBase<R>(old._rPenalty);
        _leavePenalty = new VectorBase<R>(old._leavePenalty);
        _objlength = old._objlength;

        if (ReferenceEquals(old._penalty, old._rPenalty))
        {
            _penalty = _rPenalty;
            _coPenalty = _cPenalty;
        }
        else if (ReferenceEquals(old._penalty, old._cPenalty))
        {
            _penalty = _cPenalty;
            _coPenalty = _rPenalty;
        }
        // otherwise, old.penalty and old.coPenalty are not set and do not have to be copied
    }

    public override SPxPricer<R> Clone() => new SPxWeightPR<R>(this);

    public override void SetRep(Representation rep)
    {
        if (rep == Representation.Row)
        {
            _penalty = _rPenalty;
            _coPenalty = _cPenalty;
        }
        else
        {
            _penalty = _cPenalty;
            _coPenalty = _rPenalty;
        }
    }

    public override void SetType(SimplexType tp)
    {
        if (_thesolver != null && tp == SimplexType.Leave)
        {
            _leavePenalty.ReDim(_thesolver.Dim());
            ComputeLeavePenalty(0, _thesolver.Dim());
        }
    }

    /// <summary>compute leave penalties.</summary>
    private void ComputeLeavePenalty(int start, int end)
    {
        SPxSolverBase<R> solver = Solver()!;

        for (int i = start; i < end; ++i)
        {
            SPxId id = solver._basis.BaseId(i);

            if (id.Type == SPxId.IdType.RowId)
                _leavePenalty[i] = _rPenalty[_thesolver!.Number(id)];
            else
                _leavePenalty[i] = _cPenalty[_thesolver!.Number(id)];
        }
    }

    /// <summary>compute weights for rows.</summary>
    private void ComputeRP(int start, int end)
    {
        SPxSolverBase<R> solver = Solver()!;

        for (int i = start; i < end; ++i)
        {
            // @todo TK04NOV98 here is a bug: solver()->rowVector(i).length() could be zero, so
            //       solver()->rowVector(i).length2() is also zero and we get an arithmetic exception.
            Debug.Assert(solver.RowVector(i).Length() > R.Zero);

            _rPenalty[i] = (solver.RowVector(i) * solver.MaxObj()) * _objlength / solver.RowVector(i).Length2();
            Debug.WriteLineIf(!(_rPenalty[i] > Num<R>.From(-1.0 - solver.Epsilon())), "WWGTPR01");
        }
    }

    /// <summary>compute weights for columns.</summary>
    private void ComputeCP(int start, int end)
    {
        SPxSolverBase<R> solver = Solver()!;

        for (int i = start; i < end; ++i)
        {
            _cPenalty[i] = solver.MaxObj(i) * _objlength;
            Debug.WriteLineIf(!(_cPenalty[i] > Num<R>.From(-1.0 - solver.Epsilon())), "WWGTPR02");
        }
    }

    public override void Load(SPxSolverBase<R> pBase)
    {
        _thesolver = pBase;

        _rPenalty.ReDim(pBase.NRows);
        _cPenalty.ReDim(pBase.NCols);

        _objlength = R.One / Solver()!.MaxObj().Length();
        ComputeCP(0, pBase.NCols);
        ComputeRP(0, pBase.NRows);
    }

    public override int SelectLeave()
    {
        R[] test = _thesolver!.FTest().Values;
        R type = R.One - Num<R>.From(2.0) * (_thesolver.Rep == Representation.Column ? R.One : R.Zero);
        R best = type * Num<R>.Infinity;
        int lastIdx = -1;
        R x;
        int i;

        for (i = Solver()!.Dim() - 1; i >= 0; --i)
        {
            x = test[i];

            if (x < -_thetolerance)
            {
                x *= _leavePenalty[i];

                if (type * (x - best) < R.Zero)
                {
                    best = x;
                    lastIdx = i;
                }
            }
        }

        Debug.Assert(IsConsistent());
        return lastIdx;
    }

    public override SPxId SelectEnter()
    {
        SPxSolverBase<R> solver = Solver()!;
        VectorBase<R> rTest = (solver.Rep == Representation.Row) ? solver.Test() : solver.CoTest();
        VectorBase<R> cTest = (solver.Rep == Representation.Row) ? solver.CoTest() : solver.Test();
        BasisDesc ds = solver._basis.Desc;
        R best = Num<R>.Infinity;
        SPxId lastId = new();
        R x;
        int i;

        for (i = solver.NRows - 1; i >= 0; --i)
        {
            x = rTest[i];

            if (x < -_thetolerance)
            {
                x *= -x;

                switch (ds.RowStatus(i))
                {
                    case DescStatus.POnLower:
                    case DescStatus.DOnLower:
                        x *= R.One + _rPenalty[i];
                        break;

                    case DescStatus.POnUpper:
                    case DescStatus.DOnUpper:
                        x *= R.One - _rPenalty[i];
                        break;

                    case DescStatus.PFree:
                    case DescStatus.DFree:
                        return new SPxId(solver.RId(i));

                    case DescStatus.DOnBoth:
                        if (solver.PVec()[i] > solver.UpBound()[i])
                            x *= R.One + _rPenalty[i];
                        else
                            x *= R.One - _rPenalty[i];

                        break;

                    default:
                        throw new SPxInternalCodeException("XWGTPR01 This should never happen.");
                }

                if (x < best)
                {
                    best = x;
                    lastId = solver.RId(i);
                }
            }
        }

        for (i = solver.NCols - 1; i >= 0; --i)
        {
            x = cTest[i];

            if (x < -_thetolerance)
            {
                x *= -x;

                switch (ds.ColStatus(i))
                {
                    case DescStatus.POnLower:
                    case DescStatus.DOnLower:
                        x *= R.One + _cPenalty[i];
                        break;

                    case DescStatus.POnUpper:
                    case DescStatus.DOnUpper:
                        x *= R.One - _cPenalty[i];
                        break;

                    case DescStatus.PFree:
                    case DescStatus.DFree:
                        return new SPxId(solver.CId(i));

                    case DescStatus.DOnBoth:
                        if (solver.CoPvec()[i] > solver.UcBound()[i])
                            x *= R.One + _cPenalty[i];
                        else
                            x *= R.One - _cPenalty[i];

                        break;

                    default:
                        throw new SPxInternalCodeException("XWGTPR02 This should never happen.");
                }

                if (x < best)
                {
                    best = x;
                    lastId = solver.CId(i);
                }
            }
        }

        Debug.Assert(IsConsistent());
        return lastId;
    }

    public override void AddedVecs(int n)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Row)
        {
            int start = _rPenalty.Dim;
            _rPenalty.ReDim(solver.NRows);
            ComputeRP(start, solver.NRows);
        }
        else
        {
            int start = _cPenalty.Dim;
            _cPenalty.ReDim(solver.NCols);
            ComputeCP(start, solver.NCols);
        }

        if (solver.Type == SimplexType.Leave)
        {
            int start = _leavePenalty.Dim;
            _leavePenalty.ReDim(solver.Dim());
            ComputeLeavePenalty(start, solver.Dim());
        }
    }

    public override void AddedCoVecs(int n)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Column)
        {
            int start = _rPenalty.Dim;
            _rPenalty.ReDim(solver.NRows);
            ComputeRP(start, solver.NRows);
        }
        else
        {
            int start = _cPenalty.Dim;
            _cPenalty.ReDim(solver.NCols);
            ComputeCP(start, solver.NCols);
        }

        if (solver.Type == SimplexType.Leave)
        {
            int start = _leavePenalty.Dim;
            _leavePenalty.ReDim(solver.Dim());
            ComputeLeavePenalty(start, solver.Dim());
        }
    }

    // Note: C++ removedVec/removedCoVec read penalty[dim()] (one past the end); the last element is used here.
    public override void RemovedVec(int i)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Row)
        {
            _rPenalty[i] = _rPenalty[_rPenalty.Dim - 1];
            _rPenalty.ReDim(solver.NRows);
        }
        else
        {
            _cPenalty[i] = _cPenalty[_cPenalty.Dim - 1];
            _cPenalty.ReDim(solver.NCols);
        }
    }

    public override void RemovedVecs(ReadOnlySpan<int> perm)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Row)
        {
            int j = _rPenalty.Dim;

            for (int i = 0; i < j; ++i)
            {
                if (perm[i] >= 0)
                    _rPenalty[perm[i]] = _rPenalty[i];
            }

            _rPenalty.ReDim(solver.NRows);
        }
        else
        {
            int j = _cPenalty.Dim;

            for (int i = 0; i < j; ++i)
            {
                if (perm[i] >= 0)
                    _cPenalty[perm[i]] = _cPenalty[i];
            }

            _cPenalty.ReDim(solver.NCols);
        }
    }

    public override void RemovedCoVec(int i)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Column)
        {
            _rPenalty[i] = _rPenalty[_rPenalty.Dim - 1];
            _rPenalty.ReDim(solver.NRows);
        }
        else
        {
            _cPenalty[i] = _cPenalty[_cPenalty.Dim - 1];
            _cPenalty.ReDim(solver.NCols);
        }
    }

    public override void RemovedCoVecs(ReadOnlySpan<int> perm)
    {
        SPxSolverBase<R> solver = Solver()!;

        if (solver.Rep == Representation.Column)
        {
            int j = _rPenalty.Dim;

            for (int i = 0; i < j; ++i)
            {
                if (perm[i] >= 0)
                    _rPenalty[perm[i]] = _rPenalty[i];
            }

            _rPenalty.ReDim(solver.NRows);
        }
        else
        {
            int j = _cPenalty.Dim;

            for (int i = 0; i < j; ++i)
            {
                if (perm[i] >= 0)
                    _cPenalty[perm[i]] = _cPenalty[i];
            }

            _cPenalty.ReDim(solver.NCols);
        }
    }

    public override bool IsConsistent() => true;
}
