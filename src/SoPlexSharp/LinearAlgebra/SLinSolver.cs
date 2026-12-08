// Port of slinsolver.h and updatevector.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Sparse Linear Solver virtual base class (C++ SLinSolver).</summary>
public interface ISLinSolver<R> where R : struct, INumber<R>
{
    /// <summary>message handler</summary>
    SPxOut? Spxout { get; set; }

    /// <summary>returns the name of the SLinSolver.</summary>
    string GetName();

    /// <summary>returns the Status of the SLinSolver.</summary>
    SLinSolverStatus Status();

    /// <summary>unloads any matrix.</summary>
    void Clear();

    /// <summary>returns current memory consumption.</summary>
    int Memory();

    /// <summary>returns dimension of loaded matrix.</summary>
    int Dim();

    /// <summary>loads <paramref name="dim"/> column vectors <paramref name="vec"/> into the solver.</summary>
    SLinSolverStatus Load(SVectorBase<R>[] vec, int dim);

    /// <summary>returns a stability number (0: singularity, 1: perfect stability).</summary>
    R Stability();

    /// <summary>return estimate for the condition number based on the diagonal of U</summary>
    R MatrixMetric(int type = 0);

    /// <summary>returns statistical information in form of a string.</summary>
    string Statistics();

    /// <summary>Substitute column <paramref name="idx"/> with <paramref name="subst"/>.</summary>
    SLinSolverStatus Change(int idx, SVectorBase<R> subst, SSVectorBase<R>? eta = null);

    /// <summary>consistency check.</summary>
    bool IsConsistent();

    /// <summary>get number of factorizations</summary>
    int GetFactorCount();

    /// <summary>Solves Ax = b.</summary>
    void SolveRight(VectorBase<R> x, VectorBase<R> b);
    void SolveRight(SSVectorBase<R> x, SSVectorBase<R> b);
    void SolveRight(SSVectorBase<R> x, SVectorBase<R> b);

    /// <summary>Solves Ax = b (and prepares the update).</summary>
    void SolveRight4update(SSVectorBase<R> x, SVectorBase<R> b);

    /// <summary>Solves Ax = b and Ay = d.</summary>
    void Solve2right4update(SSVectorBase<R> x, VectorBase<R> y, SVectorBase<R> b, SSVectorBase<R> d);
    void Solve2right4update(SSVectorBase<R> x, SSVectorBase<R> y, SVectorBase<R> b, SSVectorBase<R> d);

    /// <summary>Solves Ax = b, Ay = d and Az = e.</summary>
    void Solve3right4update(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> z, SVectorBase<R> b, SSVectorBase<R> d, SSVectorBase<R> e);
    void Solve3right4update(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> z, SVectorBase<R> b, SSVectorBase<R> d, SSVectorBase<R> e);

    /// <summary>solves x^T A = b^T.</summary>
    void SolveLeft(VectorBase<R> x, VectorBase<R> b);
    void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> b);
    void SolveLeft(SSVectorBase<R> x, SVectorBase<R> b);

    /// <summary>solves x^T A = b^T and y^T A = rhs2^T.</summary>
    void SolveLeft(SSVectorBase<R> x, VectorBase<R> two, SVectorBase<R> b, SSVectorBase<R> rhs2);
    void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> two, SVectorBase<R> b, SSVectorBase<R> rhs2);

    /// <summary>solves x^T A = b^T, y^T A = d^T and z^T A = e^T.</summary>
    void SolveLeft(SSVectorBase<R> x, VectorBase<R> y, VectorBase<R> z, SVectorBase<R> b, SSVectorBase<R> d, SSVectorBase<R> e);
    void SolveLeft(SSVectorBase<R> x, SSVectorBase<R> y, SSVectorBase<R> z, SVectorBase<R> b, SSVectorBase<R> d, SSVectorBase<R> e);

    /// <summary>clone function for polymorphism</summary>
    ISLinSolver<R> Clone();

    /// <summary>set tolerances</summary>
    void SetTolerances(Tolerances? tolerances);
}

/// <summary>Dense VectorBase with semi-sparse VectorBase for updates: x = x + theval * thedelta.</summary>
public sealed class UpdateVector<R> : VectorBase<R> where R : struct, INumber<R>
{
    private R _theval;
    private readonly SSVectorBase<R> _thedelta;

    public UpdateVector(int pDim, Tolerances? tols = null) : base(pDim)
    {
        _theval = R.Zero;
        _thedelta = new SSVectorBase<R>(pDim, tols);
    }

    public UpdateVector(UpdateVector<R> b) : base(b)
    {
        _theval = b._theval;
        _thedelta = new SSVectorBase<R>(b._thedelta);
    }

    /// <summary>assignment from VectorBase</summary>
    public new UpdateVector<R> Assign(VectorBase<R> rhs)
    {
        if (!ReferenceEquals(this, rhs))
            base.Assign(rhs);
        return this;
    }

    /// <summary>assignment</summary>
    public UpdateVector<R> Assign(UpdateVector<R> rhs)
    {
        if (!ReferenceEquals(this, rhs))
        {
            _theval = rhs._theval;
            _thedelta.Assign(rhs._thedelta);
            base.Assign((VectorBase<R>)rhs);
        }
        return this;
    }

    /// <summary>update multiplicator</summary>
    public ref R Value => ref _theval;

    /// <summary>update vector</summary>
    public SSVectorBase<R> Delta => _thedelta;

    /// <summary>nonzero indices of update vector</summary>
    public IdxSet Idx => _thedelta.Indices;

    /// <summary>Perform the update: x = x + theval * thedelta.</summary>
    public void Update() => MultAdd(_theval, _thedelta);

    /// <summary>clear VectorBase and update vector</summary>
    public new void Clear()
    {
        base.Clear();
        ClearUpdate();
    }

    /// <summary>clear update vector</summary>
    public void ClearUpdate()
    {
        _thedelta.Clear();
        _theval = R.Zero;
    }

    /// <summary>reset dimension</summary>
    public new void ReDim(int newdim, bool setZero = true)
    {
        base.ReDim(newdim, setZero);
        _thedelta.ReDim(newdim);
    }

    public void SetTolerances(Tolerances? tolerances) => _thedelta.SetTolerances(tolerances);

    public override bool IsConsistent()
    {
#if ENABLE_CONSISTENCY_CHECKS
        if (Dim != _thedelta.Dim)
            return Spx.MsgInconsistent("UpdateVector");
        return base.IsConsistent() && _thedelta.IsConsistent();
#else
        return true;
#endif
    }
}
