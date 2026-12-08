// Port of spxgeometsc.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Geometric mean row/column scaling (optionally followed by equilibrium scaling).</summary>
public sealed class SPxGeometSC<R> : SPxScaler<R> where R : struct, INumber<R>
{
    /// <summary>equilibrate after geometric scaling?</summary>
    private readonly bool _postequilibration;
    /// <summary>maximum number of scaling iterations.</summary>
    private readonly int _maxIterations;
    /// <summary>improvement necessary to carry on. (Bixby said Fourer said in MP 23, 274 ff. that 0.9 is a good value)</summary>
    private readonly R _minImprovement;
    /// <summary>no scaling needed if ratio is less than this.</summary>
    private readonly R _goodEnoughRatio;

    /// <summary>default constructor (this scaler makes no use of inherited members m_colFirst and m_doBoth)</summary>
    public SPxGeometSC(bool equilibrate = false, int maxIters = 8, double minImpr = 0.85, double goodEnough = 1e3)
        : base("Geometric")
    {
        _postequilibration = equilibrate;
        _maxIterations = maxIters;
        _minImprovement = Num<R>.From(minImpr);
        _goodEnoughRatio = Num<R>.From(goodEnough);
        Debug.Assert(maxIters > 0);
        Debug.Assert(minImpr > 0.0 && minImpr <= 1.0);
        Debug.Assert(goodEnough >= 0.0);
    }

    public SPxGeometSC(SPxGeometSC<R> old) : base(old)
    {
        _postequilibration = old._postequilibration;
        _maxIterations = old._maxIterations;
        _minImprovement = old._minImprovement;
        _goodEnoughRatio = old._goodEnoughRatio;
    }

    public override SPxScaler<R> Clone() => new SPxGeometSC<R>(this);

    private static R ComputeScalingVec(SVSetBase<R> vecset, R[] coScaleval, R[] scaleval, R epsilon)
    {
        R pmax = R.Zero;

        Debug.Assert(scaleval.Length == vecset.Num);

        for (int i = 0; i < vecset.Num; ++i)
        {
            SVectorBase<R> vec = vecset[i];

            R maxi = R.Zero;
            R mini = Num<R>.Infinity;

            for (int j = 0; j < vec.Size; ++j)
            {
                R x = R.Abs(vec.Value(j) * coScaleval[vec.Index(j)]);

                if (!Spx.IsZero(x, epsilon))
                {
                    if (x > maxi)
                        maxi = x;

                    if (x < mini)
                        mini = x;
                }
            }

            // empty rows/cols are possible
            if (mini == Num<R>.Infinity || maxi == R.Zero)
            {
                mini = R.One;
                maxi = R.One;
            }

            Debug.Assert(mini < Num<R>.Infinity);
            Debug.Assert(maxi > R.Zero);

            scaleval[i] = R.One / Spx.Sqrt(mini * maxi);

            R p = maxi / mini;

            if (p > pmax)
                pmax = p;
        }

        return pmax;
    }

    public override void Scale(SPxLPBase<R> lp, bool persistent = true)
    {
        spxout?.Msg(SPxOut.Verbosity.Info1, "Geometric scaling LP" + (persistent ? " (persistent)" : "")
            + (_postequilibration ? " with post-equilibration" : "") + "\n");

        Setup(lp);

        /* We want to do that direction first, with the lower ratio.
         * See SPxEquiliSC::scale() for a reasoning.
         */
        R colratio = MaxColRatio(lp);
        R rowratio = MaxRowRatio(lp);
        R epsilon = Num<R>.From(_tolerances!.Epsilon);

        bool colFirst = colratio < rowratio;

        R p0start;
        R p1start;

        if (colFirst)
        {
            p0start = colratio;
            p1start = rowratio;
        }
        else
        {
            p0start = rowratio;
            p1start = colratio;
        }

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
        {
            spxout.Out.Write("before scaling:")
                .Write(" min= ").Write(lp.MinAbsNzo())
                .Write(" max= ").Write(lp.MaxAbsNzo())
                .Write(" col-ratio= ").Write(colratio)
                .Write(" row-ratio= ").Write(rowratio).Endl();
            spxout.End(old);
        }

        // perform geometric scaling only if maximum ratio is above threshold
        bool geoscale = p1start > _goodEnoughRatio;

        if (!geoscale)
        {
            spxout?.Msg(SPxOut.Verbosity.Info2, "No geometric scaling done, ratio good enough\n");

            if (!_postequilibration)
            {
                lp.SetScalingInfo(true);
                return;
            }

            spxout?.Msg(SPxOut.Verbosity.Info2, " ... but will still perform equilibrium scaling\n");
        }

        var rowscale = new R[lp.NRows];
        var colscale = new R[lp.NCols];
        Array.Fill(rowscale, R.One);
        Array.Fill(colscale, R.One);

        R p0 = R.Zero;
        R p1 = R.Zero;

        if (geoscale)
        {
            R p0prev = p0start;
            R p1prev = p1start;

            // we make at most maxIterations.
            for (int count = 0; count < _maxIterations; count++)
            {
                if (colFirst)
                {
                    p0 = ComputeScalingVec(lp._cols, rowscale, colscale, epsilon);
                    p1 = ComputeScalingVec(lp._rows, colscale, rowscale, epsilon);
                }
                else
                {
                    p0 = ComputeScalingVec(lp._rows, colscale, rowscale, epsilon);
                    p1 = ComputeScalingVec(lp._cols, rowscale, colscale, epsilon);
                }

                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old3))
                {
                    spxout.Out.Write("Geometric scaling round ").Write(count)
                        .Write(" col-ratio= ").Write(colFirst ? p0 : p1)
                        .Write(" row-ratio= ").Write(colFirst ? p1 : p0).Endl();
                    spxout.End(old3);
                }

                if (p0 > _minImprovement * p0prev && p1 > _minImprovement * p1prev)
                    break;

                p0prev = p0;
                p1prev = p1;
            }

            // perform geometric scaling only if there is enough (default 15%) improvement.
            geoscale = (p0 <= _minImprovement * p0start || p1 <= _minImprovement * p1start);
        }

        if (!geoscale && !_postequilibration)
        {
            spxout?.Msg(SPxOut.Verbosity.Info2, "No geometric scaling done.\n");
            lp.SetScalingInfo(true);
        }
        else
        {
            int[] colscaleExp = _activeCols!._scaleExp;
            int[] rowscaleExp = _activeRows!._scaleExp;

            if (_postequilibration)
            {
                if (!geoscale)
                {
                    Array.Fill(rowscale, R.One);
                    Array.Fill(colscale, R.One);
                }

                SPxEquiliSC<R>.ComputePostequiExpVecs(lp, rowscale, colscale, rowscaleExp, colscaleExp, epsilon);
            }
            else
            {
                ComputeExpVec(colscale, colscaleExp);
                ComputeExpVec(rowscale, rowscaleExp);
            }

            ApplyScaling(lp);

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old3))
            {
                spxout.Out.Write("Row scaling min= ").Write(MinAbsRowscale())
                    .Write(" max= ").Write(MaxAbsRowscale()).Endl()
                    .Write("IGEOSC06 Col scaling min= ").Write(MinAbsColscale())
                    .Write(" max= ").Write(MaxAbsColscale()).Endl();
                spxout.End(old3);
            }

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old2))
            {
                spxout.Out.Write("after scaling: ")
                    .Write(" min= ").Write(lp.MinAbsNzo(false))
                    .Write(" max= ").Write(lp.MaxAbsNzo(false))
                    .Write(" col-ratio= ").Write(MaxColRatio(lp))
                    .Write(" row-ratio= ").Write(MaxRowRatio(lp)).Endl();
                spxout.End(old2);
            }
        }
    }
}
