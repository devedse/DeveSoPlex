// Port of spxequilisc.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>Equilibrium row/column scaling (scaling factors rounded to powers of two).</summary>
public sealed class SPxEquiliSC<R> : SPxScaler<R> where R : struct, INumber<R>
{
    private static string MakeName(bool doBoth) => doBoth ? "bi-Equilibrium" : "uni-Equilibrium";

    /// <summary>default constructor (this scaler makes no use of inherited member m_colFirst)</summary>
    public SPxEquiliSC(bool doBoth = true) : base(MakeName(doBoth), false, doBoth) { }

    public SPxEquiliSC(SPxEquiliSC<R> old) : base(old) { }

    public override SPxScaler<R> Clone() => new SPxEquiliSC<R>(this);

    /// <summary>maximum ratio between absolute biggest and smallest element in any scaled row/column.</summary>
    private static R MaxPrescaledRatio(SPxLPBase<R> lp, IReadOnlyList<R> coScaleval, bool rowRatio)
    {
        R pmax = R.Zero;
        int n = rowRatio ? lp.NRows : lp.NCols;
        R eps = Num<R>.From(lp.Tolerances!.Epsilon);

        for (int i = 0; i < n; ++i)
        {
            SVectorBase<R> vec = rowRatio ? lp.RowVector(i) : lp.ColVector(i);
            R mini = Num<R>.Infinity;
            R maxi = R.Zero;

            for (int j = 0; j < vec.Size; ++j)
            {
                Debug.Assert(vec.Index(j) >= 0);
                R x = R.Abs(vec.Value(j)) * coScaleval[vec.Index(j)];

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

    /// <summary>compute equilibrium scaling vector rounded to power of two</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static void ComputeEquiExpVec(SVSetBase<R> vecset, int[] coScaleExp, int[] scaleExp, R epsilon)
    {
        for (int i = 0; i < vecset.Num; ++i)
        {
            SVectorBase<R> vec = vecset[i];

            R maxi = R.Zero;

            for (int j = 0; j < vec.Size; ++j)
            {
                R x = R.Abs(Spx.Ldexp(vec.Value(j), coScaleExp[vec.Index(j)]));

                if (Spx.GT(x, maxi, epsilon))
                    maxi = x;
            }

            // empty rows/cols are possible
            if (maxi == R.Zero)
                maxi = R.One;

            Debug.Assert(maxi > R.Zero);

            Spx.Frexp(Num<R>.ToDouble(R.One / maxi), out scaleExp[i]);

            scaleExp[i] -= 1;
        }
    }

    /// <summary>compute equilibrium scaling vector rounded to power of two</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static void ComputeEquiExpVec(SVSetBase<R> vecset, IReadOnlyList<R> coScaleVal, int[] scaleExp, R epsilon)
    {
        for (int i = 0; i < vecset.Num; ++i)
        {
            SVectorBase<R> vec = vecset[i];

            R maxi = R.Zero;

            for (int j = 0; j < vec.Size; ++j)
            {
                Debug.Assert(vec.Index(j) >= 0);
                R x = R.Abs(vec.Value(j) * coScaleVal[vec.Index(j)]);

                if (Spx.GT(x, maxi, epsilon))
                    maxi = x;
            }

            // empty rows/cols are possible
            if (maxi == R.Zero)
                maxi = R.One;

            Debug.Assert(maxi > R.Zero);

            Spx.Frexp(Num<R>.ToDouble(R.One / maxi), out scaleExp[i]);

            scaleExp[i] -= 1;
        }
    }

    /// <summary>compute equilibrium scaling rounded to power of 2 for existing R scaling factors (preRowscale, preColscale)</summary>
    public static void ComputePostequiExpVecs(SPxLPBase<R> lp, IReadOnlyList<R> preRowscale, IReadOnlyList<R> preColscale,
        int[] rowscaleExp, int[] colscaleExp, R epsilon)
    {
        R colratio = MaxPrescaledRatio(lp, preRowscale, false);
        R rowratio = MaxPrescaledRatio(lp, preColscale, true);

        bool colFirst = colratio < rowratio;

        // see SPxEquiliSC<R>::scale for reason behind this branch
        if (colFirst)
        {
            ComputeEquiExpVec(lp._cols, preRowscale, colscaleExp, epsilon);
            ComputeEquiExpVec(lp._rows, colscaleExp, rowscaleExp, epsilon);
        }
        else
        {
            ComputeEquiExpVec(lp._rows, preColscale, rowscaleExp, epsilon);
            ComputeEquiExpVec(lp._cols, rowscaleExp, colscaleExp, epsilon);
        }
    }

    /// <summary>Scale the loaded SPxLP.</summary>
    public override void Scale(SPxLPBase<R> lp, bool persistent = false)
    {
        spxout?.Msg(SPxOut.Verbosity.Info1, "Equilibrium scaling LP" + (persistent ? " (persistent)" : "") + "\n");

        Setup(lp);

        /* We want to do the direction first, which has a lower maximal ratio,
         * since the lowest value in the scaled matrix is bounded from below by
         * the inverse of the maximum ratio of the direction that is done first
         * Example:
         *                     Rowratio
         *            0.1  1   10
         *            10   1   10
         *
         * Colratio   100  1
         *
         * Row first =>         Col next =>
         *            0.1  1          0.1  1
         *            1    0.1        1    0.1
         *
         * Col first =>         Row next =>
         *            0.01 1          0.01 1
         *            1    1          1    1
         *
         */
        R colratio = MaxColRatio(lp);
        R rowratio = MaxRowRatio(lp);
        R epsilon = Num<R>.From(_tolerances!.Epsilon);

        bool colFirst = colratio < rowratio;

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
        {
            spxout.Out.Write("before scaling:")
                .Write(" min= ").Write(lp.MinAbsNzo())
                .Write(" max= ").Write(lp.MaxAbsNzo())
                .Write(" col-ratio= ").Write(colratio)
                .Write(" row-ratio= ").Write(rowratio).Endl();
            spxout.End(old);
        }

        int[] rowExp = _activeRows!._scaleExp;
        int[] colExp = _activeCols!._scaleExp;

        if (colFirst)
        {
            ComputeEquiExpVec(lp._cols, rowExp, colExp, epsilon);

            if (_doBoth)
                ComputeEquiExpVec(lp._rows, colExp, rowExp, epsilon);
        }
        else
        {
            ComputeEquiExpVec(lp._rows, colExp, rowExp, epsilon);

            if (_doBoth)
                ComputeEquiExpVec(lp._cols, rowExp, colExp, epsilon);
        }

        // scale
        ApplyScaling(lp);

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old3))
        {
            spxout.Out.Write("Row scaling min= ").Write(MinAbsRowscale())
                .Write(" max= ").Write(MaxAbsRowscale()).Endl()
                .Write("Col scaling min= ").Write(MinAbsColscale())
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
