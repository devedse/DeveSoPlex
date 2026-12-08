// Port of spxleastsqsc.h/.hpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;

namespace SoPlexSharp;

/// <summary>Least squares scaling (Curtis-Reid), solved by a conjugate gradient method.</summary>
public sealed class SPxLeastSqSC<R> : SPxScaler<R> where R : struct, INumber<R>
{
    private R _acrcydivisor = Num<R>.From(1000.0);
    private int _maxrounds = 20;

    public SPxLeastSqSC() : base("Least squares", false, false) { }

    public SPxLeastSqSC(SPxLeastSqSC<R> old) : base(old)
    {
        _acrcydivisor = old._acrcydivisor;
        _maxrounds = old._maxrounds;
    }

    public override SPxScaler<R> Clone() => new SPxLeastSqSC<R>(this);

    /// <summary>set Real param (conjugate gradient accuracy)</summary>
    public override void SetRealParam(R param, string name = "realparam")
    {
        Debug.Assert(param >= R.One);
        _acrcydivisor = param;
    }

    /// <summary>set int param (maximal conjugate gradient rounds)</summary>
    public override void SetIntParam(int param, string name = "intparam")
    {
        Debug.Assert(param >= 0);
        _maxrounds = param;
    }

    /* update scaling vector */
    private static void UpdateScale(SSVectorBase<R> vecnnzeroes, SSVectorBase<R> resnvec, SSVectorBase<R> tmpvec,
        ref SSVectorBase<R> psccurr, ref SSVectorBase<R> pscprev, R qcurr, R qprev, R eprev1, R eprev2, R epsilon)
    {
        Debug.Assert(qcurr * qprev != R.Zero);

        R fac = -(eprev1 * eprev2);

        pscprev -= psccurr;

        if (Spx.IsZero(fac, epsilon))
            pscprev.Clear();
        else
            pscprev *= fac;

        pscprev += tmpvec.AssignPWproduct4setup(resnvec, vecnnzeroes);
        pscprev *= R.One / (qcurr * qprev);
        pscprev += psccurr;

        // swap pointers
        (psccurr, pscprev) = (pscprev, psccurr);
    }

    /* update scaling vector after main loop */
    private static void UpdateScaleFinal(SSVectorBase<R> vecnnzeroes, SSVectorBase<R> resnvec, SSVectorBase<R> tmpvec,
        ref SSVectorBase<R> psccurr, ref SSVectorBase<R> pscprev, R q, R eprev1, R eprev2, R epsilon)
    {
        Debug.Assert(q != R.Zero);

        R fac = -(eprev1 * eprev2);

        pscprev -= psccurr;

        if (Spx.IsZero(fac, epsilon))
            pscprev.Clear();
        else
            pscprev *= fac;

        pscprev += tmpvec.AssignPWproduct4setup(resnvec, vecnnzeroes);
        pscprev *= R.One / q;
        pscprev += psccurr;

        psccurr = pscprev;
    }

    /* update residual vector */
    private static void UpdateRes(SVSetBase<R> facset, SSVectorBase<R> resvecprev, SSVectorBase<R> resvec,
        SSVectorBase<R> tmpvec, R eprev, R qcurr, R epsilon)
    {
        Debug.Assert(qcurr != R.Zero);

        if (Spx.IsZero(eprev, epsilon))
            resvec.Clear();
        else
            resvec *= eprev;

        int dummy1 = 0;
        int dummy2 = 0;

        tmpvec.Assign2product4setup(facset, resvecprev, null, null, ref dummy1, ref dummy2);
        tmpvec.Setup();

        resvec += tmpvec;

        resvec *= (Num<R>.MinusOne / qcurr);
        resvec.Setup();
    }

    /* initialize constant vectors and matrices */
    private static void InitConstVecs(SVSetBase<R> vecset, SVSetBase<R> facset, SSVectorBase<R> veclogs,
        SSVectorBase<R> vecnnzinv, R epsilon)
    {
        int nvec = vecset.Num;

        for (int k = 0; k < nvec; ++k)
        {
            R logsum = R.Zero;
            int nnz = 0;
            // get kth row or column of LP
            SVectorBase<R> lpvec = vecset[k];
            int size = lpvec.Size;

            for (int i = 0; i < size; ++i)
            {
                R a = lpvec.Value(i);

                if (!Spx.IsZero(a, epsilon))
                {
                    logsum += Num<R>.From(Math.Log2(Num<R>.ToDouble(R.Abs(a)))); // todo spxLog2?
                    nnz++;
                }
            }

            R nnzinv;

            if (nnz > 0)
            {
                nnzinv = R.One / R.CreateTruncating(nnz);
            }
            else
            {
                /* all-0 entries */
                logsum = R.One;
                nnzinv = R.One;
            }

            veclogs.Add(k, logsum);
            vecnnzinv.Add(k, nnzinv);

            /* create new vector for facset */
            SVectorBase<R> vecnew = facset.Create(nnz);

            for (int i = 0; i < size; ++i)
            {
                if (!Spx.IsZero(lpvec.Value(i), epsilon))
                    vecnew.Add(lpvec.Index(i), nnzinv);
            }

            vecnew.Sort();
        }

        Debug.Assert(veclogs.IsSetup());
        Debug.Assert(vecnnzinv.IsSetup());
    }

    // todo refactor this method. Has no abstraction and is too long
    public override void Scale(SPxLPBase<R> lp, bool persistent = true)
    {
        spxout?.Msg(SPxOut.Verbosity.Info1, "Least squares LP scaling" + (persistent ? " (persistent)" : "") + "\n");

        Setup(lp);

        int nrows = lp.NRows;
        int ncols = lp.NCols;
        int lpnnz = lp.NNzos();

        // is contraints matrix empty?
        //todo don't create the scaler in this case!
        if (lpnnz == 0)
        {
            // to keep the invariants, we still need to call this method
            ApplyScaling(lp);
            return;
        }

        Debug.Assert(nrows > 0 && ncols > 0 && lpnnz > 0);

        /* constant factor matrices;
         * in Curtis-Reid article
         * facnrows equals E^T M^(-1)
         * facncols equals E N^(-1)
         * */
        var facnrows = new SVSetBase<R>(nrows, nrows, 1.1, 1.2);
        var facncols = new SVSetBase<R>(ncols, ncols, 1.1, 1.2);

        Tolerances? tols = _tolerances;

        /* column scaling factor vectors */
        var colscale1 = new SSVectorBase<R>(ncols, tols);
        var colscale2 = new SSVectorBase<R>(ncols, tols);

        /* row scaling factor vectors */
        var rowscale1 = new SSVectorBase<R>(nrows, tols);
        var rowscale2 = new SSVectorBase<R>(nrows, tols);

        /* residual vectors */
        var resnrows = new SSVectorBase<R>(nrows, tols);
        var resncols = new SSVectorBase<R>(ncols, tols);

        /* vectors to store temporary values */
        var tmprows = new SSVectorBase<R>(nrows, tols);
        var tmpcols = new SSVectorBase<R>(ncols, tols);

        /* vectors storing the row and column sums (respectively) of logarithms of
         *(absolute values of) non-zero elements of left hand matrix of LP
         */
        var rowlogs = new SSVectorBase<R>(nrows, tols);
        var collogs = new SSVectorBase<R>(ncols, tols);

        /* vectors storing the inverted number of non-zeros in each row and column
         *(respectively) of left hand matrix of LP
         */
        var rownnzinv = new SSVectorBase<R>(nrows, tols);
        var colnnzinv = new SSVectorBase<R>(ncols, tols);

        /* VectorBase<R> pointers */
        SSVectorBase<R> csccurr = colscale1;
        SSVectorBase<R> cscprev = colscale2;
        SSVectorBase<R> rsccurr = rowscale1;
        SSVectorBase<R> rscprev = rowscale2;

        if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
        {
            spxout.Out.Write("before scaling:")
                .Write(" min= ").Write(lp.MinAbsNzo())
                .Write(" max= ").Write(lp.MaxAbsNzo())
                .Write(" col-ratio= ").Write(MaxColRatio(lp))
                .Write(" row-ratio= ").Write(MaxRowRatio(lp)).Endl();
            spxout.End(old);
        }

        /* initialize scalars, vectors and matrices */

        Debug.Assert(_acrcydivisor > R.Zero);

        R smax = R.CreateTruncating(lpnnz) / _acrcydivisor;
        R qcurr = R.One;
        R qprev = R.Zero;

        var eprev = new R[3];
        R eps = Num<R>.From(_tolerances!.Epsilon);

        InitConstVecs(lp._rows, facnrows, rowlogs, rownnzinv, eps);
        InitConstVecs(lp._cols, facncols, collogs, colnnzinv, eps);

        Debug.Assert(tmprows.IsSetup() && tmpcols.IsSetup());
        Debug.Assert(rowscale1.IsSetup() && rowscale2.IsSetup());
        Debug.Assert(colscale1.IsSetup() && colscale2.IsSetup());

        // compute first residual vector r0
        int dummy1 = 0;
        int dummy2 = 0;
        resncols.Assign(collogs - tmpcols.Assign2product4setup(facnrows, rowlogs, null, null, ref dummy1, ref dummy2));

        resncols.Setup();
        resnrows.Setup();

        rowscale1.AssignPWproduct4setup(rownnzinv, rowlogs);
        rowscale2.Assign(rowscale1);

        R scurr = resncols * tmpcols.AssignPWproduct4setup(colnnzinv, resncols);

        int k;

        /* conjugate gradient loop */
        for (k = 0; k < _maxrounds; ++k)
        {
            R sprev = scurr;

            // termination criterion met?
            if (scurr < smax)
                break;

            // is k even?
            if ((k % 2) == 0)
            {
                // not in first iteration?
                if (k != 0) // true, then update row scaling factor vector
                    UpdateScale(rownnzinv, resnrows, tmprows, ref rsccurr, ref rscprev, qcurr, qprev, eprev[1], eprev[2], eps);

                UpdateRes(facncols, resncols, resnrows, tmprows, eprev[0], qcurr, eps);
                scurr = resnrows * tmprows.AssignPWproduct4setup(resnrows, rownnzinv);
            }
            else // k is odd
            {
                // update column scaling factor vector
                UpdateScale(colnnzinv, resncols, tmpcols, ref csccurr, ref cscprev, qcurr, qprev, eprev[1], eprev[2], eps);

                UpdateRes(facnrows, resnrows, resncols, tmpcols, eprev[0], qcurr, eps);
                scurr = resncols * tmpcols.AssignPWproduct4setup(resncols, colnnzinv);
            }

            // shift eprev entries one to the right
            for (int l = 2; l > 0; --l)
                eprev[l] = eprev[l - 1];

            Debug.Assert(Spx.IsNotZero(sprev, eps));

            eprev[0] = (qcurr * scurr) / sprev;

            R tmp = qcurr;
            qcurr = R.One - eprev[0];
            qprev = tmp;
        }

        if (k > 0 && (k % 2) == 0)
        {
            // update column scaling factor vector
            UpdateScaleFinal(colnnzinv, resncols, tmpcols, ref csccurr, ref cscprev, qprev, eprev[1], eprev[2], eps);
        }
        else if (k > 0)
        {
            // update row scaling factor vector
            UpdateScaleFinal(rownnzinv, resnrows, tmprows, ref rsccurr, ref rscprev, qprev, eprev[1], eprev[2], eps);
        }

        /* compute actual scaling factors */

        SSVectorBase<R> rowscale = rsccurr;
        SSVectorBase<R> colscale = csccurr;

        int[] colscaleExp = _activeCols!._scaleExp;
        int[] rowscaleExp = _activeRows!._scaleExp;

        for (k = 0; k < nrows; ++k)
            rowscaleExp[k] = -int.CreateTruncating(rowscale[k] + ((rowscale[k] >= R.Zero) ? Num<R>.Half : -Num<R>.Half));

        for (k = 0; k < ncols; ++k)
            colscaleExp[k] = -int.CreateTruncating(colscale[k] + ((colscale[k] >= R.Zero) ? Num<R>.Half : -Num<R>.Half));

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
