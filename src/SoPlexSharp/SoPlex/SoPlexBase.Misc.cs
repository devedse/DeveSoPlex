// Port of soplex.hpp (SoPlex 9.0.0): status/version printing and real/rational LP consistency checks.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    /// <summary>prints status</summary>
    public void PrintStatus(OStream os, SPxSolverStatus stat)
    {
        os.Write("SoPlex status       : ");

        switch (stat)
        {
            case SPxSolverStatus.Error:
                os.Write("error [unspecified]");
                break;
            case SPxSolverStatus.NoRatioTester:
                os.Write("error [no ratiotester loaded]");
                break;
            case SPxSolverStatus.NoPricer:
                os.Write("error [no pricer loaded]");
                break;
            case SPxSolverStatus.NoSolver:
                os.Write("error [no linear solver loaded]");
                break;
            case SPxSolverStatus.NotInit:
                os.Write("error [not initialized]");
                break;
            case SPxSolverStatus.AbortCycling:
                os.Write("solving aborted [cycling]");
                break;
            case SPxSolverStatus.AbortTime:
                os.Write("solving aborted [time limit reached]");
                break;
            case SPxSolverStatus.AbortIter:
                os.Write("solving aborted [iteration limit reached]");
                break;
            case SPxSolverStatus.AbortValue:
                os.Write("solving aborted [objective limit reached]");
                break;
            case SPxSolverStatus.NoProblem:
                os.Write("no problem loaded");
                break;
            case SPxSolverStatus.Regular:
                os.Write("basis is regular");
                break;
            case SPxSolverStatus.Singular:
                os.Write("basis is singular");
                break;
            case SPxSolverStatus.Optimal:
                os.Write("problem is solved [optimal]");
                break;
            case SPxSolverStatus.Unbounded:
                os.Write("problem is solved [unbounded]");
                break;
            case SPxSolverStatus.Infeasible:
                os.Write("problem is solved [infeasible]");
                break;
            case SPxSolverStatus.INForUNBD:
                os.Write("problem is solved [infeasible or unbounded]");
                break;
            case SPxSolverStatus.OptimalUnscaledViolations:
                os.Write("problem is solved [optimal with unscaled violations]");
                break;
            default:
                os.Write("unknown");
                break;
        }

        os.Write("\n");
    }

    /// <summary>prints version and compilation options</summary>
    public void PrintVersion()
    {
        spxout.Info1("SoPlex version " + (Spx.Version / 100) + "." + (Spx.Version % 100 / 10) + "." + (Spx.Version % 10));
#if DEBUG
        spxout.Info1(" [mode: debug]");
#else
        spxout.Info1(" [mode: optimized]");
#endif
        spxout.Info1(" [precision: " + Unsafe.SizeOf<R>() + " byte]");
        spxout.Info1(" [rational: System.Numerics.BigInteger]");
        spxout.Info1(" [PaPILO n/a]");
        spxout.Info1(" [GitHash: " + Spx.GitHash + "]\n");
    }

    /// <summary>prints external libraries</summary>
    public void PrintExternalCodes()
    {
        spxout.Info1("External libraries:");
        spxout.Info1("\n");

        // the .NET runtime replaces Boost/GMP (exact rational arithmetic via System.Numerics.BigInteger) and ZLIB
        // (System.IO.Compression); as in the C++ code, the stream is left-adjusted afterwards
        if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
        {
            spxout.Out.Write("  .NET ").Left().SetW(15).Write(Environment.Version.ToString())
                .Write(" .NET runtime: BigInteger rational arithmetic, GZip decompression (dot.net)\n");
            spxout.End(old);
        }
    }

    /// <summary>checks if real LP and rational LP are in sync; dimensions will always be compared, vector and matrix
    /// values only if the respective parameter is set to true. If quiet is set to true the function will only
    /// display which vectors are different.</summary>
    public bool AreLPsInSync(bool checkVecVals = true, bool checkMatVals = false, bool quiet = false)
    {
        bool result = true;
        bool nRowsMatch = true;
        bool nColsMatch = true;
        bool rhsDimMatch = true;
        bool lhsDimMatch = true;
        bool maxObjDimMatch = true;
        bool upperDimMatch = true;
        bool lowerDimMatch = true;

        SPxLPBase<Rational> rlp = _rationalLP!;

        void Info(string text)
        {
            if (spxout.Begin(SPxOut.Verbosity.Info1, out var old))
            {
                spxout.Out.Write(text).Endl();
                spxout.End(old);
            }
        }

        // compare number of Rows
        if (_realLP.NRows != rlp.NRows)
        {
            Info("The number of Rows in the R LP does not match the one in the Rational LP."
                 + " R LP: " + _realLP.NRows + "  Rational LP: " + rlp.NRows);
            result = false;
            nRowsMatch = false;
        }

        // compare number of Columns
        if (_realLP.NCols != rlp.NCols)
        {
            Info("The number of Columns in the R LP does not match the one in the Rational LP."
                 + " R LP: " + _realLP.NCols + "  Rational LP: " + rlp.NCols);
            result = false;
            nColsMatch = false;
        }

        // compare number of nonZeros
        if (_realLP.NNzos() != rlp.NNzos())
        {
            Info("The number of nonZeros in the R LP does not match the one in the Rational LP."
                 + " R LP: " + _realLP.NNzos() + "  Rational LP: " + rlp.NNzos());
            result = false;
        }

        // compare the dimensions of the right hand side vectors
        if (_realLP.Rhs().Dim != rlp.Rhs().Dim)
        {
            Info("The dimension of the right hand side vector of the R LP does not match the one of the Rational LP."
                 + " R LP: " + _realLP.Rhs().Dim + "  Rational LP: " + rlp.Rhs().Dim);
            result = false;
            rhsDimMatch = false;
        }

        // compare the dimensions of the left hand side vectors
        if (_realLP.Lhs().Dim != rlp.Lhs().Dim)
        {
            Info("The dimension of the left hand side vector of the R LP does not match the one of the Rational LP."
                 + " R LP: " + _realLP.Lhs().Dim + "  Rational LP: " + rlp.Lhs().Dim);
            result = false;
            lhsDimMatch = false;
        }

        // compare the dimensions of the objective function vectors
        if (_realLP.MaxObj().Dim != rlp.MaxObj().Dim)
        {
            Info("The dimension of the objective function vector of the R LP does not match the one of the Rational LP."
                 + " R LP: " + _realLP.MaxObj().Dim + "  Rational LP: " + rlp.MaxObj().Dim);
            result = false;
            maxObjDimMatch = false;
        }

        // compare the sense
        if (_realLP.SpxSense() != rlp.SpxSense())
        {
            Info("The objective function sense of the R LP does not match the one of the Rational LP."
                 + " Real LP: " + (_realLP.SpxSense() == SPxSense.Minimize ? "MIN" : "MAX")
                 + "  Rational LP: " + (rlp.SpxSense() == SPxSense.Minimize ? "MIN" : "MAX"));
            result = false;
        }

        // compare the dimensions of upper bound vectors
        if (_realLP.Upper().Dim != rlp.Upper().Dim)
        {
            Info("The dimension of the upper bound vector of the R LP does not match the one of the Rational LP."
                 + " R LP: " + _realLP.Upper().Dim + "  Rational LP: " + rlp.Upper().Dim);
            result = false;
            upperDimMatch = false;
        }

        // compare the dimensions of the objective function vectors
        if (_realLP.Lower().Dim != rlp.Lower().Dim)
        {
            Info("The dimension of the lower bound vector of the R LP does not match the one of the Rational LP."
                 + " R LP: " + _realLP.Lower().Dim + "  Rational LP: " + rlp.Lower().Dim);
            result = false;
            lowerDimMatch = false;
        }

        R infty = InftyParam;

        // compares the values of the rhs, lhs, maxObj, upper, lower vectors
        if (checkVecVals)
        {
            bool rhsValMatch = true;
            bool lhsValMatch = true;
            bool maxObjValMatch = true;
            bool upperValMatch = true;
            bool lowerValMatch = true;

            // compares the values of the right hand side vectors
            if (rhsDimMatch)
            {
                for (int i = 0; i < _realLP.Rhs().Dim; i++)
                {
                    R rv = _realLP.Rhs()[i];
                    Rational qv = rlp.Rhs()[i];

                    if ((rv >= infty) != (qv >= _rationalPosInfty)
                        || (rv < infty && qv < _rationalPosInfty && !Rational.IsAdjacentTo(qv, Num<R>.ToDouble(rv))))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + i + " of the right hand side vectors don't match."
                                 + " R LP: " + OStream.Format(rv) + "  Rational LP: " + qv);
                        }

                        rhsValMatch = false;
                        result = false;
                    }
                }

                if (!rhsValMatch && quiet)
                    Info("The values of the right hand side vectors don't match.");
            }

            // compares the values of the left hand side vectors
            if (lhsDimMatch)
            {
                for (int i = 0; i < _realLP.Lhs().Dim; i++)
                {
                    R rv = _realLP.Lhs()[i];
                    Rational qv = rlp.Lhs()[i];

                    if ((rv <= -infty) != (qv <= _rationalNegInfty)
                        || (rv > -infty && qv > _rationalNegInfty && !Rational.IsAdjacentTo(qv, Num<R>.ToDouble(rv))))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + i + " of the left hand side vectors don't match."
                                 + " R LP: " + OStream.Format(rv) + "  Rational LP: " + qv);
                        }

                        lhsValMatch = false;
                        result = false;
                    }
                }

                if (!lhsValMatch && quiet)
                    Info("The values of the left hand side vectors don't match.");
            }

            // compares the values of the objective function vectors
            if (maxObjDimMatch)
            {
                for (int i = 0; i < _realLP.MaxObj().Dim; i++)
                {
                    if (!Rational.IsAdjacentTo(rlp.MaxObj()[i], Num<R>.ToDouble(_realLP.MaxObj()[i])))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + i + " of the objective function vectors don't match."
                                 + " R LP: " + OStream.Format(_realLP.MaxObj()[i]) + "  Rational LP: " + rlp.MaxObj()[i]);
                        }

                        maxObjValMatch = false;
                        result = false;
                    }
                }

                if (!maxObjValMatch && quiet)
                    Info("The values of the objective function vectors don't match.");
            }

            // compares the values of the upper bound vectors
            if (upperDimMatch)
            {
                for (int i = 0; i < _realLP.Upper().Dim; i++)
                {
                    R rv = _realLP.Upper()[i];
                    Rational qv = rlp.Upper()[i];

                    if ((rv >= infty) != (qv >= _rationalPosInfty)
                        || (rv < infty && qv < _rationalPosInfty && !Rational.IsAdjacentTo(qv, Num<R>.ToDouble(rv))))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + i + " of the upper bound vectors don't match."
                                 + " R LP: " + OStream.Format(rv) + "  Rational LP: " + qv);
                        }

                        upperValMatch = false;
                        result = false;
                    }
                }

                if (!upperValMatch && quiet)
                    Info("The values of the upper bound vectors don't match.");
            }

            // compares the values of the lower bound vectors
            if (lowerDimMatch)
            {
                for (int i = 0; i < _realLP.Lower().Dim; i++)
                {
                    R rv = _realLP.Lower()[i];
                    Rational qv = rlp.Lower()[i];

                    if ((rv <= -infty) != (qv <= _rationalNegInfty)
                        || (rv >= -infty && qv > _rationalNegInfty && !Rational.IsAdjacentTo(qv, Num<R>.ToDouble(rv))))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + i + " of the lower bound vectors don't match."
                                 + " R LP: " + OStream.Format(rv) + "  Rational LP: " + qv);
                        }

                        lowerValMatch = false;
                        result = false;
                    }
                }

                if (!lowerValMatch && quiet)
                    Info("The values of the lower bound vectors don't match.");
            }
        }

        // compare the values of the matrix
        if (checkMatVals && nRowsMatch && nColsMatch)
        {
            bool matrixValMatch = true;

            for (int i = 0; i < _realLP.NCols; i++)
            {
                for (int j = 0; j < _realLP.NRows; j++)
                {
                    if (!Rational.IsAdjacentTo(rlp.ColVector(i)[j], Num<R>.ToDouble(_realLP.ColVector(i)[j])))
                    {
                        if (!quiet)
                        {
                            Info("Entries number " + j + " of column number " + i + " don't match."
                                 + " R LP: " + OStream.Format(_realLP.ColVector(i)[j]) + "  Rational LP: " + rlp.ColVector(i)[j]);
                        }

                        matrixValMatch = false;
                        result = false;
                    }
                }
            }

            if (!matrixValMatch && quiet)
                Info("The values of the matrices don't match.");
        }

        return result;
    }
}
