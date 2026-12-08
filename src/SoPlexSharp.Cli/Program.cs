// Port of soplexmain.cpp (SoPlex 9.0.0): command line interface of the SoPlex LP solver.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Numerics;
using SoPlexSharp;

namespace SoPlexSharp.Cli;

internal static class Program
{
    private const string Usage =
        "general options:\n"
        + "  --version              print version and compiler information\n"
        + "  --readbas=<basfile>    read starting basis from file\n"
        + "  --writebas=<basfile>   write terminal basis to file\n"
        + "  --writefile=<lpfile>   write LP to file in LP or MPS format depending on extension\n"
        + "  --writedual=<lpfile>   write the dual LP to a file in LP or MPS formal depending on extension\n"
        + "  --<type>:<name>=<val>  change parameter value using syntax of settings file entries\n"
        + "  --loadset=<setfile>    load parameters from settings file (overruled by command line parameters)\n"
        + "  --saveset=<setfile>    save parameters to settings file\n"
        + "  --diffset=<setfile>    save modified parameters to settings file\n"
        + "  --extsol=<value>       external solution for soplex to use for validation\n"
        + "\n"
        + "limits and tolerances:\n"
        + "  -t<s>                  set time limit to <s> seconds\n"
        + "  -i<n>                  set iteration limit to <n>\n"
        + "  -f<eps>                set primal feasibility tolerance to <eps>\n"
        + "  -o<eps>                set dual feasibility (optimality) tolerance to <eps>\n"
        + "  -l<eps>                set validation tolerance to <eps>\n"
        + "\n"
        + "algorithmic settings (* indicates default):\n"
        + "  --readmode=<value>     choose reading mode for <lpfile> (0* - floating-point, 1 - rational)\n"
        + "  --solvemode=<value>    choose solving mode (0 - floating-point solve, 1* - auto, 2 - exact rational solve)\n"
        + "  --arithmetic=<value>   choose base arithmetic type (0 - double, 1 - quadprecision, 2 - higher multiprecision)\n"
        + "  -s<value>              choose simplifier/presolver (0 - off, 1* - internal, 2*- PaPILO)\n"
        + "  -g<value>              choose scaling (0 - off, 1 - uni-equilibrium, 2* - bi-equilibrium, 3 - geometric, 4 - iterated geometric, 5 - least squares, 6 - geometric-equilibrium)\n"
        + "  -p<value>              choose pricing (0* - auto, 1 - dantzig, 2 - parmult, 3 - devex, 4 - quicksteep, 5 - steep)\n"
        + "  -r<value>              choose ratio tester (0 - textbook, 1 - harris, 2 - fast, 3* - boundflipping)\n"
        + "\n"
        + "display options:\n"
        + "  -v<level>              set verbosity to <level> (0 - error, 3 - normal, 5 - high)\n"
        + "  -x=<solfile>           print primal solution to file (or just -x to print to terminal)\n"
        + "  -y=<solfile>           print dual multipliers to file (or just -y to print to terminal)\n"
        + "  -X=<solfile>           print primal solution in rational numbers to file (or just -X to print to terminal)\n"
        + "  -Y=<solfile>           print dual multipliers in rational numbers to file (or just -Y to print to terminal)\n"
        + "  -q                     display detailed statistics\n"
        + "  -c                     perform final check of optimal solution in original problem\n"
        + "\n";

    /// <summary>runs SoPlex command line</summary>
    public static int Main(string[] args)
    {
        // C-style argv: argv[0] is the program name
        string[] argv = new string[args.Length + 1];
        argv[0] = "soplex";
        Array.Copy(args, 0, argv, 1, args.Length);

        try
        {
            return MainImpl(argv);
        }
        finally
        {
            OStream.Cout.Flush();
            OStream.Cerr.Flush();
        }
    }

    private static int MainImpl(string[] argv)
    {
        int arithmetic = 0;
        int precision = 0;

        // read arguments from command line
        for (int optidx = 1; optidx < argv.Length; optidx++)
        {
            string option = argv[optidx];

            // we reached <lpfile>
            if (At(option, 0) != '-')
                continue;

            // option string must start with '-', followed by at least one character; allowed two-character options
            // are -x, -y, -X, -Y, -q, and -c, but -x, -y, -X and -Y may have also parameters.
            if (!IsValidOptionShape(option))
            {
                PrintUsage(argv, optidx);
                return 1;
            }

            // find out which arithmetic soplex should be run in, the rest happens in RunSoPlex
            if (option[1] == '-')
            {
                string opt = option[2..];

                // --arithmetic=<value> : choose base arithmetic type (0 - double, 1 - quadprecision, 2 - higher
                // multiprecision); only need to do something here if multi or quad, the rest is handled in RunSoPlex
                if (opt.StartsWith("arithmetic=", StringComparison.Ordinal))
                {
                    if (At(opt, 11) == '1')
                    {
                        SPxOut.Error("Cannot set arithmetic type to quadprecision - Soplex compiled without quadprecision support\n");
                        PrintUsage(argv, 0);
                        return 1;
                    }
                    else if (At(opt, 11) == '2')
                    {
                        SPxOut.Error("Cannot set arithmetic type to multiprecision - SoPlexSharp does not support multiprecision floating-point arithmetic\n");
                        PrintUsage(argv, 0);
                        return 1;
                    }
                }
                // set precision
                else if (opt.StartsWith("precision=", StringComparison.Ordinal))
                {
                    precision = CParse.Atoi(opt[10..]);
                }
            }
        }

        if (precision != 0 && arithmetic != 2)
            SPxOut.Error("Setting precision to non-default value without enabling multiprecision solve has no effect\n");

        // double
        RunSoPlex<double>(argv);

        // sic: the C++ main() ignores the return value of runSoPlex()
        return 0;
    }

    /// <summary>character at position i of a C string: '\0' at the end; positions beyond the terminator read the
    /// following memory in C (usually the next argument), modeled as a non-terminating character</summary>
    private static char At(string s, int i) => i < s.Length ? s[i] : i == s.Length ? '\0' : '\x01';

    private static bool IsValidOptionShape(string option)
        => !(At(option, 1) == '\0'
             || (At(option, 2) == '\0' && !"xyXYqc".Contains(At(option, 1)))
             || (At(option, 3) == '\0' && "xyXY".Contains(At(option, 1))));

    /// <summary>prints usage and command line options</summary>
    private static void PrintUsage(string[] argv, int idx)
    {
        OStream err = OStream.Cerr;

        if (idx <= 0)
            err.Write("missing input file\n\n");
        else
            err.Write("invalid option \"").Write(argv[idx]).Write("\"\n\n");

        err.Write("usage: ").Write(argv[0]).Write(" ").Write("[options] <lpfile>\n")
            .Write("  <lpfile>               linear program as .mps[.gz] or .lp[.gz] file\n\n")
            .Write(Usage);
    }

    /// <summary>prints a message at verbosity level INFO1 using the given writer</summary>
    private static void Info1<R>(SoPlexBase<R> soplex, Action<OStream> write) where R : struct, INumber<R>
    {
        if (soplex.spxout.Begin(SPxOut.Verbosity.Info1, out var old))
        {
            write(soplex.spxout.Out);
            soplex.spxout.End(old);
        }
    }

    /// <summary>performs external feasibility check with real type</summary>
    private static void CheckSolutionReal<R>(SoPlexBase<R> soplex) where R : struct, INumber<R>
    {
        if (soplex.HasPrimal())
        {
            if (soplex.GetBoundViolation(out R boundviol, out _) && soplex.GetRowViolation(out R rowviol, out _))
            {
                Info1(soplex, os =>
                {
                    R maxviol = boundviol > rowviol ? boundviol : rowviol;
                    bool feasible = maxviol <= Num<R>.From(soplex.GetRealParam(RealParam.FeasTol));
                    os.Write("Primal solution ").Write(feasible ? "feasible" : "infeasible")
                      .Write(" in original problem (max. violation = ").Scientific().Write(maxviol)
                      .SetPrecision(8).Fixed().Write(").\n");
                });
            }
            else
            {
                Info1(soplex, os => os.Write("Could not check primal solution.\n"));
            }
        }
        else
        {
            Info1(soplex, os => os.Write("No primal solution available.\n"));
        }

        if (soplex.HasDual())
        {
            if (soplex.GetRedCostViolation(out R redcostviol, out _) && soplex.GetDualViolation(out R dualviol, out _))
            {
                Info1(soplex, os =>
                {
                    R maxviol = redcostviol > dualviol ? redcostviol : dualviol;
                    bool feasible = maxviol <= Num<R>.From(soplex.GetRealParam(RealParam.OptTol));
                    os.Write("Dual solution ").Write(feasible ? "feasible" : "infeasible")
                      .Write(" in original problem (max. violation = ").Scientific().Write(maxviol)
                      .SetPrecision(8).Fixed().Write(").\n");
                });
            }
            else
            {
                Info1(soplex, os => os.Write("Could not check dual solution.\n"));
            }
        }
        else
        {
            Info1(soplex, os => os.Write("No dual solution available.\n"));
        }
    }

    /// <summary>performs external feasibility check with rational type</summary>
    private static void CheckSolutionRational<R>(SoPlexBase<R> soplex) where R : struct, INumber<R>
    {
        if (soplex.HasPrimal())
        {
            if (soplex.GetBoundViolationRational(out Rational boundviol, out _) && soplex.GetRowViolationRational(out Rational rowviol, out _))
            {
                Info1(soplex, os =>
                {
                    Rational maxviol = boundviol > rowviol ? boundviol : rowviol;
                    bool feasible = maxviol <= soplex.GetRealParam(RealParam.FeasTol);
                    os.Write("Primal solution ").Write(feasible ? "feasible" : "infeasible")
                      .Write(" in original problem (max. violation = ").Write(maxviol).Write(").\n");
                });
            }
            else
            {
                Info1(soplex, os => os.Write("Could not check primal solution.\n"));
            }
        }
        else
        {
            Info1(soplex, os => os.Write("No primal solution available.\n"));
        }

        if (soplex.HasDual())
        {
            if (soplex.GetRedCostViolationRational(out Rational redcostviol, out _) && soplex.GetDualViolationRational(out Rational dualviol, out _))
            {
                Info1(soplex, os =>
                {
                    Rational maxviol = redcostviol > dualviol ? redcostviol : dualviol;
                    bool feasible = maxviol <= soplex.GetRealParam(RealParam.OptTol);
                    os.Write("Dual solution ").Write(feasible ? "feasible" : "infeasible")
                      .Write(" in original problem (max. violation = ").Write(maxviol).Write(").\n");
                });
            }
            else
            {
                Info1(soplex, os => os.Write("Could not check dual solution.\n"));
            }
        }
        else
        {
            Info1(soplex, os => os.Write("No dual solution available.\n"));
        }
    }

    /// <summary>performs external feasibility check according to check mode</summary>
    private static void CheckSolution<R>(SoPlexBase<R> soplex) where R : struct, INumber<R>
    {
        if (soplex.GetIntParam(IntParam.CheckMode) == SoPlexConst.CheckModeRational
            || (soplex.GetIntParam(IntParam.CheckMode) == SoPlexConst.CheckModeAuto
                && soplex.GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeRational))
        {
            CheckSolutionRational(soplex);
        }
        else
        {
            CheckSolutionReal(soplex);
        }

        Info1(soplex, os => os.Write("\n"));
    }

    private static int PrintPrecision<R>(SoPlexBase<R> soplex) where R : struct, INumber<R>
        => (int)-Math.Log10(soplex.Tolerances.Epsilon);

    private static bool IsNotZero<R>(R v, SoPlexBase<R> soplex) where R : struct, INumber<R>
        => Spx.IsNotZero(v, Num<R>.From(soplex.Tolerances.Epsilon));

    /// <summary>writes the primal solution (or ray) of the given kinds to the stream</summary>
    private static void PrimalSolution<R>(SoPlexBase<R> soplex, NameSet colnames, bool real, bool rational, Action<Action<OStream>> emit)
        where R : struct, INumber<R>
    {
        int printprec = PrintPrecision(soplex);
        int printwidth = printprec + 10;
        double eps = soplex.Tolerances.Epsilon;

        if (real)
        {
            var primal = new VectorBase<R>(soplex.NumCols);

            if (soplex.GetPrimalRay(primal))
            {
                emit(os => os.Write("\nPrimal ray (name, value):\n"));

                for (int i = 0; i < soplex.NumCols; ++i)
                {
                    if (IsNotZero(primal[i], soplex))
                    {
                        int k = i;
                        emit(os => os.Write(colnames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(primal[k]).Endl());
                    }
                }

                emit(os => os.Write("All other entries are zero (within ").SetPrecision(1).Scientific().Write(eps)
                    .SetPrecision(8).Fixed().Write(").").Endl());
            }
            else if (soplex.IsPrimalFeasible() && soplex.GetPrimal(primal))
            {
                int nNonzeros = 0;
                emit(os => os.Write("\nPrimal solution (name, value):\n"));

                for (int i = 0; i < soplex.NumCols; ++i)
                {
                    if (IsNotZero(primal[i], soplex))
                    {
                        int k = i;
                        emit(os => os.Write(colnames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(primal[k]).Endl());
                        ++nNonzeros;
                    }
                }

                emit(os => os.Write("All other variables are zero (within ").SetPrecision(1).Scientific().Write(eps)
                    .SetPrecision(8).Fixed().Write("). Solution has ").Write(nNonzeros).Write(" nonzero entries.").Endl());
            }
            else
                emit(os => os.Write("No primal information available.\n"));
        }

        if (rational)
        {
            var primal = new VectorBase<Rational>(soplex.NumCols);

            if (soplex.GetPrimalRayRational(primal))
            {
                emit(os => os.Write("\nPrimal ray (name, value):\n"));

                for (int i = 0; i < soplex.NumCols; ++i)
                {
                    if (primal[i].Sign != 0)
                    {
                        int k = i;
                        emit(os => os.Write(colnames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(primal[k]).Endl());
                    }
                }

                emit(os => os.Write("All other entries are zero.").Endl());
            }

            if (soplex.IsPrimalFeasible() && soplex.GetPrimalRational(primal))
            {
                int nNonzeros = 0;
                emit(os => os.Write("\nPrimal solution (name, value):\n"));

                for (int i = 0; i < soplex.NumColsRational(); ++i)
                {
                    if (primal[i].Sign != 0)
                    {
                        int k = i;
                        emit(os => os.Write(colnames[k]).Write("\t").Write(primal[k]).Endl());
                        ++nNonzeros;
                    }
                }

                emit(os => os.Write("All other variables are zero. Solution has ").Write(nNonzeros).Write(" nonzero entries.").Endl());
            }
            else
                emit(os => os.Write("No primal (rational) solution available.\n"));
        }
    }

    /// <summary>writes the dual solution (or Farkas ray) of the given kinds to the stream</summary>
    private static void DualSolution<R>(SoPlexBase<R> soplex, NameSet colnames, NameSet rownames, bool real, bool rational,
        Action<Action<OStream>> emit) where R : struct, INumber<R>
    {
        int printprec = PrintPrecision(soplex);
        int printwidth = printprec + 10;
        double eps = soplex.Tolerances.Epsilon;

        if (real)
        {
            var dual = new VectorBase<R>(soplex.NumRows);

            if (soplex.GetDualFarkas(dual))
            {
                emit(os => os.Write("\nDual ray (name, value):\n"));

                for (int i = 0; i < soplex.NumRows; ++i)
                {
                    if (IsNotZero(dual[i], soplex))
                    {
                        int k = i;
                        emit(os => os.Write(rownames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(dual[k]).Endl());
                    }
                }

                emit(os => os.Write("All other entries are zero (within ").SetPrecision(1).Scientific().Write(eps)
                    .SetPrecision(8).Fixed().Write(").").Endl());
            }
            else if (soplex.IsDualFeasible() && soplex.GetDual(dual))
            {
                emit(os => os.Write("\nDual solution (name, value):\n"));

                for (int i = 0; i < soplex.NumRows; ++i)
                {
                    if (IsNotZero(dual[i], soplex))
                    {
                        int k = i;
                        emit(os => os.Write(rownames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(dual[k]).Endl());
                    }
                }

                emit(os => os.Write("All other dual values are zero (within ").SetPrecision(1).Scientific().Write(eps)
                    .SetPrecision(8).Fixed().Write(").").Endl());

                var redcost = new VectorBase<R>(soplex.NumCols);

                if (soplex.GetRedCost(redcost))
                {
                    emit(os => os.Write("\nReduced costs (name, value):\n"));

                    for (int i = 0; i < soplex.NumCols; ++i)
                    {
                        if (IsNotZero(redcost[i], soplex))
                        {
                            int k = i;
                            emit(os => os.Write(colnames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(redcost[k]).Endl());
                        }
                    }

                    emit(os => os.Write("All other reduced costs are zero (within ").SetPrecision(1).Scientific().Write(eps)
                        .SetPrecision(8).Fixed().Write(").").Endl());
                }
            }
            else
                emit(os => os.Write("No dual information available.\n"));
        }

        if (rational)
        {
            var dual = new VectorBase<Rational>(soplex.NumRows);

            if (soplex.GetDualFarkasRational(dual))
            {
                emit(os => os.Write("\nDual ray (name, value):\n"));

                for (int i = 0; i < soplex.NumRows; ++i)
                {
                    if (dual[i].Sign != 0)
                    {
                        int k = i;
                        emit(os => os.Write(rownames[k]).Write("\t").SetW(printwidth).SetPrecision(printprec).Write(dual[k]).Endl());
                    }
                }

                emit(os => os.Write("All other entries are zero.").Endl());
            }

            if (soplex.IsDualFeasible() && soplex.GetDualRational(dual))
            {
                emit(os => os.Write("\nDual solution (name, value):\n"));

                for (int i = 0; i < soplex.NumRowsRational(); ++i)
                {
                    if (dual[i].Sign != 0)
                    {
                        int k = i;
                        emit(os => os.Write(rownames[k]).Write("\t").Write(dual[k]).Endl());
                    }
                }

                emit(os => os.Write("All other dual values are zero.").Endl());

                var redcost = new VectorBase<Rational>(soplex.NumCols);

                if (soplex.GetRedCostRational(redcost))
                {
                    emit(os => os.Write("\nReduced costs (name, value):\n"));

                    for (int i = 0; i < soplex.NumCols; ++i)
                    {
                        if (redcost[i].Sign != 0)
                        {
                            int k = i;
                            emit(os => os.Write(colnames[k]).Write("\t").Write(redcost[k]).Endl());
                        }
                    }

                    emit(os => os.Write("All other reduced costs are zero.").Endl());
                }
            }
            else
                emit(os => os.Write("No dual (rational) solution available.\n"));
        }
    }

    /// <summary>runs the given writer on a file (appending if requested)</summary>
    private static void WriteToFile(string filename, bool append, Action<Action<Action<OStream>>> body)
    {
        using var writer = new StreamWriter(filename, append);
        var os = new OStream(writer);
        body(write => write(os));
        os.Flush();
    }

    private static void WritePrimalSolution<R>(SoPlexBase<R> soplex, string filename, NameSet colnames, bool real, bool rational, bool append)
        where R : struct, INumber<R>
        => WriteToFile(filename, append, emit => PrimalSolution(soplex, colnames, real, rational, emit));

    private static void WriteDualSolution<R>(SoPlexBase<R> soplex, string filename, NameSet colnames, NameSet rownames, bool real,
        bool rational, bool append) where R : struct, INumber<R>
        => WriteToFile(filename, append, emit => DualSolution(soplex, colnames, rownames, real, rational, emit));

    private static void PrintPrimalSolution<R>(SoPlexBase<R> soplex, NameSet colnames, bool real, bool rational)
        where R : struct, INumber<R>
        => PrimalSolution(soplex, colnames, real, rational, write => Info1(soplex, write));

    private static void PrintDualSolution<R>(SoPlexBase<R> soplex, NameSet colnames, NameSet rownames, bool real, bool rational)
        where R : struct, INumber<R>
        => DualSolution(soplex, colnames, rownames, real, rational, write => Info1(soplex, write));

    /// <summary>runs SoPlex with the command line arguments</summary>
    private static int RunSoPlex<R>(string[] argv) where R : struct, INumber<R>
    {
        SoPlexBase<R>? soplex = null;
        Validation<R> validation;
        int optidx;

        string? lpfilename = null;
        string? readbasname = null;
        string? writebasname = null;
        string? writefilename = null;
        string? writedualfilename = null;
        string? loadsetname = null;
        string? savesetname = null;
        string? diffsetname = null;
        bool printPrimal = false;
        bool printPrimalRational = false;
        bool printDual = false;
        bool printDualRational = false;
        bool displayStatistics = false;
        bool checkSol = false;

        string? primalSolName = null;
        string? dualSolName = null;

        // names for solutions with rational numbers
        string? primalSolNameRational = null;
        string? dualSolNameRational = null;

        int returnValue = 0;

        try
        {
            var rownames = new NameSet();
            var colnames = new NameSet();

            // create default timer (CPU time)
            Timer readingTime = TimerFactory.CreateTimer(Timer.TimerType.UserTime);

            soplex = new SoPlexBase<R>();

            soplex.PrintVersion();
            Info1(soplex, os => os.Write(Spx.CopyrightText).Endl().Endl());

            soplex.PrintExternalCodes();
            Info1(soplex, os => os.Endl());

            validation = new Validation<R>();

            // no options were given
            if (argv.Length <= 1)
            {
                PrintUsage(argv, 0);
                return 1;
            }

            // read arguments from command line
            for (optidx = 1; optidx < argv.Length; optidx++)
            {
                string option = argv[optidx];

                // we reached <lpfile>
                if (At(option, 0) != '-')
                {
                    lpfilename = argv[optidx];
                    continue;
                }

                // option string must start with '-', followed by at least one character; allowed two-character
                // options are -x, -y, -X, -Y, -q, and -c, but -x, -y, -X and -Y may also have parameters, e.g.,
                // -x=<filename>.
                if (!IsValidOptionShape(option))
                {
                    PrintUsage(argv, optidx);
                    return 1;
                }

                switch (option[1])
                {
                    case '-':
                    {
                        string opt = option[2..];

                        // --version : print compiler information
                        if (opt.StartsWith("version", StringComparison.Ordinal))
                        {
                            Info1(soplex, os => os.Write("Compiler: ").Write(".NET " + Environment.Version).Endl());
                            return 0;
                        }
                        // --readbas=<basfile> : read starting basis from file
                        else if (opt.StartsWith("readbas=", StringComparison.Ordinal))
                        {
                            readbasname ??= opt[8..];
                        }
                        // --writebas=<basfile> : write terminal basis to file
                        else if (opt.StartsWith("writebas=", StringComparison.Ordinal))
                        {
                            writebasname ??= opt[9..];
                        }
                        // --writefile=<lpfile> : write LP to file
                        else if (opt.StartsWith("writefile=", StringComparison.Ordinal))
                        {
                            writefilename ??= opt[10..];
                        }
                        // --writedual=<lpfile> : write dual LP to a file
                        else if (opt.StartsWith("writedual=", StringComparison.Ordinal))
                        {
                            writedualfilename ??= opt[10..];
                        }
                        // --loadset=<setfile> : load parameters from settings file
                        else if (opt.StartsWith("loadset=", StringComparison.Ordinal))
                        {
                            if (loadsetname == null)
                            {
                                loadsetname = opt[8..];

                                if (!soplex.LoadSettingsFile(loadsetname))
                                {
                                    PrintUsage(argv, optidx);
                                    return 1;
                                }
                                else
                                {
                                    // we need to start parsing again because some command line parameters might have
                                    // been overwritten
                                    optidx = 0;
                                }
                            }
                        }
                        // --saveset=<setfile> : save parameters to settings file
                        else if (opt.StartsWith("saveset=", StringComparison.Ordinal))
                        {
                            savesetname ??= opt[8..];
                        }
                        // --diffset=<setfile> : save modified parameters to settings file
                        else if (opt.StartsWith("diffset=", StringComparison.Ordinal))
                        {
                            diffsetname ??= opt[8..];
                        }
                        // --readmode=<value> : choose reading mode for <lpfile> (0* - floating-point, 1 - rational)
                        else if (opt.StartsWith("readmode=", StringComparison.Ordinal))
                        {
                            if (!soplex.SetIntParam(IntParam.ReadMode, At(opt, 9) - '0'))
                            {
                                PrintUsage(argv, optidx);
                                return 1;
                            }
                        }
                        // --solvemode=<value> : choose solving mode (0* - floating-point solve, 1 - auto, 2 - force
                        // iterative refinement)
                        else if (opt.StartsWith("solvemode=", StringComparison.Ordinal))
                        {
                            if (!soplex.SetIntParam(IntParam.SolveMode, At(opt, 10) - '0'))
                            {
                                PrintUsage(argv, optidx);
                                return 1;
                            }
                            // if the LP is parsed rationally and might be solved rationally, we choose automatic
                            // syncmode such that the rational LP is kept after reading
                            else if (soplex.GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeRational
                                     && soplex.GetIntParam(IntParam.SolveMode) != SoPlexConst.SolveModeReal)
                            {
                                soplex.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
                            }
                        }
                        // --extsol=<value> : external solution for soplex to use for validation
                        else if (opt.StartsWith("extsol=", StringComparison.Ordinal))
                        {
                            if (!validation.UpdateExternalSolution(opt[7..]))
                            {
                                PrintUsage(argv, optidx);
                                return 1;
                            }
                        }
                        // --arithmetic=<value> : base arithmetic type, directly handled in Main()
                        else if (opt.StartsWith("arithmetic=", StringComparison.Ordinal))
                        {
                            continue;
                        }
                        // --precision=<value> : arithmetic precision, directly handled in Main()
                        else if (opt.StartsWith("precision=", StringComparison.Ordinal))
                        {
                            continue;
                        }
                        // --<type>:<name>=<val> : change parameter value using syntax of settings file entries
                        else if (!soplex.ParseSettingsString(opt))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;
                    }

                    case 't':
                        // -t<s> : set time limit to <s> seconds
                        if (!soplex.SetRealParam(RealParam.TimeLimit, CParse.Atoi(option[2..])))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'i':
                        // -i<n> : set iteration limit to <n>
                        if (!soplex.SetIntParam(IntParam.IterLimit, CParse.Atoi(option[2..])))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'f':
                        // -f<eps> : set primal feasibility tolerance to <eps>
                        if (!soplex.SetRealParam(RealParam.FeasTol, CParse.Atof(option[2..])))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'o':
                        // -o<eps> : set dual feasibility (optimality) tolerance to <eps>
                        if (!soplex.SetRealParam(RealParam.OptTol, CParse.Atof(option[2..])))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'l':
                        // l<eps> : set validation tolerance to <eps>
                        if (!validation.UpdateValidationTolerance(option[2..]))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 's':
                        // -s<value> : choose simplifier/presolver (0 - off, 1 - internal, 2* - PaPILO)
                        if (!soplex.SetIntParam(IntParam.Simplifier, At(option, 2) - '0'))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'g':
                        // -g<value> : choose scaling (0 - off, 1 - uni-equilibrium, 2* - bi-equilibrium, 3 -
                        // geometric, 4 - iterated geometric, 5 - least squares, 6 - geometric-equilibrium)
                        if (!soplex.SetIntParam(IntParam.Scaler, At(option, 2) - '0'))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'p':
                        // -p<value> : choose pricing (0* - auto, 1 - dantzig, 2 - parmult, 3 - devex, 4 - quicksteep,
                        // 5 - steep)
                        if (!soplex.SetIntParam(IntParam.Pricer, At(option, 2) - '0'))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'r':
                        // -r<value> : choose ratio tester (0 - textbook, 1 - harris, 2* - fast, 3 - boundflipping)
                        if (!soplex.SetIntParam(IntParam.RatioTester, At(option, 2) - '0'))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'v':
                        // -v<level> : set verbosity to <level> (0 - error, 3 - normal, 5 - high)
                        if (!soplex.SetIntParam(IntParam.Verbosity, At(option, 2) - '0'))
                        {
                            PrintUsage(argv, optidx);
                            return 1;
                        }

                        break;

                    case 'x':
                        // -x : print primal solution
                        printPrimal = true;

                        if (option.StartsWith("-x=", StringComparison.Ordinal))
                            primalSolName ??= option[3..];

                        break;

                    case 'X':
                        // -X : print primal solution with rationals
                        printPrimalRational = true;

                        if (option.StartsWith("-X=", StringComparison.Ordinal))
                            primalSolNameRational ??= option[3..];

                        break;

                    case 'y':
                        // -y : print dual multipliers
                        printDual = true;

                        if (option.StartsWith("-y=", StringComparison.Ordinal))
                            dualSolName ??= option[3..];

                        break;

                    case 'Y':
                        // -Y : print dual multipliers with rationals
                        printDualRational = true;

                        if (option.StartsWith("-Y=", StringComparison.Ordinal))
                            dualSolNameRational ??= option[3..];

                        break;

                    case 'q':
                        // -q : display detailed statistics
                        displayStatistics = true;
                        break;

                    case 'c':
                        // -c : perform final check of optimal solution in original problem
                        checkSol = true;
                        break;

                    case 'h':
                        // -h : display all parameters (the C++ code passes no file name here)
                        if (!soplex.SaveSettingsFile(null!, false))
                            SPxOut.Error("Error printing parameters\n");

                        break;

                    default:
                        PrintUsage(argv, optidx);
                        return 1;
                }
            }

            Info1(soplex, _ => soplex.PrintUserSettings());

            // no LP file was given and no settings files are written
            if (lpfilename == null && savesetname == null && diffsetname == null)
            {
                PrintUsage(argv, 0);
                return 1;
            }

            // ensure that syncmode is not manual
            if (soplex.GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
            {
                SPxOut.Error("Error: manual synchronization is invalid on command line.  Change parameter int:syncmode.\n");
                return 1;
            }

            // save settings files
            if (savesetname != null)
            {
                Info1(soplex, os => os.Write("Saving parameters to settings file <").Write(savesetname).Write("> . . .\n"));

                if (!soplex.SaveSettingsFile(savesetname, false))
                    SPxOut.Error("Error writing parameters to file <" + savesetname + ">\n");
            }

            if (diffsetname != null)
            {
                Info1(soplex, os => os.Write("Saving modified parameters to settings file <").Write(diffsetname).Write("> . . .\n"));

                if (!soplex.SaveSettingsFile(diffsetname, true))
                    SPxOut.Error("Error writing modified parameters to file <" + diffsetname + ">\n");
            }

            // no LP file given: exit after saving settings
            if (lpfilename == null)
            {
                if (loadsetname != null || savesetname != null || diffsetname != null)
                    Info1(soplex, os => os.Write("\n"));

                return returnValue;
            }

            // measure time for reading LP file and basis file
            readingTime.Start();

            // if the LP is parsed rationally and might be solved rationally, we choose automatic syncmode such that
            // the rational LP is kept after reading
            if (soplex.GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeRational
                && soplex.GetIntParam(IntParam.SolveMode) != SoPlexConst.SolveModeReal)
            {
                soplex.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);
            }

            // read LP from input file
            Info1(soplex, os => os.Write("Reading ")
                .Write(soplex.GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeReal ? "(real)" : "(rational)")
                .Write(" LP file <").Write(lpfilename).Write("> . . .\n"));

            if (!soplex.ReadFile(lpfilename, rownames, colnames))
            {
                SPxOut.Error("Error while reading file <" + lpfilename + ">.\n");
                return 1;
            }

            // write LP if specified
            if (writefilename != null)
            {
                if (!soplex.WriteFile(writefilename, rownames, colnames))
                {
                    SPxOut.Error("Error while writing file <" + writefilename + ">.\n\n");
                    return 1;
                }
                else
                {
                    Info1(soplex, os => os.Write("Written LP to file <").Write(writefilename).Write(">.\n\n"));
                }
            }

            // write dual LP if specified
            if (writedualfilename != null)
            {
                if (!soplex.WriteDualFileReal(writedualfilename, rownames, colnames))
                {
                    SPxOut.Error("Error while writing dual file <" + writedualfilename + ">.\n\n");
                    return 1;
                }
                else
                {
                    Info1(soplex, os => os.Write("Written dual LP to file <").Write(writedualfilename).Write(">.\n\n"));
                }
            }

            // read basis file if specified
            if (readbasname != null)
            {
                Info1(soplex, os => os.Write("Reading basis file <").Write(readbasname).Write("> . . . "));

                if (!soplex.ReadBasisFile(readbasname, rownames, colnames))
                {
                    SPxOut.Error("Error while reading file <" + readbasname + ">.\n");
                    return 1;
                }
            }

            readingTime.Stop();

            Info1(soplex, os =>
            {
                int prec = os.Precision;
                os.Write("Reading took ").Fixed().SetPrecision(2).Write(readingTime.Time())
                  .Scientific().SetPrecision(prec).Write(" seconds.\n\n");
            });

            Info1(soplex, os => os.Write("LP has ").Write(soplex.NumRows).Write(" rows ").Write(soplex.NumCols)
                .Write(" columns and ").Write(soplex.NumNonzeros).Write(" nonzeros.\n\n"));

            // solve the LP
            soplex.Optimize();

            // print solution to stdout, check solution, and display statistics
            if (primalSolName == null && primalSolNameRational == null)
                PrintPrimalSolution(soplex, colnames, printPrimal, printPrimalRational);

            // print fp solution to file primalSolName
            if (primalSolName != null)
                WritePrimalSolution(soplex, primalSolName, colnames, true, false, false);

            bool append;

            // print rational solution to file primalSolNameRational
            if (primalSolNameRational != null)
            {
                append = primalSolName != null && primalSolName == primalSolNameRational;
                WritePrimalSolution(soplex, primalSolNameRational, colnames, false, true, append);
            }

            // print dual solution to stdout, check solution, and display statistics
            if (dualSolName == null && dualSolNameRational == null)
                PrintDualSolution(soplex, colnames, rownames, printDual, printDualRational);

            // print fp solution to file dualSolName
            if (dualSolName != null)
            {
                append = primalSolName != null && dualSolName == primalSolName;
                append = append || (primalSolNameRational != null && dualSolName == primalSolNameRational);
                WriteDualSolution(soplex, dualSolName, colnames, rownames, true, false, append);
            }

            // print rational solution to file dualSolNameRational
            if (dualSolNameRational != null)
            {
                append = primalSolName != null && dualSolNameRational == primalSolName;
                append = append || (primalSolNameRational != null && dualSolNameRational == primalSolNameRational);
                append = append || (dualSolName != null && dualSolNameRational == dualSolName);
                WriteDualSolution(soplex, dualSolNameRational, colnames, rownames, false, true, append);
            }

            if (checkSol)
                CheckSolution(soplex);

            if (displayStatistics)
            {
                Info1(soplex, os => os.Write("Statistics\n==========\n\n"));
                soplex.PrintStatistics(soplex.spxout.GetStream(SPxOut.Verbosity.Info1));
            }

            if (validation.Validate)
                validation.ValidateSolveReal(soplex);

            // write basis file if specified
            if (writebasname != null)
            {
                if (!soplex.HasBasis)
                {
                    if (soplex.spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                    {
                        soplex.spxout.Out.Write("No basis information available.  Could not write file <").Write(writebasname).Write(">\n\n");
                        soplex.spxout.End(old);
                    }
                }
                else if (!soplex.WriteBasisFile(writebasname, rownames, colnames))
                {
                    SPxOut.Error("Error while writing file <" + writebasname + ">.\n\n");
                    return 1;
                }
                else
                {
                    Info1(soplex, os => os.Write("Written basis information to file <").Write(writebasname).Write(">.\n\n"));
                }
            }
        }
        catch (SPxException x)
        {
            SPxOut.Error("Exception caught: " + x.Message + "\n");
            returnValue = 1;
        }

        return returnValue;
    }
}
