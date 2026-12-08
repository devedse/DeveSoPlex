// Port of soplex.hpp (SoPlex 9.0.0): settings files, LP/basis file IO, optimize and statistics output.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

public partial class SoPlexBase<R>
{
    // ------------------------------------------------------------------------------------------------------------
    // Settings files and strings
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>reads settings file; returns true on success</summary>
    public bool LoadSettingsFile(string filename)
    {
        // start timing
        _statistics.ReadingTime.Start();

        spxout.Info1("Loading settings file <" + filename + "> . . .\n");

        // open file
        using TextReader? file = SpxFileIO.OpenRead(filename);

        if (file == null)
        {
            spxout.Info1("Error opening settings file.\n");
            return false;
        }

        // read file
        int lineNumber = 0;
        bool readError = false;
        string? line;

        while (true)
        {
            lineNumber++;
            line = file.ReadLine();

            if (line == null)
                break;

            // std::istream::getline into a buffer of SPX_SET_MAX_LINE_LEN characters fails for longer lines
            if (line.Length > SetMaxLineLen - 1)
            {
                readError = true;
                break;
            }

            ParseSettingsLine(line, lineNumber);
        }

        if (readError)
        {
            spxout.Info1("Error reading settings file: line " + lineNumber + " in settings file exceeds "
                         + (SetMaxLineLen - 2) + " characters.\n");
        }

        // stop timing
        _statistics.ReadingTime.Stop();

        return !readError;
    }

    /// <summary>parses one setting string and returns true on success; note that the string is modified</summary>
    public bool ParseSettingsString(string str)
    {
        if (str == null)
            return false;

        // C++ copies the string into a buffer of SPX_SET_MAX_LINE_LEN - 1 characters including the terminator
        if (str.Length > SetMaxLineLen - 2)
            str = str[..(SetMaxLineLen - 2)];

        return ParseSettingsLine(str, -1);
    }

    /// <summary>parses one line in a settings file (<paramref name="lineNumber"/> &gt; 0) or a settings string
    /// (<paramref name="lineNumber"/> &lt; 0) and returns true on success</summary>
    private bool ParseSettingsLine(string text, int lineNumber)
    {
        bool isFile = lineNumber >= 0;
        string prefix = isFile ? "Error parsing settings file" : "Error parsing setting string";
        string inLine = isFile ? " in line " + lineNumber : "";

        // the C++ code tokenizes the line in place by writing terminators; reading beyond the end yields '\0'
        char[] line = new char[text.Length + 2];
        text.CopyTo(0, line, 0, text.Length);
        int p = 0;

        char At(int i) => i < line.Length ? line[i] : '\0';

        string Token(int start)
        {
            int e = start;

            while (e < line.Length && line[e] != '\0')
                e++;

            return new string(line, start, e - start);
        }

        // find the start of the parameter type
        while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
            p++;

        if (At(p) == '\0' || At(p) == '\n' || At(p) == '#')
            return true;

        int paramTypeStart = p;

        // find the end of the parameter type
        while (At(p) != ' ' && At(p) != '\t' && At(p) != '\r' && At(p) != '\n' && At(p) != '#' && At(p) != '\0' && At(p) != ':')
            p++;

        if (At(p) == ':')
        {
            line[p] = '\0';
            p++;
        }
        else
        {
            if (p < line.Length)
                line[p] = '\0';

            p++;

            // search for the ':' char in the line
            while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
                p++;

            if (At(p) != ':')
            {
                spxout.Info1(prefix + ": no ':' separating parameter type and name" + inLine + ".\n");
                return false;
            }

            p++;
        }

        // find the start of the parameter name
        while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
            p++;

        if (At(p) == '\0' || At(p) == '\n' || At(p) == '#')
        {
            spxout.Info1(prefix + ": no parameter name" + inLine + ".\n");
            return false;
        }

        int paramNameStart = p;

        // find the end of the parameter name
        while (At(p) != ' ' && At(p) != '\t' && At(p) != '\r' && At(p) != '\n' && At(p) != '#' && At(p) != '\0' && At(p) != '=')
            p++;

        if (At(p) == '=')
        {
            line[p] = '\0';
            p++;
        }
        else
        {
            if (p < line.Length)
                line[p] = '\0';

            p++;

            // search for the '=' char in the line
            while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
                p++;

            if (At(p) != '=')
            {
                spxout.Info1(prefix + ": no '=' after parameter name" + inLine + ".\n");
                return false;
            }

            p++;
        }

        // find the start of the parameter value string
        while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
            p++;

        if (At(p) == '\0' || At(p) == '\n' || At(p) == '#')
        {
            spxout.Info1(prefix + ": no parameter value" + inLine + ".\n");
            return false;
        }

        int paramValueStart = p;

        // find the end of the parameter value string
        while (At(p) != ' ' && At(p) != '\t' && At(p) != '\r' && At(p) != '\n' && At(p) != '#' && At(p) != '\0')
            p++;

        if (At(p) != '\0')
        {
            // check, if the rest of the line is clean
            line[p] = '\0';
            p++;

            while (At(p) == ' ' || At(p) == '\t' || At(p) == '\r')
                p++;

            if (At(p) != '\0' && At(p) != '\n' && At(p) != '#')
            {
                spxout.Info1(prefix + ": additional character '" + At(p) + "' after parameter value" + inLine + ".\n");
                return false;
            }
        }

        string paramType = Token(paramTypeStart);
        string paramName = Token(paramNameStart);
        string paramValue = Token(paramValueStart);

        // check whether we have a bool parameter
        if (paramType.StartsWith("bool", StringComparison.Ordinal))
        {
            for (int param = 0; ; param++)
            {
                if (param >= SoPlexSettings.BoolParamCount)
                {
                    spxout.Info1(prefix + ": unknown parameter name <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
                else if (paramName == SoPlexSettings.BoolParamInfo.Name[param])
                {
                    bool success;

                    if (StrNCaseEq(paramValue, "true", 4) || StrNCaseEq(paramValue, "t", 4)
                        || CParse.Strtol(paramValue, 0, 4, out _) == 1)
                        success = SetBoolParam((BoolParam)param, true);
                    else if (StrNCaseEq(paramValue, "false", 5) || StrNCaseEq(paramValue, "f", 5)
                             || CParse.Strtol(paramValue, 0, 5, out _) == 0)
                        success = SetBoolParam((BoolParam)param, false);
                    else
                        success = false;

                    if (success)
                        break;

                    spxout.Info1(prefix + ": invalid value <" + paramValue + "> for bool parameter <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
            }

            return true;
        }

        // check whether we have an integer parameter
        if (paramType.StartsWith("int", StringComparison.Ordinal))
        {
            for (int param = 0; ; param++)
            {
                if (param >= SoPlexSettings.IntParamCount)
                {
                    spxout.Info1(prefix + ": unknown parameter name <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
                else if (paramName == SoPlexSettings.IntParamInfo.Name[param])
                {
                    int value = CParse.Stoi(paramValue);

                    if (SetIntParam((IntParam)param, value, false))
                        break;

                    spxout.Info1(prefix + ": invalid value <" + paramValue + "> for int parameter <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
            }

            return true;
        }

        // check whether we have a real parameter
        if (paramType.StartsWith("real", StringComparison.Ordinal))
        {
            for (int param = 0; ; param++)
            {
                if (param >= SoPlexSettings.RealParamCount)
                {
                    spxout.Info1(prefix + ": unknown parameter name <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
                else if (paramName == SoPlexSettings.RealParamInfo.Name[param])
                {
                    double value = CParse.Stod(paramValue);

                    if (SetRealParam((RealParam)param, value))
                        break;

                    // sic: the settings file message says "R parameter"
                    spxout.Info1(prefix + ": invalid value <" + paramValue + "> for " + (isFile ? "R" : "real")
                                 + " parameter <" + paramName + ">" + inLine + ".\n");
                    return false;
                }
            }

            return true;
        }

        // check whether we have the random seed
        if (paramType.StartsWith("uint", StringComparison.Ordinal))
        {
            if (paramName.StartsWith("random_seed", StringComparison.Ordinal))
            {
                uint value;
                ulong parseval = CParse.Stoul(paramValue);

                if (parseval > uint.MaxValue)
                {
                    value = uint.MaxValue;
                    spxout.Warning("Converting number greater than UINT_MAX to uint.\n");
                }
                else
                    value = (uint)parseval;

                SetRandomSeed(value);
                return true;
            }

            spxout.Info1(prefix + " for uint parameter <random_seed>.\n");
            return false;
        }

        spxout.Info1(prefix + ": invalid parameter type <" + paramType + "> for parameter <" + paramName + ">" + inLine + ".\n");
        return false;
    }

    /// <summary>C strncasecmp(a, b, n) == 0</summary>
    private static bool StrNCaseEq(string a, string b, int n)
    {
        for (int i = 0; i < n; i++)
        {
            char ca = i < a.Length ? char.ToLowerInvariant(a[i]) : '\0';
            char cb = i < b.Length ? char.ToLowerInvariant(b[i]) : '\0';

            if (ca != cb)
                return false;

            if (ca == '\0')
                return true;
        }

        return true;
    }

    /// <summary>writes settings file; returns true on success</summary>
    public bool SaveSettingsFile(string filename, bool onlyChanged = false, int solvemode = SoPlexConst.SolveModeAuto)
    {
        StreamWriter writer;

        try
        {
            writer = new StreamWriter(filename);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
        {
            return false;
        }

        using (writer)
        {
            var file = new OStream(writer);
            file.Left();
            SPxOut.SetFixed(file);

            file.Write("# SoPlexBase version ").Write(Spx.Version / 100).Write(".").Write(Spx.Version / 10 % 10).Write(".")
                .Write(Spx.Version % 10).Write("\n");

            for (int i = 0; i < SoPlexSettings.BoolParamCount; i++)
            {
                if (onlyChanged && _currentSettings._boolParamValues[i] == SoPlexSettings.BoolParamInfo.DefaultValue[i])
                    continue;

                file.Write("\n");
                file.Write("# ").Write(SoPlexSettings.BoolParamInfo.Description[i]).Write("\n");
                file.Write("# range {true, false}, default ").Write(SoPlexSettings.BoolParamInfo.DefaultValue[i] ? "true\n" : "false\n");
                file.Write("bool:").Write(SoPlexSettings.BoolParamInfo.Name[i]).Write(" = ")
                    .Write(_currentSettings._boolParamValues[i] ? "true\n" : "false\n");
            }

            for (int i = 0; i < SoPlexSettings.IntParamCount; i++)
            {
                if (onlyChanged && _currentSettings._intParamValues[i] == SoPlexSettings.IntParamInfo.DefaultValue[i])
                    continue;

                file.Write("\n");
                file.Write("# ").Write(SoPlexSettings.IntParamInfo.Description[i]).Write("\n");
                file.Write("# range [").Write(SoPlexSettings.IntParamInfo.Lower[i]).Write(",").Write(SoPlexSettings.IntParamInfo.Upper[i])
                    .Write("], default ").Write(SoPlexSettings.IntParamInfo.DefaultValue[i]).Write("\n");
                file.Write("int:").Write(SoPlexSettings.IntParamInfo.Name[i]).Write(" = ").Write(_currentSettings._intParamValues[i]).Write("\n");
            }

            SPxOut.SetScientific(file);

            for (int i = 0; i < SoPlexSettings.RealParamCount; i++)
            {
                if (onlyChanged && _currentSettings._realParamValues[i] == SoPlexSettings.RealParamInfo.DefaultValue[i])
                    continue;

                file.Write("\n");
                file.Write("# ").Write(SoPlexSettings.RealParamInfo.Description[i]).Write("\n");
                file.Write("# range [").Write(SoPlexSettings.RealParamInfo.Lower[i]).Write(",").Write(SoPlexSettings.RealParamInfo.Upper[i])
                    .Write("], default ").Write(SoPlexSettings.RealParamInfo.DefaultValue[i]).Write("\n");
                file.Write("real:").Write(SoPlexSettings.RealParamInfo.Name[i]).Write(" = ").Write(_currentSettings._realParamValues[i]).Write("\n");
            }

            if (!onlyChanged || _solver.Random.Seed != SoPlexConst.DefaultRandomSeed)
            {
                file.Write("\n");
                file.Write("# initial random seed used for perturbation\n");
                file.Write("# range [0, ").Write(uint.MaxValue).Write("], default ").Write(SoPlexConst.DefaultRandomSeed).Write("\n");
                file.Write("uint:random_seed = ").Write(_solver.Random.Seed).Write("\n");
            }

            file.Flush();
        }

        return true;
    }

    // ------------------------------------------------------------------------------------------------------------
    // LP and basis files
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>reads LP file in LP or MPS format according to READMODE parameter; gets row names, column names, and
    /// integer variables if desired; returns true on success</summary>
    public bool ReadFile(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null)
    {
        if (GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeReal)
            return ReadFileReal(filename, rowNames, colNames, intVars);
        else
            return ReadFileRational(filename, rowNames, colNames, intVars);
    }

    /// <summary>writes real LP to file; LP or MPS format is chosen from the extension in filename; if rowNames and
    /// colNames are null, default names are used; if intVars is not null, the variables contained in it are marked as
    /// integer; returns true on success</summary>
    public bool WriteFile(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null,
        bool unscale = true, bool writeZeroObjective = false)
    {
        // @todo implement return value
        if (unscale && _realLP.IsScaled)
        {
            spxout.Info3("copy LP to write unscaled original problem\n");
            var origLP = new SPxLPBase<R>(_realLP);
            origLP.UnscaleLP();
            origLP.WriteFileLPBase(filename, rowNames, colNames, intVars, writeZeroObjective);
        }
        else
            _realLP.WriteFileLPBase(filename, rowNames, colNames, intVars, writeZeroObjective);

        return true;
    }

    /// <summary>writes real LP to file (alias of <see cref="WriteFile"/>)</summary>
    public bool WriteFileReal(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null,
        bool unscale = true, bool writeZeroObjective = false)
        => WriteFile(filename, rowNames, colNames, intVars, unscale, writeZeroObjective);

    /// <summary>writes rational LP to file; LP or MPS format is chosen from the extension in filename; returns true
    /// on success</summary>
    public bool WriteFileRational(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null,
        bool writeZeroObjective = false)
    {
        if (SyncOnlyReal)
            return false;

        Debug.Assert(_rationalLP != null);
        _rationalLP!.WriteFileLPBase(filename, rowNames, colNames, intVars, writeZeroObjective);

        // @todo implement return value
        return true;
    }

    /// <summary>writes the dual of the real LP to file; LP or MPS format is chosen from the extension in filename;
    /// returns true on success</summary>
    public bool WriteDualFileReal(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null,
        bool writeZeroObjective = false)
    {
        var dualLP = new SPxLPBase<R>();
        _realLP.BuildDualProblem(dualLP);
        dualLP.SetOutstream(spxout);

        // swap colnames and rownames
        dualLP.WriteFileLPBase(filename, colNames, rowNames, null, writeZeroObjective);
        return true;
    }

    /// <summary>reads basis information from filename and returns true on success; if rowNames and colNames are
    /// null, default names are assumed; returns true on success</summary>
    public bool ReadBasisFile(string filename, NameSet? rowNames = null, NameSet? colNames = null)
    {
        ClearBasis();

        // start timing
        _statistics.ReadingTime.Start();

        // read
        if (!_isRealLPLoaded)
        {
            Debug.Assert(!ReferenceEquals(_realLP, _solver));

            _solver.LoadLP(_realLP);
            _realLP = _solver;
            _isRealLPLoaded = true;
        }

        _hasBasis = _solver.ReadBasisFile(filename, rowNames, colNames);
        Debug.Assert(_hasBasis == (_solver.Basis.Status > SPxBasisStatus.NoProblem));

        // stop timing
        _statistics.ReadingTime.Stop();

        return _hasBasis;
    }

    /// <summary>writes basis information to filename; if rowNames and colNames are null, default names are used;
    /// returns true on success</summary>
    public bool WriteBasisFile(string filename, NameSet? rowNames = null, NameSet? colNames = null, bool cpxFormat = false)
    {
        if (_isRealLPLoaded)
            return _solver.WriteBasisFile(filename, rowNames, colNames, cpxFormat);

        StreamWriter writer;

        try
        {
            writer = new StreamWriter(filename);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
        {
            return false;
        }

        using (writer)
        {
            var file = new OStream(writer);
            file.Left();

            file.Write("NAME  ").Write(filename).Write("\n");

            // do not write basis if there is none
            if (!_hasBasis)
            {
                file.Write("ENDATA\n");
                file.Flush();
                return true;
            }

            // start writing
            int numRows = _basisStatusRows.Size;
            int numCols = _basisStatusCols.Size;
            int row = 0;

            for (int col = 0; col < numCols; col++)
            {
                Debug.Assert(_basisStatusCols[col] != VarStatus.Undefined);

                if (_basisStatusCols[col] == VarStatus.Basic)
                {
                    // find nonbasic row
                    for (; row < numRows; row++)
                    {
                        Debug.Assert(_basisStatusRows[row] != VarStatus.Undefined);

                        if (_basisStatusRows[row] != VarStatus.Basic)
                            break;
                    }

                    Debug.Assert(row != numRows);

                    if (_basisStatusRows[row] == VarStatus.OnUpper && (!cpxFormat || _rowTypes[row] == RangeType.Boxed))
                        file.Write(" XU ");
                    else
                        file.Write(" XL ");

                    file.SetW(8);

                    if (colNames != null && colNames.Has(col))
                        file.Write(colNames[col]);
                    else
                        file.Write("x").Write(col); // setw applies to "x" only (as in C++)

                    file.Write("       ");

                    if (rowNames != null && rowNames.Has(row))
                        file.Write(rowNames[row]);
                    else
                        file.Write("C").Write(row);

                    file.Write("\n");
                    row++;
                }
                else
                {
                    if (_basisStatusCols[col] == VarStatus.OnUpper)
                    {
                        file.Write(" UL ");

                        file.SetW(8);

                        if (colNames != null && colNames.Has(col))
                            file.Write(colNames[col]);
                        else
                            file.Write("x").Write(col); // setw applies to "x" only (as in C++)

                        file.Write("\n");
                    }
                }
            }

            file.Write("ENDATA\n");
            file.Flush();

#if DEBUG
            // check that the remaining rows are basic
            for (; row < numRows; row++)
                Debug.Assert(_basisStatusRows[row] == VarStatus.Basic);
#endif
        }

        return true;
    }

    /// <summary>writes internal LP, basis information, and parameter settings; if rowNames and colNames are null,
    /// default names are used</summary>
    public void WriteStateReal(string filename, NameSet? rowNames = null, NameSet? colNames = null, bool cpxFormat = false,
        bool writeZeroObjective = false)
    {
        // write parameter settings
        SaveSettingsFile(filename + ".set");

        // write problem in MPS/LP format
        WriteFileReal(filename + (cpxFormat ? ".lp" : ".mps"), rowNames, colNames, null, true, writeZeroObjective);

        // write basis
        WriteBasisFile(filename + ".bas", rowNames, colNames, cpxFormat);
    }

    /// <summary>writes internal LP, basis information, and parameter settings; if rowNames and colNames are null,
    /// default names are used</summary>
    public void WriteStateRational(string filename, NameSet? rowNames = null, NameSet? colNames = null, bool cpxFormat = false,
        bool writeZeroObjective = false)
    {
        // write parameter settings
        SaveSettingsFile(filename + ".set");

        // write problem in MPS/LP format
        WriteFileRational(filename + (cpxFormat ? ".lp" : ".mps"), rowNames, colNames, null, writeZeroObjective);

        // write basis
        WriteBasisFile(filename + ".bas", rowNames, colNames, cpxFormat);
    }

    // ------------------------------------------------------------------------------------------------------------
    // Optimization
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>optimize the given LP</summary>
    public SPxSolverStatus Optimize(Func<bool>? interrupt = null)
    {
        Debug.Assert(IsConsistent());

        // clear statistics
        _statistics.ClearSolvingData();

        // the solution is no longer valid
        InvalidateSolution();

        // decide whether to solve the rational LP with iterative refinement or call the standard floating-point solver
        if (GetIntParam(IntParam.SolveMode) == SoPlexConst.SolveModeReal
            || (GetIntParam(IntParam.SolveMode) == SoPlexConst.SolveModeAuto
                && GetRealParam(RealParam.FeasTol) >= 1e-9 && GetRealParam(RealParam.OptTol) >= 1e-9))
        {
            // the only tolerances used are the ones for the floating-point solver, so set them to the global tolerances
            _tolerances.FloatingPointFeastol = GetRealParam(RealParam.FeasTol);
            _tolerances.FloatingPointOpttol = GetRealParam(RealParam.OptTol);

            // ensure that tolerances are reasonable for the floating-point solver
            // todo: refactor to take into account epsilon value instead
            double lowerFeas = SoPlexSettings.RealParamInfo.Lower[(int)RealParam.FpFeasTol];

            if (_tolerances.FloatingPointFeastol < lowerFeas)
            {
                if (spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                {
                    spxout.Out.Write("Cannot call floating-point solver with feasibility tolerance below ").Write(lowerFeas)
                        .Write(" - relaxing tolerance\n");
                    spxout.End(old);
                }

                _tolerances.FloatingPointFeastol = lowerFeas;
            }

            double lowerOpt = SoPlexSettings.RealParamInfo.Lower[(int)RealParam.FpOptTol];

            if (_tolerances.FloatingPointOpttol < lowerOpt)
            {
                if (spxout.Begin(SPxOut.Verbosity.Warning, out var old))
                {
                    spxout.Out.Write("Cannot call floating-point solver with optimality tolerance below ").Write(lowerOpt)
                        .Write(" - relaxing tolerance\n");
                    spxout.End(old);
                }

                _tolerances.FloatingPointOpttol = lowerOpt;
            }

            _solver.SetSolvingForBoosted(false);

            // reset scaler configuration
            SetIntParam(IntParam.Scaler, GetIntParam(IntParam.Scaler));

            OptimizeReal(interrupt);
        }
        else if (SyncOnlyReal)
        {
            SyncLPRationalInternal();
            OptimizeRational(interrupt);
        }
        else if (GetIntParam(IntParam.SyncMode) == SoPlexConst.SyncModeManual)
        {
            Debug.Assert(AreLPsInSync(true, false, false));
            OptimizeRational(interrupt);
            Debug.Assert(AreLPsInSync(true, false, false));
        }
        else
        {
            Debug.Assert(AreLPsInSync(true, false, false));
            OptimizeRational(interrupt);
        }

        if (spxout.Begin(SPxOut.Verbosity.Info1, out var oldVerb))
        {
            spxout.Out.Write("\n");
            PrintShortStatistics(spxout.GetStream(SPxOut.Verbosity.Info1));
            spxout.Out.Write("\n");
            spxout.End(oldVerb);
        }

        return Status;
    }

    // ------------------------------------------------------------------------------------------------------------
    // Statistics output
    // ------------------------------------------------------------------------------------------------------------

    /// <summary>prints complete statistics</summary>
    public void PrintStatistics(OStream os)
    {
        SPxOut.SetFixed(os, 2);

        PrintStatus(os, _status);

        os.Write("Original problem    : \n");

        if (GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeReal)
            _realLP.PrintProblemStatistics(os);
        else
            _rationalLP!.PrintProblemStatistics(os);

        os.Write("Objective sense     : ").Write(GetIntParam(IntParam.ObjSense) == SoPlexConst.ObjSenseMinimize ? "minimize\n" : "maximize\n");
        PrintSolutionStatistics(os);
        PrintSolvingStatistics(os);
    }

    /// <summary>prints short statistics</summary>
    public void PrintShortStatistics(OStream os)
    {
        PrintStatus(os, _status);
        SPxOut.SetFixed(os, 2);
        os.Write("Solving time (sec)  : ").Write(_statistics.SolvingTime.Time()).Write("\n")
          .Write("Iterations          : ").Write(_statistics.Iterations).Write("\n");
        SPxOut.SetScientific(os, 15);
        os.Write("Objective value     : ");
        os.ShowPos = true;
        os.Write(ObjValueReal()).Write("\n");
    }

    /// <summary>prints solution statistics</summary>
    public void PrintSolutionStatistics(OStream os)
    {
        SPxOut.SetScientific(os, 15);

        if (_lastSolveMode == SoPlexConst.SolveModeReal)
        {
            os.Write("Solution (real)     : \n")
              .Write("  Objective value   : ");
            os.ShowPos = true;
            os.Write(ObjValueReal()).Write("\n");
        }
        else if (_lastSolveMode == SoPlexConst.SolveModeRational)
        {
            os.Write("Solution (rational) : \n")
              .Write("  Objective value   : ").Write(ObjValueRational()).Write("\n");
            os.Write("Size (base 2/10)    : \n")
              .Write("  Total primal      : ").Write(TotalSizePrimalRational()).Write(" / ").Write(TotalSizePrimalRational(10)).Write("\n")
              .Write("  Total dual        : ").Write(TotalSizeDualRational()).Write(" / ").Write(TotalSizeDualRational(10)).Write("\n")
              .Write("  DLCM primal       : ").Write(DlcmSizePrimalRational()).Write(" / ").Write(DlcmSizePrimalRational(10)).Write("\n")
              .Write("  DLCM dual         : ").Write(DlcmSizeDualRational()).Write(" / ").Write(DlcmSizeDualRational(10)).Write("\n")
              .Write("  DMAX primal       : ").Write(DmaxSizePrimalRational()).Write(" / ").Write(DmaxSizePrimalRational(10)).Write("\n")
              .Write("  DMAX dual         : ").Write(DmaxSizeDualRational()).Write(" / ").Write(DmaxSizeDualRational(10)).Write("\n");
        }
        else
        {
            os.Write("Solution            : \n")
              .Write("  Objective value   : -\n");
        }

        if (GetIntParam(IntParam.CheckMode) == SoPlexConst.CheckModeRational
            || (GetIntParam(IntParam.CheckMode) == SoPlexConst.CheckModeAuto && GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeRational))
        {
            os.Write("Violation (rational): \n");

            if (GetBoundViolationRational(out Rational maxviol, out Rational sumviol))
                os.Write("  Max/sum bound     : ").Write(maxviol.Str()).Write(" / ").Write(sumviol.Str()).Write("\n");
            else
                os.Write("  Max/sum bound     : - / -\n");

            if (GetRowViolationRational(out maxviol, out sumviol))
                os.Write("  Max/sum row       : ").Write(maxviol.Str()).Write(" / ").Write(sumviol.Str()).Write("\n");
            else
                os.Write("  Max/sum row       : - / -\n");

            if (GetRedCostViolationRational(out maxviol, out sumviol))
                os.Write("  Max/sum redcost   : ").Write(maxviol.Str()).Write(" / ").Write(sumviol.Str()).Write("\n");
            else
                os.Write("  Max/sum redcost   : - / -\n");

            if (GetDualViolationRational(out maxviol, out sumviol))
                os.Write("  Max/sum dual      : ").Write(maxviol.Str()).Write(" / ").Write(sumviol.Str()).Write("\n");
            else
                os.Write("  Max/sum dual      : - / -\n");
        }
        else
        {
            os.Write("Violations (real)   : \n");

            if (GetBoundViolation(out R maxviol, out R sumviol))
                os.Write("  Max/sum bound     : ").Write(maxviol).Write(" / ").Write(sumviol).Write("\n");
            else
                os.Write("  Max/sum bound     : - / -\n");

            if (GetRowViolation(out maxviol, out sumviol))
                os.Write("  Max/sum row       : ").Write(maxviol).Write(" / ").Write(sumviol).Write("\n");
            else
                os.Write("  Max/sum row       : - / -\n");

            if (GetRedCostViolation(out maxviol, out sumviol))
                os.Write("  Max/sum redcost   : ").Write(maxviol).Write(" / ").Write(sumviol).Write("\n");
            else
                os.Write("  Max/sum redcost   : - / -\n");

            if (GetDualViolation(out maxviol, out sumviol))
                os.Write("  Max/sum dual      : ").Write(maxviol).Write(" / ").Write(sumviol).Write("\n");
            else
                os.Write("  Max/sum dual      : - / -\n");
        }
    }

    /// <summary>prints statistics on solving process</summary>
    public void PrintSolvingStatistics(OStream os) => _statistics.Print(os);

    /// <summary>set statistic timers to a certain type, used to turn off statistic time measurement</summary>
    public void SetTimings(Timer.TimerType ttype)
    {
        _slufactor.ChangeTimer(ttype);
        _statistics.ReadingTime = TimerFactory.SwitchTimer(_statistics.ReadingTime, ttype);
        _statistics.SimplexTime = TimerFactory.SwitchTimer(_statistics.SimplexTime, ttype);
        _statistics.SyncTime = TimerFactory.SwitchTimer(_statistics.SyncTime, ttype);
        _statistics.SolvingTime = TimerFactory.SwitchTimer(_statistics.SolvingTime, ttype);
        _statistics.PreprocessingTime = TimerFactory.SwitchTimer(_statistics.PreprocessingTime, ttype);
        _statistics.RationalTime = TimerFactory.SwitchTimer(_statistics.RationalTime, ttype);
        _statistics.TransformTime = TimerFactory.SwitchTimer(_statistics.TransformTime, ttype);
        _statistics.ReconstructionTime = TimerFactory.SwitchTimer(_statistics.ReconstructionTime, ttype);
        _statistics.BoostingStepTime = TimerFactory.SwitchTimer(_statistics.BoostingStepTime, ttype);
    }
}
