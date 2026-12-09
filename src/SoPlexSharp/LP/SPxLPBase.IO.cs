// Port of the file I/O parts of spxlpbase_real.hpp and spxlpbase_rational.hpp (SoPlex 9.0.0):
// MPS and LP format readers/writers and buildDualProblem.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace SoPlexSharp;

public partial class SPxLPBase<R>
{
    private static bool IsRational => typeof(R) == typeof(Rational);

    // =============================================================================================
    // Generic reading
    // =============================================================================================

    /// <summary>Reads LP in LP or MPS format from input stream (format is guessed from the first character).</summary>
    public virtual bool Read(TextReader input, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null)
    {
        int c = input.Peek();
        bool ok = (c == '*' || c == 'N')
            ? ReadMPS(input, rowNames, colNames, intVars)
            : ReadLPF(input, rowNames, colNames, intVars);
        return ok;
    }

    /// <summary>Reads a file in LP or MPS format (gzip compressed files are supported).</summary>
    public virtual bool ReadFile(string filename, NameSet? rowNames = null, NameSet? colNames = null, DIdxSet? intVars = null)
    {
        using TextReader? file = SpxFileIO.OpenRead(filename);
        if (file == null)
            return false;
        return Read(file, rowNames, colNames, intVars);
    }

    /// <summary>Write loaded LP to <paramref name="filename"/> (MPS format if the name ends with ".mps").</summary>
    public virtual void WriteFileLPBase(string filename, NameSet? rowNames = null, NameSet? colNames = null,
        DIdxSet? pIntvars = null, bool writeZeroObjective = false)
    {
        using StreamWriter? tmp = SpxFileIO.OpenWrite(filename);
        if (tmp == null)
            return;
        var os = new OStream(tmp);

        if (filename.Length > 4 && filename.EndsWith(".mps", StringComparison.Ordinal))
            WriteMPS(os, rowNames, colNames, pIntvars, writeZeroObjective);
        else
            WriteLPF(os, rowNames, colNames, pIntvars, writeZeroObjective);

        tmp.Flush();
    }

    /// <summary>Parses a value of an MPS file (atof for floating point, exact for Rational).</summary>
    private R MpsValue(string s, R current, string warnCode)
    {
        if (IsRational)
        {
            try
            {
                return (R)(object)Rational.FromString(s);
            }
            catch (Exception e) when (e is FormatException or OverflowException or ArgumentException or DivideByZeroException)
            {
                spxout?.Msg(SPxOut.Verbosity.Warning, warnCode + " Warning: malformed rational value in MPS file\n");
                OStream.Cerr.Write(e.Message).Write('\n');
                return current;
            }
        }
        return R.CreateTruncating(CParse.Atof(s));
    }

    // =============================================================================================
    // MPS reader
    // =============================================================================================

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void MPSReadName(MPSInput mps)
    {
        do
        {
            // This has to be the Line with the NAME section.
            if (!mps.ReadLine() || mps.Field0 == null || mps.Field0 != "NAME")
                break;

            // Sometimes the name is omitted.
            mps.SetProbName(mps.Field1 ?? "_MPS_");

            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("IMPSRD01 Problem name   : ").Write(mps.ProbName).Endl();
                spxout.End(old);
            }

            // This hat to be a new section
            if (!mps.ReadLine() || mps.Field0 == null)
                break;

            if (mps.Field0 == "ROWS")
                mps.SetSection(MPSInput.Section.Rows);
            else if (mps.Field0.StartsWith("OBJSEN", StringComparison.Ordinal))
                mps.SetSection(MPSInput.Section.Objsen);
            else if (mps.Field0 == "OBJNAME")
                mps.SetSection(MPSInput.Section.Objname);
            else
                break;

            return;
        }
        while (false);

        mps.SyntaxError();
    }

    private static void MPSReadObjsen(MPSInput mps)
    {
        do
        {
            // This has to be the Line with MIN or MAX.
            if (!mps.ReadLine() || mps.Field1 == null)
                break;

            if (mps.Field1 == "MIN")
                mps.SetObjSense(MPSInput.Sense.Minimize);
            else if (mps.Field1 == "MAX")
                mps.SetObjSense(MPSInput.Sense.Maximize);
            else
                break;

            // Look for ROWS or OBJNAME Section
            if (!mps.ReadLine() || mps.Field0 == null)
                break;

            if (mps.Field0 == "ROWS")
                mps.SetSection(MPSInput.Section.Rows);
            else if (mps.Field0 == "OBJNAME")
                mps.SetSection(MPSInput.Section.Objname);
            else
                break;

            return;
        }
        while (false);

        mps.SyntaxError();
    }

    private static void MPSReadObjname(MPSInput mps)
    {
        do
        {
            // This has to be the Line with the name.
            if (!mps.ReadLine() || mps.Field1 == null)
                break;

            mps.SetObjName(mps.Field1);

            // Look for ROWS Section
            if (!mps.ReadLine() || mps.Field0 == null)
                break;

            if (mps.Field0 != "ROWS")
                break;

            mps.SetSection(MPSInput.Section.Rows);
            return;
        }
        while (false);

        mps.SyntaxError();
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void MPSReadRows(MPSInput mps, LPRowSetBase<R> rset, NameSet rnames)
    {
        var row = new LPRowBase<R>();

        while (mps.ReadLine())
        {
            if (mps.Field0 != null)
            {
                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                {
                    spxout.Out.Write("IMPSRD02 Objective name : ").Write(mps.ObjName).Endl();
                    spxout.End(old);
                }

                if (mps.Field0 != "COLUMNS")
                    break;

                mps.SetSection(MPSInput.Section.Columns);
                return;
            }

            // (the Rational version lacks this check; it is harmless to keep it)
            if (mps.Field1 == null || mps.Field2 == null)
                break;

            if (mps.Field1[0] == 'N')
            {
                if (mps.ObjName.Length == 0)
                    mps.SetObjName(mps.Field2);
            }
            else
            {
                if (rnames.Has(mps.Field2))
                    break;

                rnames.Add(mps.Field2);

                switch (mps.Field1[0])
                {
                    case 'G':
                        row.Lhs = R.Zero;
                        row.Rhs = Num<R>.Infinity;
                        break;
                    case 'E':
                        row.Lhs = R.Zero;
                        row.Rhs = R.Zero;
                        break;
                    case 'L':
                        row.Lhs = Num<R>.MinusInfinity;
                        row.Rhs = R.Zero;
                        break;
                    default:
                        mps.SyntaxError();
                        return;
                }

                rset.Add(row);
            }

            Debug.Assert(mps.Field1[0] == 'N' || rnames.Number(mps.Field2) == rset.Num - 1);
        }

        mps.SyntaxError();
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void MPSReadCols(MPSInput mps, LPRowSetBase<R> rset, NameSet rnames, LPColSetBase<R> cset,
        NameSet cnames, DIdxSet? intvars)
    {
        R val = R.Zero;
        int idx;
        string colname = "";
        var col = new LPColBase<R>(rset.Num);
        var vec = new DSVectorBase<R>();

        col.Obj = R.Zero;
        vec.Clear();

        while (mps.ReadLine())
        {
            if (mps.Field0 != null)
            {
                if (mps.Field0 != "RHS")
                    break;

                if (colname.Length != 0)
                {
                    col.SetColVector(vec);
                    cset.Add(col);
                }

                mps.SetSection(MPSInput.Section.Rhs);
                return;
            }

            if (mps.Field1 == null)
                break;

            // new column?
            if (colname != mps.Field1)
            {
                // first column?
                if (colname.Length != 0)
                {
                    col.SetColVector(vec);
                    cset.Add(col);
                }

                // save copy of string (make sure string ends with \0)
                colname = mps.Field1.Length > MPSInput.MaxLineLen - 2 ? mps.Field1[..(MPSInput.MaxLineLen - 2)] : mps.Field1;

                int ncnames = cnames.Size;
                cnames.Add(colname);

                // check whether the new name got added
                if (cnames.Size <= ncnames)
                {
                    OStream.Cerr.Write("ERROR in COLUMNS: duplicate column name or not column-wise ordering").Endl();
                    break;
                }

                vec.Clear();
                col.Obj = R.Zero;
                col.Lower = R.Zero;
                col.Upper = Num<R>.Infinity;

                if (mps.IsInteger)
                {
                    Debug.Assert(cnames.Number(colname) == cset.Num);

                    if (intvars != null)
                        intvars.AddIdx(cnames.Number(colname));

                    // for Integer variable the default bounds are 0/1
                    col.Upper = R.One;
                }
            }

            if (mps.Field2 == null || mps.Field3 == null)
            {
                if (mps.Field2 == null && mps.Field3 == null)
                    continue;
                break;
            }

            val = MpsValue(mps.Field3, val, "WMPSRD01");

            if (mps.Field2 == mps.ObjName)
                col.Obj = val;
            else
            {
                if ((idx = rnames.Number(mps.Field2)) < 0)
                    mps.EntryIgnored("Column", mps.Field1, "row", mps.Field2);
                else if (val != R.Zero)
                    vec.Add(idx, val);
            }

            if (mps.Field5 != null)
            {
                Debug.Assert(mps.Field4 != null);

                val = MpsValue(mps.Field5, val, "WMPSRD02");

                if (mps.Field4 == mps.ObjName)
                    col.Obj = val;
                else
                {
                    if ((idx = rnames.Number(mps.Field4!)) < 0)
                        mps.EntryIgnored("Column", mps.Field1, "row", mps.Field4!);
                    else if (val != R.Zero)
                        vec.Add(idx, val);
                }
            }
        }

        mps.SyntaxError();
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void MPSReadRhs(MPSInput mps, LPRowSetBase<R> rset, NameSet rnames, ref R objoffset)
    {
        string rhsname = "";
        string addname = "";
        int idx;
        R val = R.Zero;

        while (mps.ReadLine())
        {
            if (mps.Field0 != null)
            {
                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                {
                    spxout.Out.Write("IMPSRD03 RHS name       : ").Write(rhsname).Endl();
                    spxout.End(old);
                }

                if (mps.Field0 == "RANGES")
                    mps.SetSection(MPSInput.Section.Ranges);
                else if (mps.Field0 == "BOUNDS")
                    mps.SetSection(MPSInput.Section.Bounds);
                else if (mps.Field0 == "ENDATA")
                    mps.SetSection(MPSInput.Section.Endata);
                else
                    break;

                return;
            }

            if ((mps.Field2 != null && mps.Field3 == null) || (mps.Field4 != null && mps.Field5 == null))
                mps.InsertName("_RHS_");

            if (mps.Field1 == null || mps.Field2 == null || mps.Field3 == null)
                break;

            if (rhsname.Length == 0)
                rhsname = mps.Field1;

            if (rhsname != mps.Field1)
            {
                if (addname != mps.Field1)
                {
                    addname = mps.Field1;
                    if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info3, out var old))
                    {
                        spxout.Out.Write("IMPSRD07 RHS ignored    : ").Write(addname).Endl();
                        spxout.End(old);
                    }
                }
            }
            else
            {
                if (mps.Field2 == mps.ObjName)
                    objoffset = -MpsValue(mps.Field3, -objoffset, "WMPSRD03");
                else if ((idx = rnames.Number(mps.Field2)) < 0)
                    mps.EntryIgnored("RHS", mps.Field1, "row", mps.Field2);
                else
                {
                    val = MpsValue(mps.Field3, val, "WMPSRD03");

                    // LE or EQ
                    if (rset.Rhs[idx] < Num<R>.Infinity)
                        rset.Rhs[idx] = val;

                    // GE or EQ
                    if (rset.Lhs[idx] > Num<R>.MinusInfinity)
                        rset.Lhs[idx] = val;
                }

                if (mps.Field5 != null)
                {
                    if (mps.Field4 == mps.ObjName)
                        objoffset = -MpsValue(mps.Field5, -objoffset, "WMPSRD03");
                    else if ((idx = rnames.Number(mps.Field4!)) < 0)
                        mps.EntryIgnored("RHS", mps.Field1, "row", mps.Field4!);
                    else
                    {
                        val = MpsValue(mps.Field5, val, "WMPSRD04");

                        // LE or EQ
                        if (rset.Rhs[idx] < Num<R>.Infinity)
                            rset.Rhs[idx] = val;

                        // GE or EQ
                        if (rset.Lhs[idx] > Num<R>.MinusInfinity)
                            rset.Lhs[idx] = val;
                    }
                }
            }
        }

        mps.SyntaxError();
    }

    private void ApplyRange(LPRowSetBase<R> rset, int idx, R val)
    {
        // EQ
        if (rset.Lhs[idx] > Num<R>.MinusInfinity && rset.Rhs[idx] < Num<R>.Infinity)
        {
            Debug.Assert(rset.Lhs[idx] == rset.Rhs[idx]);

            if (val >= R.Zero)
                rset.Rhs[idx] += val;
            else
                rset.Lhs[idx] += val;
        }
        else
        {
            // GE
            if (rset.Lhs[idx] > Num<R>.MinusInfinity)
                rset.Rhs[idx] = rset.Lhs[idx] + R.Abs(val);
            // LE
            else
                rset.Lhs[idx] = rset.Rhs[idx] - R.Abs(val);
        }
    }

    private void MPSReadRanges(MPSInput mps, LPRowSetBase<R> rset, NameSet rnames)
    {
        string rngname = "";
        int idx;
        R val = R.Zero;

        while (mps.ReadLine())
        {
            if (mps.Field0 != null)
            {
                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                {
                    spxout.Out.Write("IMPSRD04 Range name     : ").Write(rngname).Endl();
                    spxout.End(old);
                }

                if (mps.Field0 == "BOUNDS")
                    mps.SetSection(MPSInput.Section.Bounds);
                else if (mps.Field0 == "ENDATA")
                    mps.SetSection(MPSInput.Section.Endata);
                else
                    break;

                return;
            }

            if ((mps.Field2 != null && mps.Field3 == null) || (mps.Field4 != null && mps.Field5 == null))
                mps.InsertName("_RNG_");

            if (mps.Field1 == null || mps.Field2 == null || mps.Field3 == null)
                break;

            if (rngname.Length == 0)
                rngname = mps.Field1;

            // The rules are:
            // Row Sign   LHS             RHS
            // ----------------------------------------
            //  G   +/-   rhs             rhs + |range|
            //  L   +/-   rhs - |range|   rhs
            //  E   +     rhs             rhs + range
            //  E   -     rhs + range     rhs
            if (rngname == mps.Field1)
            {
                if ((idx = rnames.Number(mps.Field2)) < 0)
                    mps.EntryIgnored("Range", mps.Field1, "row", mps.Field2);
                else
                {
                    val = MpsValue(mps.Field3, val, "WMPSRD05");
                    ApplyRange(rset, idx, val);
                }

                if (mps.Field5 != null)
                {
                    if ((idx = rnames.Number(mps.Field4!)) < 0)
                        mps.EntryIgnored("Range", mps.Field1, "row", mps.Field4!);
                    else
                    {
                        val = MpsValue(mps.Field5, val, "WMPSRD06");
                        ApplyRange(rset, idx, val);
                    }
                }
            }
        }

        mps.SyntaxError();
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void MPSReadBounds(MPSInput mps, LPColSetBase<R> cset, NameSet cnames, DIdxSet? intvars)
    {
        var oldbinvars = new DIdxSet();
        string bndname = "";
        int idx;
        R val = R.Zero;

        while (mps.ReadLine())
        {
            if (mps.Field0 != null)
            {
                if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
                {
                    spxout.Out.Write("IMPSRD05 Bound name     : ").Write(bndname).Endl();
                    spxout.End(old);
                }

                if (mps.Field0 != "ENDATA")
                    break;

                mps.SetSection(MPSInput.Section.Endata);
                return;
            }

            // Is the value field used ?
            string f1 = mps.Field1 ?? "";
            if (f1 == "LO" || f1 == "UP" || f1 == "FX" || f1 == "LI" || f1 == "UI")
            {
                if (mps.Field3 != null && mps.Field4 == null)
                    mps.InsertName("_BND_", true);
            }
            else
            {
                if (mps.Field2 != null && mps.Field3 == null)
                    mps.InsertName("_BND_", true);
            }

            if (mps.Field1 == null || mps.Field2 == null || mps.Field3 == null)
                break;

            if (bndname.Length == 0)
                bndname = mps.Field2;

            // Only read the first Bound in section
            if (bndname == mps.Field2)
            {
                if ((idx = cnames.Number(mps.Field3)) < 0)
                    mps.EntryIgnored("column", mps.Field3, "bound", bndname);
                else
                {
                    if (mps.Field4 == null)
                        val = R.Zero;
                    else if (mps.Field4 == "-Inf" || mps.Field4 == "-inf")
                        val = Num<R>.MinusInfinity;
                    else if (mps.Field4 == "Inf" || mps.Field4 == "inf" || mps.Field4 == "+Inf" || mps.Field4 == "+inf")
                        val = Num<R>.Infinity;
                    else
                        val = MpsValue(mps.Field4, val, "WMPSRD07");

                    // ILOG extension (Integer Bound)
                    if (mps.Field1.Length > 1 && mps.Field1[1] == 'I')
                    {
                        if (intvars != null)
                            intvars.AddIdx(idx);

                        // if the variable has appeared in the MARKER section of the COLUMNS section then its default
                        // bounds were set to 0,1; the first time it is processed we want to set the bounds to 0,inf
                        if (oldbinvars.Pos(idx) < 0)
                        {
                            cset.Upper[idx] = Num<R>.Infinity;
                            oldbinvars.AddIdx(idx);
                        }
                    }

                    switch (mps.Field1[0])
                    {
                        case 'L':
                            cset.Lower[idx] = val;
                            break;
                        case 'U':
                            cset.Upper[idx] = val;
                            break;
                        case 'F':
                            if (mps.Field1.Length > 1 && mps.Field1[1] == 'X')
                            {
                                cset.Lower[idx] = val;
                                cset.Upper[idx] = val;
                            }
                            else
                            {
                                cset.Lower[idx] = Num<R>.MinusInfinity;
                                cset.Upper[idx] = Num<R>.Infinity;
                            }
                            break;
                        case 'M':
                            cset.Lower[idx] = Num<R>.MinusInfinity;
                            break;
                        case 'P':
                            cset.Upper[idx] = Num<R>.Infinity;
                            break;
                        // Ilog extension (Binary)
                        case 'B':
                            cset.Lower[idx] = R.Zero;
                            cset.Upper[idx] = R.One;
                            if (intvars != null)
                                intvars.AddIdx(idx);
                            break;
                        default:
                            mps.SyntaxError();
                            return;
                    }
                }
            }
        }

        mps.SyntaxError();
    }

    /// <summary>Reads LP in MPS format from input stream.</summary>
    public virtual bool ReadMPS(TextReader input, NameSet? pRnames = null, NameSet? pCnames = null, DIdxSet? pIntvars = null)
    {
        R objoffset = R.Zero;
        LPRowSetBase<R> rset = _rows;
        LPColSetBase<R> cset = _cols;

        NameSet cnames = pCnames ?? new NameSet();
        cnames.Clear();
        NameSet rnames = pRnames ?? new NameSet();
        rnames.Clear();

        ClearLP();

        if (IsRational)
        {
            cset.MemRemax(5000);
            cset.ReMax(1000);
        }
        else
        {
            cset.MemRemax(100000);
            cset.ReMax(10000);
        }

        var mps = new MPSInput(input);

        MPSReadName(mps);

        if (mps.CurrentSection == MPSInput.Section.Objsen)
            MPSReadObjsen(mps);

        if (mps.CurrentSection == MPSInput.Section.Objname)
            MPSReadObjname(mps);

        if (mps.CurrentSection == MPSInput.Section.Rows)
            MPSReadRows(mps, rset, rnames);

        AddedRows(rset.Num);

        if (mps.CurrentSection == MPSInput.Section.Columns)
            MPSReadCols(mps, rset, rnames, cset, cnames, pIntvars);

        if (mps.CurrentSection == MPSInput.Section.Rhs)
            MPSReadRhs(mps, rset, rnames, ref objoffset);

        if (mps.CurrentSection == MPSInput.Section.Ranges)
            MPSReadRanges(mps, rset, rnames);

        if (mps.CurrentSection == MPSInput.Section.Bounds)
            MPSReadBounds(mps, cset, cnames, pIntvars);

        if (mps.CurrentSection != MPSInput.Section.Endata)
            mps.SyntaxError();

        if (mps.HasError)
            Clear();
        else
        {
            ChangeObjOffset(objoffset);
            ChangeSense(mps.ObjSense == MPSInput.Sense.Minimize ? SPxSense.Minimize : SPxSense.Maximize);

            spxout?.Msg(SPxOut.Verbosity.Info2, "IMPSRD06 Objective sense: " + (mps.ObjSense == MPSInput.Sense.Minimize ? "Minimize\n" : "Maximize\n"));

            Added2Set(_rows, _cols, cset.Num);
            AddedCols(cset.Num);
            Debug.Assert(IsConsistent());
        }

        return !mps.HasError;
    }

    // =============================================================================================
    // LP format reader
    // =============================================================================================

    private static bool LPFisSpace(int c) => c == ' ' || c == '\t' || c == '\n' || c == '\r';

    private static bool LPFisValue(char[] s, int p)
    {
        char c = s[p];
        return (c >= '0' && c <= '9') || c == '+' || c == '-' || c == '.';
    }

    private static bool LPFisSense(char[] s, int p) => s[p] == '<' || s[p] == '>' || s[p] == '=';

    private const string ColNameChars = "!\"#$%&()/,;?@_'`{}|~";

    private static bool LPFisColName(char[] s, int p)
    {
        char c = s[p];
        if (c == '\0')
            return false;
        return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || ColNameChars.IndexOf(c) >= 0;
    }

    private static bool LPFisInfinity(char[] s, int p)
        => (s[p] == '-' || s[p] == '+')
           && s[p + 1] != '\0' && char.ToLowerInvariant(s[p + 1]) == 'i'
           && s[p + 2] != '\0' && char.ToLowerInvariant(s[p + 2]) == 'n'
           && char.ToLowerInvariant(s[p + 3]) == 'f';

    private static bool LPFisFree(char[] s, int p)
        => char.ToLowerInvariant(s[p]) == 'f'
           && s[p + 1] != '\0' && char.ToLowerInvariant(s[p + 1]) == 'r'
           && s[p + 2] != '\0' && char.ToLowerInvariant(s[p + 2]) == 'e'
           && char.ToLowerInvariant(s[p + 3]) == 'e';

    /// <summary>Read the next number and advance pos.</summary>
    private R LPFreadValue(char[] a, ref int pos, int lineno)
    {
        Debug.Assert(LPFisValue(a, pos));

        int s = pos;
        R value = R.One;
        bool hasDigits = false;
        bool hasEmptyexponent = false;
        bool hasDot = false;
        bool hasExponent = false;
        bool hasEmptydivisor = false;

        // 1. sign
        if (a[s] == '+' || a[s] == '-')
            s++;

        // 2. Digits before the decimal dot
        while (a[s] >= '0' && a[s] <= '9')
        {
            hasDigits = true;
            s++;
        }

        // 3. Decimal dot
        if (a[s] == '.')
        {
            hasDot = true;
            s++;

            // 4. If there was no digit before the dot, we need one after the dot
            while (a[s] >= '0' && a[s] <= '9')
            {
                hasDigits = true;
                s++;
            }
        }

        // 5. Exponent
        if (char.ToLowerInvariant(a[s]) == 'e')
        {
            hasExponent = true;
            hasEmptyexponent = true;
            s++;

            if (a[s] == '+' || a[s] == '-')
                s++;

            while (a[s] >= '0' && a[s] <= '9')
            {
                hasEmptyexponent = false;
                s++;
            }
        }

        if (IsRational && a[s] == '/')
        {
            s++;
            hasEmptydivisor = true;

            while (a[s] >= '0' && a[s] <= '9')
            {
                hasEmptydivisor = false;
                s++;
            }

            if (hasDot || hasExponent || hasEmptydivisor || a[s] == '.' || a[s] == '+' || a[s] == '-' || char.ToLowerInvariant(a[s]) == 'e')
                spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD03 Warning: In line " + lineno + ": malformed rational value in LP file\n");
        }

        Debug.Assert(s != pos);

        if (hasEmptyexponent)
        {
            if (IsRational)
                spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD01 Warning: In line " + lineno + ": found empty exponent in LP file - check for forbidden variable names with initial 'e' or 'E'\n");
            else
                spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD01 Warning: found empty exponent in LP file - check for forbidden variable names with initial 'e' or 'E'\n");
        }

        if (!hasDigits)
            value = a[pos] == '-' ? Num<R>.MinusOne : R.One;
        else
        {
            string tmp = new(a, pos, s - pos);
            if (IsRational)
            {
                try
                {
                    value = (R)(object)Rational.FromString(tmp);
                }
                catch (Exception e) when (e is FormatException or OverflowException or ArgumentException or DivideByZeroException)
                {
                    spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD04 Warning: In line " + lineno + ": malformed rational value in LP file\n");
                    OStream.Cerr.Write(e.Message).Write('\n');
                }
            }
            else
                value = R.CreateTruncating(CParse.Atof(tmp));
        }

        pos = s;

        if (LPFisSpace(a[pos]))
            pos++;

        return value;
    }

    /// <summary>Read the next column name from the input; the name may be added to the column set.</summary>
    private int LPFreadColName(char[] a, ref int pos, NameSet colnames, LPColSetBase<R> colset, LPColBase<R>? emptycol)
    {
        Debug.Assert(LPFisColName(a, pos));

        int s = pos;
        int colidx;

        // These are the characters that are not allowed in a column name.
        while ("+-.<>= ".IndexOf(a[s]) < 0 && a[s] != '\0')
            s++;

        string name = new(a, pos, s - pos);
        pos = s;

        if ((colidx = colnames.Number(name)) < 0)
        {
            // We only add the name if we got an empty column.
            if (emptycol == null)
                spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD02 Unknown variable \"" + name + "\" ");
            else
            {
                colidx = colnames.Num;
                colnames.Add(name);
                colset.Add(emptycol);
            }
        }

        if (LPFisSpace(a[pos]))
            pos++;

        return colidx;
    }

    /// <summary>Read the next &lt;, &gt;, =, ==, &lt;=, =&lt;, &gt;=, =&gt; and advance pos.</summary>
    private static int LPFreadSense(char[] a, ref int pos)
    {
        Debug.Assert(LPFisSense(a, pos));

        int sense = a[pos++];

        if (a[pos] == '<' || a[pos] == '>')
            sense = a[pos++];
        else if (a[pos] == '=')
            pos++;

        if (LPFisSpace(a[pos]))
            pos++;

        return sense;
    }

    /// <summary>Is the keyword present in buf? If yes, advance pos. Keywords may contain optional parts in [].</summary>
    private static bool LPFhasKeyword(char[] a, ref int pos, string keyword)
    {
        int i;
        int k;

        for (i = 0, k = 0; i < keyword.Length; i++, k++)
        {
            if (keyword[i] == '[')
            {
                i++;

                // Here we assume, that we have no optional part at the beginning
                while (char.ToLowerInvariant(a[pos + k]) == keyword[i] && a[pos + k] != '\0')
                {
                    k++;
                    i++;
                }
                while (keyword[i] != ']')
                    i++;
                --k;
            }
            else
            {
                if (keyword[i] != char.ToLowerInvariant(a[pos + k]))
                    break;
            }
        }

        // we have to be at the end of the keyword and the word found on the line also has to end here.
        if (i == keyword.Length && (a[pos + k] == '\0' || LPFisSpace(a[pos + k]) || LPFisSense(a, pos + k)))
        {
            pos += k;
            return true;
        }

        return false;
    }

    /// <summary>If there is a row name in the line, read it and advance pos.</summary>
    private static bool LPFhasRowName(char[] a, ref int pos, NameSet? rownames)
    {
        int s = -1;
        for (int t = pos; a[t] != '\0'; t++)
        {
            if (a[t] == ':')
            {
                s = t;
                break;
            }
        }

        if (s < 0)
            return false;

        int dcolpos = s - pos;
        int end;
        int srt;

        // skip spaces between name and ":"
        for (end = dcolpos - 1; end >= 0; end--)
            if (a[pos + end] != ' ')
                break;

        // are there only spaces in front of the ":" ?
        if (end < 0)
        {
            pos += dcolpos + 1;
            return false;
        }

        // skip spaces in front of name
        for (srt = end - 1; srt >= 0; srt--)
            if (a[pos + srt] == ' ')
                break;

        // go back to the non-space character
        srt++;

        Debug.Assert(srt <= end && a[pos + srt] != ' ');

        string name = new(a, pos + srt, end - srt + 1);

        rownames?.Add(name);

        pos += dcolpos + 1;
        return true;
    }

    private static R LPFreadInfinity(char[] a, ref int pos)
    {
        Debug.Assert(LPFisInfinity(a, pos));

        R sense = a[pos] == '-' ? Num<R>.MinusOne : R.One;
        ++pos;
        LPFhasKeyword(a, ref pos, "inf[inity]");
        return sense * Num<R>.Infinity;
    }

    /// <summary>reads a line (terminated by '\n' only, like std::getline); null if nothing could be read at EOF.</summary>
    private static string? ReadRawLine(TextReader input)
    {
        var sb = new StringBuilder();
        bool any = false;
        while (true)
        {
            int c = input.Read();
            if (c < 0)
                return any ? sb.ToString() : null;
            any = true;
            if (c == '\n')
                return sb.ToString();
            sb.Append((char)c);
        }
    }

    private enum LpfSection
    {
        Start,
        Objective,
        Constraints,
        Bounds,
        Integers,
        Binaries,
    }

    /// <summary>Reads LP in LP format from input stream.</summary>
    public virtual bool ReadLPF(TextReader input, NameSet? pRnames = null, NameSet? pCnames = null, DIdxSet? pIntvars = null)
    {
        LpfSection section = LpfSection.Start;

        var cset = new LPColSetBase<R>();
        var rset = new LPRowSetBase<R>();
        var emptycol = new LPColBase<R>();
        var row = new LPRowBase<R>();
        var vec = new DSVectorBase<R>();

        R val = R.One;
        int colidx;
        int sense = 0;

        int lineno = 0;
        bool initial;
        bool unnamed = true;
        bool finished = false;
        bool other;
        bool haveValue = false;
        int i;
        int k;
        R eps = Num<R>.From(_tolerances?.Epsilon ?? Spx.DefaultEpsZero);

        NameSet cnames = pCnames ?? new NameSet();
        cnames.Clear();
        NameSet rnames = pRnames ?? new NameSet();
        rnames.Clear();

        ClearLP();

        char[] buf = new char[8192];
        char[] tmp = new char[8192];
        char[] line = new char[8192];
        bool syntaxError = false;

        for (;;)
        {
            string? text = ReadRawLine(input);

            if (text == null)
            {
                OStream.Cerr.Write("ELPFRD07 No 'End' marker found").Endl();
                finished = !haveValue;
                break;
            }

            if (text.Length + 2 > buf.Length)
            {
                int sz = text.Length + 8192;
                buf = new char[sz];
                tmp = new char[sz];
                line = new char[sz];
            }

            text.CopyTo(0, buf, 0, text.Length);
            buf[text.Length] = '\0';

            lineno++;
            i = 0;
            int pos = 0;

            // 1. Remove comments.
            for (int t = 0; buf[t] != '\0'; t++)
            {
                if (buf[t] == '\\')
                {
                    buf[t] = '\0';
                    break;
                }
            }

            // 2. Look for keywords.
            if (section == LpfSection.Start)
            {
                if (LPFhasKeyword(buf, ref pos, "max[imize]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    ChangeSense(SPxSense.Maximize);
                    section = LpfSection.Objective;
                }
                else if (LPFhasKeyword(buf, ref pos, "min[imize]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    ChangeSense(SPxSense.Minimize);
                    section = LpfSection.Objective;
                }
            }
            else if (section == LpfSection.Objective)
            {
                if (LPFhasKeyword(buf, ref pos, "s[ubject][   ]t[o]")
                    || LPFhasKeyword(buf, ref pos, "s[uch][    ]t[hat]")
                    || LPFhasKeyword(buf, ref pos, "s[.][    ]t[.]")
                    || LPFhasKeyword(buf, ref pos, "lazy con[straints]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }

                    // store objective vector
                    for (int j = vec.Size - 1; j >= 0; --j)
                        cset.MaxObj[vec.Index(j)] = vec.Value(j);

                    // multiplication with -1 for minimization is done below
                    vec.Clear();
                    section = LpfSection.Constraints;
                }
            }
            else if (section == LpfSection.Constraints
                     && (LPFhasKeyword(buf, ref pos, "s[ubject][   ]t[o]")
                         || LPFhasKeyword(buf, ref pos, "s[uch][    ]t[hat]")
                         || LPFhasKeyword(buf, ref pos, "s[.][    ]t[.]")))
            {
                if (haveValue)
                {
                    syntaxError = true;
                    break;
                }
            }
            else
            {
                if (LPFhasKeyword(buf, ref pos, "lazy con[straints]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                }
                else if (LPFhasKeyword(buf, ref pos, "bound[s]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    section = LpfSection.Bounds;
                }
                else if (LPFhasKeyword(buf, ref pos, "bin[ary]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    section = LpfSection.Binaries;
                }
                else if (LPFhasKeyword(buf, ref pos, "bin[aries]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    section = LpfSection.Binaries;
                }
                else if (LPFhasKeyword(buf, ref pos, "gen[erals]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    section = LpfSection.Integers;
                }
                else if (LPFhasKeyword(buf, ref pos, "int[egers]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                    section = LpfSection.Integers;
                }
                else if (LPFhasKeyword(buf, ref pos, "end"))
                {
                    finished = !haveValue;
                    break;
                }
                else if (LPFhasKeyword(buf, ref pos, "s[ubject][   ]t[o]")
                         || LPFhasKeyword(buf, ref pos, "s[uch][    ]t[hat]")
                         || LPFhasKeyword(buf, ref pos, "s[.][    ]t[.]")
                         || LPFhasKeyword(buf, ref pos, "lazy con[straints]"))
                {
                    if (haveValue)
                    {
                        syntaxError = true;
                        break;
                    }
                }
            }

            // 3a. Look for row names in objective and drop it.
            if (section == LpfSection.Objective)
                LPFhasRowName(buf, ref pos, null);

            // 3b. Look for row name in constraint and store it.
            if (section == LpfSection.Constraints)
                if (LPFhasRowName(buf, ref pos, rnames))
                    unnamed = false;

            // 4a. Remove initial spaces.
            while (LPFisSpace(buf[pos + i]))
                i++;

            // 4b. remove spaces if they are not needed to separate tokens
            for (k = 0; buf[pos + i] != '\0'; i++)
                if (!LPFisSpace(buf[pos + i]) || LPFisColName(buf, pos + i + 1))
                    tmp[k++] = buf[pos + i];

            tmp[k] = '\0';

            // Now pos is free of unneeded spaces.
            if (tmp[0] == '\0')
                continue;

            // 4c. Collapse sequences of '+' and '-'.
            for (i = 0, k = 0; tmp[i] != '\0'; i++)
            {
                while ((tmp[i] == '+' || tmp[i] == '-') && (tmp[i + 1] == '+' || tmp[i + 1] == '-'))
                {
                    if (tmp[i++] == '-')
                        tmp[i] = tmp[i] == '-' ? '+' : '-';
                }
                line[k++] = tmp[i];
            }
            line[k] = '\0';

            // 5. Interpret line.
            int p = 0; // -1 means C++ nullptr
            initial = true;

            while (p >= 0 && line[p] != '\0')
            {
                int posOld = p;

                switch (section)
                {
                    case LpfSection.Objective:
                        if (LPFisValue(line, p))
                        {
                            R preSign = R.One;

                            // Already having here a value could only result from being the keyword "infinity"
                            if (haveValue)
                            {
                                if (IsRational ? R.Abs(val) != R.One : Spx.NE(R.Abs(val), R.One, eps))
                                {
                                    syntaxError = true;
                                    goto SyntaxErrorExit;
                                }

                                if (IsRational ? val == Num<R>.MinusOne : Spx.EQ(val, Num<R>.MinusOne, eps))
                                    preSign = val;
                            }

                            // non-finite coefficients are not allowed in the objective function
                            if (!IsRational && LPFisInfinity(line, p))
                            {
                                syntaxError = true;
                                goto SyntaxErrorExit;
                            }

                            haveValue = true;
                            val = LPFreadValue(line, ref p, lineno) * preSign;

                            // if the next character(s) are '+' or '-', a value
                            if (line[p] == '\0' && (line[p - 1] == '+' || line[p - 1] == '-'))
                                continue;
                        }

                        if (!haveValue && initial)
                            val = R.One;
                        else
                        {
                            if (!haveValue)
                            {
                                syntaxError = true;
                                goto SyntaxErrorExit;
                            }

                            haveValue = false;

                            // obj offset
                            if (line[p] == '\0' || LPFisValue(line, p))
                            {
                                ChangeObjOffset(ObjOffset() + val);
                                break;
                            }
                        }

                        if (!LPFisColName(line, p))
                        {
                            syntaxError = true;
                            goto SyntaxErrorExit;
                        }

                        colidx = LPFreadColName(line, ref p, cnames, cset, emptycol);
                        vec.Add(colidx, val);
                        break;

                    case LpfSection.Constraints:
                        if (LPFisValue(line, p))
                        {
                            R preSign = R.One;

                            // Already having here a value could only result from being the keyword "infinity"
                            if (haveValue)
                            {
                                if (IsRational ? R.Abs(val) != R.One : Spx.NE(R.Abs(val), R.One, eps))
                                {
                                    syntaxError = true;
                                    goto SyntaxErrorExit;
                                }

                                if (IsRational ? val == Num<R>.MinusOne : Spx.EQ(val, Num<R>.MinusOne, eps))
                                    preSign = val;
                            }

                            if (!IsRational && LPFisInfinity(line, p))
                            {
                                // sides of the constraint can be infinite
                                if (sense == 0)
                                {
                                    syntaxError = true;
                                    goto SyntaxErrorExit;
                                }

                                val = LPFreadInfinity(line, ref p) * preSign;
                            }
                            else
                                val = LPFreadValue(line, ref p, lineno) * preSign;

                            haveValue = true;

                            if (sense != 0)
                            {
                                if (sense == '<')
                                {
                                    row.Lhs = Num<R>.MinusInfinity;
                                    row.Rhs = val;
                                }
                                else if (sense == '>')
                                {
                                    row.Lhs = val;
                                    row.Rhs = Num<R>.Infinity;
                                }
                                else
                                {
                                    Debug.Assert(sense == '=');
                                    row.Lhs = val;
                                    row.Rhs = val;
                                }

                                row.SetRowVector(vec);
                                rset.Add(row);
                                vec.Clear();

                                if (!unnamed)
                                    unnamed = true;
                                else
                                    rnames.Add("C" + rset.Num);

                                haveValue = false;
                                val = R.One;
                                sense = 0;
                                p = -1;
                                // next line
                                continue;
                            }
                        }

                        if (!haveValue && initial)
                        {
                            haveValue = true;
                            val = R.One;
                        }
                        else if (line[p] == '\0')
                            continue;

                        if (haveValue)
                        {
                            if (LPFisColName(line, p))
                            {
                                colidx = LPFreadColName(line, ref p, cnames, cset, emptycol);

                                if (val != R.Zero)
                                {
                                    // Do we have this index already in the row?
                                    int n = vec.Pos(colidx);

                                    // if not, add it
                                    if (n < 0)
                                        vec.Add(colidx, val);
                                    // if yes, add them up and remove the element if it amounts to zero
                                    else
                                    {
                                        Debug.Assert(vec.Index(n) == colidx);

                                        val += vec.Value(n);

                                        if (val == R.Zero)
                                            vec.Remove(n);
                                        else
                                            vec.Value(n) = val;

                                        Debug.Assert(cnames.Has(colidx));

                                        spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD10 Duplicate index " + cnames[colidx] + " in line " + lineno + "\n");
                                    }
                                }

                                haveValue = false;
                            }
                            else
                            {
                                // We have a row like c1: <= 5 with no variables. We can not handle 10 <= 5; issue a syntax error.
                                if (val != R.One)
                                {
                                    syntaxError = true;
                                    goto SyntaxErrorExit;
                                }

                                // If the next thing is not the sense we give up also.
                                if (!LPFisSense(line, p))
                                {
                                    syntaxError = true;
                                    goto SyntaxErrorExit;
                                }

                                haveValue = false;
                            }
                        }

                        Debug.Assert(!haveValue);

                        if (LPFisSense(line, p))
                            sense = LPFreadSense(line, ref p);

                        break;

                    case LpfSection.Bounds:
                        other = false;
                        sense = 0;

                        if (LPFisValue(line, p))
                        {
                            val = LPFisInfinity(line, p) ? LPFreadInfinity(line, ref p) : LPFreadValue(line, ref p, lineno);

                            if (!LPFisSense(line, p))
                            {
                                syntaxError = true;
                                goto SyntaxErrorExit;
                            }

                            sense = LPFreadSense(line, ref p);
                            other = true;
                        }

                        if (!LPFisColName(line, p))
                        {
                            syntaxError = true;
                            goto SyntaxErrorExit;
                        }

                        if ((colidx = LPFreadColName(line, ref p, cnames, cset, null)) < 0)
                        {
                            spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD11 in Bounds section line " + lineno + " ignored\n");
                            line[p] = '\0';
                            continue;
                        }

                        if (sense != 0)
                        {
                            if (sense == '<')
                                cset.Lower[colidx] = val;
                            else if (sense == '>')
                                cset.Upper[colidx] = val;
                            else
                            {
                                Debug.Assert(sense == '=');
                                cset.Lower[colidx] = val;
                                cset.Upper[colidx] = val;
                            }
                        }

                        if (LPFisFree(line, p))
                        {
                            cset.Lower[colidx] = Num<R>.MinusInfinity;
                            cset.Upper[colidx] = Num<R>.Infinity;
                            other = true;
                            p += 4; // set position after the word "free"
                        }
                        else if (LPFisSense(line, p))
                        {
                            sense = LPFreadSense(line, ref p);
                            other = true;

                            if (!LPFisValue(line, p))
                            {
                                syntaxError = true;
                                goto SyntaxErrorExit;
                            }

                            val = LPFisInfinity(line, p) ? LPFreadInfinity(line, ref p) : LPFreadValue(line, ref p, lineno);

                            if (sense == '<')
                                cset.Upper[colidx] = val;
                            else if (sense == '>')
                                cset.Lower[colidx] = val;
                            else
                            {
                                Debug.Assert(sense == '=');
                                cset.Lower[colidx] = val;
                                cset.Upper[colidx] = val;
                            }
                        }

                        // Do we have a bound?
                        if (!other)
                        {
                            syntaxError = true;
                            goto SyntaxErrorExit;
                        }

                        break;

                    case LpfSection.Binaries:
                    case LpfSection.Integers:
                        if ((colidx = LPFreadColName(line, ref p, cnames, cset, null)) < 0)
                        {
                            spxout?.Msg(SPxOut.Verbosity.Warning, "WLPFRD12 in Binary/General section line " + lineno + " ignored\n");
                        }
                        else
                        {
                            if (section == LpfSection.Binaries)
                            {
                                if (cset.Lower[colidx] < R.Zero)
                                    cset.Lower[colidx] = R.Zero;

                                if (cset.Upper[colidx] > R.One)
                                    cset.Upper[colidx] = R.One;
                            }

                            pIntvars?.AddIdx(colidx);
                        }

                        break;

                    case LpfSection.Start:
                        OStream.Cerr.Write("ELPFRD13 This seems to be no LP format file").Endl();
                        syntaxError = true;
                        goto SyntaxErrorExit;

                    default:
                        throw new SPxInternalCodeException("XLPFRD01 This should never happen.");
                }

                if (p == posOld)
                {
                    syntaxError = true;
                    goto SyntaxErrorExit;
                }

                initial = false;
            }
        }

        if (!syntaxError)
        {
            Debug.Assert(IsConsistent());
            AddCols(cset);
            Debug.Assert(IsConsistent());
            AddRows(rset);
            Debug.Assert(IsConsistent());
        }

    SyntaxErrorExit:
        if (syntaxError)
            finished = false;

        if (finished)
        {
            if (spxout != null && spxout.Begin(SPxOut.Verbosity.Info2, out var old))
            {
                spxout.Out.Write("Finished reading ").Write(lineno).Write(" lines").Endl();
                spxout.End(old);
            }
        }
        else
            OStream.Cerr.Write("ELPFRD15 Syntax error in line ").Write(lineno).Endl();

        return finished;
    }

    // =============================================================================================
    // LP format writer
    // =============================================================================================

    private const int NumEntriesPerLine = 5;
    private const int MaxLineWriteLen = 65536;

    private string LPFgetRowName(int pIdx, NameSet? pRnames, int pNumWrittenRows)
    {
        Debug.Assert(pIdx >= 0 && pIdx < NRows);
        if (pRnames != null)
        {
            DataKey key = RId(pIdx);
            if (pRnames.Has(key))
                return pRnames[key];
        }
        return "C" + pNumWrittenRows;
    }

    private string GetColName(int pIdx, NameSet? pCnames)
    {
        Debug.Assert(pIdx >= 0 && pIdx < NCols);
        if (pCnames != null)
        {
            DataKey key = CId(pIdx);
            if (pCnames.Has(key))
                return pCnames[key];
        }
        return "x" + pIdx;
    }

    private void LPFwriteSVector(OStream pOutput, NameSet? pCnames, SVectorBase<R> pSvec, bool writeZeroCoefficients = false)
    {
        int numCoeffs = 0;
        int n = writeZeroCoefficients ? NCols : pSvec.Size;
        var dense = new VectorBase<R>(writeZeroCoefficients ? n : 0);
        long pos = pOutput.TellP;

        if (writeZeroCoefficients)
            dense.AssignValues(pSvec);

        for (int k = 0; k < n; ++k)
        {
            int j = writeZeroCoefficients ? k : pSvec.Index(k);
            R coeff = writeZeroCoefficients ? dense[k] : pSvec.Value(k);

            if (numCoeffs == 0)
                pOutput.Write(coeff).Write(' ').Write(GetColName(j, pCnames));
            else
            {
                if (IsRational)
                {
                    // insert a line break every NUM_ENTRIES_PER_LINE columns or whenever max line length is nearly exceeded
                    if (numCoeffs == NumEntriesPerLine
                        || pOutput.TellP - pos + (coeff.ToString()!.Length + 100) > MaxLineWriteLen)
                    {
                        numCoeffs = 0;
                        pOutput.Write("\n\t");

                        if (pOutput.TellP - pos > MaxLineWriteLen)
                            spxout?.Msg(SPxOut.Verbosity.Warning, "XLPSWR01 Warning: SOPLEX_MAX_LINE_WRITE_LEN possibly exceeded when writing LP file\n");

                        pos = pOutput.TellP;
                    }
                }
                else if (numCoeffs % NumEntriesPerLine == 0)
                    pOutput.Write("\n\t");

                if (coeff < R.Zero)
                    pOutput.Write(" - ").Write(-coeff);
                else
                    pOutput.Write(" + ").Write(coeff);

                pOutput.Write(' ').Write(GetColName(j, pCnames));
            }

            ++numCoeffs;
        }
    }

    private void LPFwriteObjective(OStream pOutput, NameSet? pCnames, bool writeZeroObjective)
    {
        int sense = (int)SpxSense();

        pOutput.Write(sense == (int)SPxSense.Minimize ? "Minimize\n" : "Maximize\n");
        pOutput.Write("  obj: ");

        VectorBase<R> obj = MaxObj();
        var svec = new DSVectorBase<R>(obj.Dim);
        svec.Assign(obj);
        svec.MulAssign(R.CreateTruncating(sense));
        LPFwriteSVector(pOutput, pCnames, svec, writeZeroObjective);
        pOutput.Write("\n");
    }

    private void LPFwriteRow(OStream pOutput, NameSet? pCnames, SVectorBase<R> pSvec, R pLhs, R pRhs)
    {
        long pos = pOutput.TellP;

        LPFwriteSVector(pOutput, pCnames, pSvec);

        if (IsRational)
        {
            long sidelen = (pLhs == pRhs || pLhs <= Num<R>.MinusInfinity) ? pRhs.ToString()!.Length : pLhs.ToString()!.Length;

            // insert a line break if max line length is in danger of being exceeded
            if (pOutput.TellP - pos + sidelen + 100 > MaxLineWriteLen)
            {
                pOutput.Write("\n\t");

                if (pOutput.TellP - pos > MaxLineWriteLen)
                    spxout?.Msg(SPxOut.Verbosity.Warning, "XLPSWR02 Warning: SOPLEX_MAX_LINE_WRITE_LEN possibly exceeded when writing LP file\n");

                pos = pOutput.TellP;
            }
        }

        if (pLhs == pRhs)
            pOutput.Write(" = ").Write(pRhs);
        else if (pLhs <= Num<R>.MinusInfinity)
            pOutput.Write(" <= ").Write(pRhs);
        else
        {
            Debug.Assert(pRhs >= Num<R>.Infinity);
            pOutput.Write(" >= ").Write(pLhs);
        }

        pOutput.Write("\n");

        if (IsRational && pOutput.TellP - pos > MaxLineWriteLen)
            spxout?.Msg(SPxOut.Verbosity.Warning, "XLPSWR03 Warning: SOPLEX_MAX_LINE_WRITE_LEN possibly exceeded when writing LP file\n");
    }

    private void LPFwriteRows(OStream pOutput, NameSet? pRnames, NameSet? pCnames)
    {
        pOutput.Write("Subject To\n");

        for (int i = 0; i < NRows; ++i)
        {
            R lhs = Lhs(i);
            R rhs = Rhs(i);

            if (lhs > Num<R>.MinusInfinity && rhs < Num<R>.Infinity && lhs != rhs)
            {
                // ranged row -> write two non-ranged rows
                pOutput.Write(' ').Write(LPFgetRowName(i, pRnames, i)).Write("_1 : ");
                LPFwriteRow(pOutput, pCnames, RowVector(i), lhs, Num<R>.Infinity);

                pOutput.Write(' ').Write(LPFgetRowName(i, pRnames, i)).Write("_2 : ");
                LPFwriteRow(pOutput, pCnames, RowVector(i), Num<R>.MinusInfinity, rhs);
            }
            else
            {
                pOutput.Write(' ').Write(LPFgetRowName(i, pRnames, i)).Write(" : ");
                LPFwriteRow(pOutput, pCnames, RowVector(i), lhs, rhs);
            }
        }
    }

    private void LPFwriteBounds(OStream pOutput, NameSet? pCnames)
    {
        long pos = pOutput.TellP;
        pOutput.Write("Bounds\n");

        for (int j = 0; j < NCols; ++j)
        {
            R lower = Lower(j);
            R upper = Upper(j);

            if (lower == upper)
            {
                pOutput.Write("  ").Write(GetColName(j, pCnames)).Write(" = ").Write(upper).Write('\n');
            }
            else if (lower > Num<R>.MinusInfinity)
            {
                if (upper < Num<R>.Infinity)
                {
                    // range bound
                    if (lower != R.Zero)
                        pOutput.Write("  ").Write(lower).Write(" <= ").Write(GetColName(j, pCnames)).Write(" <= ").Write(upper).Write('\n');
                    else
                        pOutput.Write("  ").Write(GetColName(j, pCnames)).Write(" <= ").Write(upper).Write('\n');
                }
                else if (lower != R.Zero)
                    pOutput.Write("  ").Write(lower).Write(" <= ").Write(GetColName(j, pCnames)).Write('\n');
            }
            else if (upper < Num<R>.Infinity)
                pOutput.Write("   -Inf <= ").Write(GetColName(j, pCnames)).Write(" <= ").Write(upper).Write('\n');
            else
                pOutput.Write("  ").Write(GetColName(j, pCnames)).Write(" free\n");

            if (IsRational)
            {
                if (pOutput.TellP - pos > MaxLineWriteLen)
                    spxout?.Msg(SPxOut.Verbosity.Warning, "XLPSWR04 Warning: SOPLEX_MAX_LINE_WRITE_LEN exceeded when writing LP file\n");
                pos = pOutput.TellP;
            }
        }
    }

    private void LPFwriteGenerals(OStream pOutput, NameSet? pCnames, DIdxSet? pIntvars)
    {
        if (pIntvars == null || pIntvars.Size <= 0)
            return; // no integer variables

        pOutput.Write("Generals\n");

        for (int j = 0; j < NCols; ++j)
            if (pIntvars.Pos(j) >= 0)
                pOutput.Write("  ").Write(GetColName(j, pCnames)).Write("\n");
    }

    /// <summary>Writes a file in LP format to <paramref name="pOutput"/>.</summary>
    public virtual void WriteLPF(OStream pOutput, NameSet? pRnames, NameSet? pCnames, DIdxSet? pIntvars = null, bool writeZeroObjective = false)
    {
        if (!IsRational)
            pOutput.DefaultFloat().SetPrecision(17);

        LPFwriteObjective(pOutput, pCnames, writeZeroObjective);
        LPFwriteRows(pOutput, pRnames, pCnames);
        LPFwriteBounds(pOutput, pCnames);
        LPFwriteGenerals(pOutput, pCnames, pIntvars);

        pOutput.Write("End").Endl();
    }

    // =============================================================================================
    // MPS writer
    // =============================================================================================

    private void MPSwriteRecord(OStream os, string? indicator, string? name, string? name1 = null, R value1 = default,
        string? name2 = null, R value2 = default)
    {
        long pos = os.TellP;
        os.Write(CFmt.Sprintf(" %-2.2s %-8.8s", indicator ?? "", name ?? ""));

        if (name1 != null)
        {
            if (IsRational)
            {
                os.Write(CFmt.Sprintf(" %-8.8s ", name1)).Write(value1);
                if (name2 != null)
                    os.Write(CFmt.Sprintf(" %-8.8s ", name2)).Write(value2);
            }
            else
            {
                os.Write(CFmt.Sprintf("%-8.8s  %.17g", name1, double.CreateTruncating(value1)));
                if (name2 != null)
                    os.Write(CFmt.Sprintf("   %-8.8s  %.17g", name2, double.CreateTruncating(value2)));
            }
        }

        os.Endl();

        if (IsRational && os.TellP - pos > MaxLineWriteLen)
            spxout?.Msg(SPxOut.Verbosity.Warning, "XMPSWR04 Warning: SOPLEX_MAX_LINE_WRITE_LEN exceeded when writing MPS file\n");
    }

    private static R MPSgetRHS(R left, R right)
    {
        if (left > Num<R>.MinusInfinity) // EQ or GE
            return left;
        if (right < Num<R>.Infinity) // LE
            return right;
        throw new SPxInternalCodeException("XMPSWR01 This should never happen.");
    }

    private string MPSgetRowName(int idx, NameSet? rnames)
    {
        Debug.Assert(idx >= 0 && idx < NRows);
        if (rnames != null)
        {
            DataKey key = RId(idx);
            if (rnames.Has(key))
                return rnames[key];
        }
        return "C" + idx;
    }

    /// <summary>Writes a file in MPS format to <paramref name="pOutput"/>.</summary>
    public virtual void WriteMPS(OStream pOutput, NameSet? pRnames, NameSet? pCnames, DIdxSet? pIntvars = null, bool writeZeroObjective = false)
    {
        string indicator;
        bool hasRanges = false;
        int i;
        int k;

        if (!IsRational)
            SPxOut.SetScientific(pOutput, 16);

        pOutput.Write("NAME          MPSDATA").Endl();

        // Rows
        pOutput.Write("ROWS").Endl();

        for (i = 0; i < NRows; i++)
        {
            if (Lhs(i) == Rhs(i))
                indicator = "E";
            else if (Lhs(i) > Num<R>.MinusInfinity && Rhs(i) < Num<R>.Infinity)
            {
                indicator = "E";
                hasRanges = true;
            }
            else if (Lhs(i) > Num<R>.MinusInfinity)
                indicator = "G";
            else if (Rhs(i) < Num<R>.Infinity)
                indicator = "L";
            else
                throw new SPxInternalCodeException("XMPSWR02 This should never happen.");

            MPSwriteRecord(pOutput, indicator, MPSgetRowName(i, pRnames));
        }

        MPSwriteRecord(pOutput, "N", "MINIMIZE");

        // Columns
        pOutput.Write("COLUMNS").Endl();

        bool hasIntvars = pIntvars != null && pIntvars.Size > 0;
        R eps = Num<R>.From(_tolerances?.Epsilon ?? Spx.DefaultEpsZero);

        for (int j = 0; j < (hasIntvars ? 2 : 1); j++)
        {
            bool isIntrun = hasIntvars && j == 1;

            if (isIntrun)
                pOutput.Write("    MARK0001  'MARKER'                 'INTORG'").Endl();

            for (i = 0; i < NCols; i++)
            {
                bool isIntvar = hasIntvars && pIntvars!.Pos(i) >= 0;

                if ((isIntrun && !isIntvar) || (!isIntrun && isIntvar))
                    continue;

                SVectorBase<R> col = ColVector(i);
                int colsize2 = (col.Size / 2) * 2;

                for (k = 0; k < colsize2; k += 2)
                    MPSwriteRecord(pOutput, null, GetColName(i, pCnames),
                        MPSgetRowName(col.Index(k), pRnames), col.Value(k),
                        MPSgetRowName(col.Index(k + 1), pRnames), col.Value(k + 1));

                if (colsize2 != col.Size)
                    MPSwriteRecord(pOutput, null, GetColName(i, pCnames),
                        MPSgetRowName(col.Index(k), pRnames), col.Value(k));

                bool writeObj = IsRational ? MaxObj(i) != R.Zero : Spx.IsNotZero(MaxObj(i), eps);
                if (writeObj || writeZeroObjective)
                    MPSwriteRecord(pOutput, null, GetColName(i, pCnames), "MINIMIZE", -MaxObj(i));
            }

            if (isIntrun)
                pOutput.Write("    MARK0001  'MARKER'                 'INTEND'").Endl();
        }

        // RHS
        pOutput.Write("RHS").Endl();

        i = 0;

        while (i < NRows)
        {
            R rhsval1 = R.Zero;
            R rhsval2 = R.Zero;

            for (; i < NRows; i++)
                if ((rhsval1 = MPSgetRHS(Lhs(i), Rhs(i))) != R.Zero)
                    break;

            if (i < NRows)
            {
                for (k = i + 1; k < NRows; k++)
                {
                    if ((rhsval2 = MPSgetRHS(Lhs(k), Rhs(k))) != R.Zero)
                        break;
                }

                if (k < NRows)
                    MPSwriteRecord(pOutput, null, "RHS", MPSgetRowName(i, pRnames), rhsval1, MPSgetRowName(k, pRnames), rhsval2);
                else
                    MPSwriteRecord(pOutput, null, "RHS", MPSgetRowName(i, pRnames), rhsval1);

                i = k + 1;
            }
        }

        // RANGES
        if (hasRanges)
        {
            pOutput.Write("RANGES").Endl();

            for (i = 0; i < NRows; i++)
            {
                if (Lhs(i) > Num<R>.MinusInfinity && Rhs(i) < Num<R>.Infinity)
                    MPSwriteRecord(pOutput, "", "RANGE", MPSgetRowName(i, pRnames), Rhs(i) - Lhs(i));
            }
        }

        // BOUNDS
        pOutput.Write("BOUNDS").Endl();

        for (i = 0; i < NCols; i++)
        {
            // skip variables that do not appear in the objective function or any constraint
            if (Lower(i) == Upper(i))
            {
                MPSwriteRecord(pOutput, "FX", "BOUND", GetColName(i, pCnames), Lower(i));
                continue;
            }

            if (Lower(i) <= Num<R>.MinusInfinity && Upper(i) >= Num<R>.Infinity)
            {
                MPSwriteRecord(pOutput, "FR", "BOUND", GetColName(i, pCnames));
                continue;
            }

            if (Lower(i) != R.Zero)
            {
                if (Lower(i) > Num<R>.MinusInfinity)
                    MPSwriteRecord(pOutput, "LO", "BOUND", GetColName(i, pCnames), Lower(i));
                else
                    MPSwriteRecord(pOutput, "MI", "BOUND", GetColName(i, pCnames));
            }

            if (hasIntvars && pIntvars!.Pos(i) >= 0)
            {
                // integer variables default to [0,1] in MPS, so the upper bound must be written in any case
                MPSwriteRecord(pOutput, "UP", "BOUND", GetColName(i, pCnames), Upper(i));
            }
            else
            {
                if (Upper(i) < Num<R>.Infinity)
                    MPSwriteRecord(pOutput, "UP", "BOUND", GetColName(i, pCnames), Upper(i));
            }
        }

        // ENDATA
        pOutput.Write("ENDATA").Endl();

        // write warning about objective function when writing a maximization problem
        if (SpxSense() == SPxSense.Maximize)
            spxout?.Msg(SPxOut.Verbosity.Warning, "XMPSWR03 Warning: objective function inverted when writing maximization problem in MPS file format\n");
    }

    // =============================================================================================
    // Dual problem
    // =============================================================================================

    /// <summary>Building the dual problem from a given LP (only usable with "primal" form LPs).</summary>
    public virtual void BuildDualProblem(SPxLPBase<R> dualLP, SPxRowId[]? primalRowIds = null, SPxColId[]? primalColIds = null,
        SPxRowId[]? dualRowIds = null, SPxColId[]? dualColIds = null)
    {
        BuildDualProblem(dualLP, primalRowIds, primalColIds, dualRowIds, dualColIds, out _, out _, out _, out _);
    }

    /// <summary>Building the dual problem from a given LP.</summary>
    public virtual void BuildDualProblem(SPxLPBase<R> dualLP, SPxRowId[]? primalRowIds, SPxColId[]? primalColIds,
        SPxRowId[]? dualRowIds, SPxColId[]? dualColIds, out int nprimalrows, out int nprimalcols, out int ndualrows, out int ndualcols)
    {
        if (typeof(R) == typeof(Rational))
        {
            // the Rational specialization of spxlpbase_rational.hpp is not implemented
            SPxOut.Error("Method buildDualProblem() not implemented for Rational\n");
            nprimalrows = nprimalcols = ndualrows = ndualcols = 0;
            return;
        }

        // Setting up the primalrowids and dualcolids arrays if not given as parameters
        if (primalRowIds == null || primalColIds == null || dualRowIds == null || dualColIds == null)
        {
            var primalrowids = new SPxRowId[2 * NRows];
            var primalcolids = new SPxColId[2 * NCols];
            var dualrowids = new SPxRowId[2 * NCols];
            var dualcolids = new SPxColId[2 * NRows];

            BuildDualProblem(dualLP, primalrowids, primalcolids, dualrowids, dualcolids,
                out nprimalrows, out nprimalcols, out ndualrows, out ndualcols);
            return;
        }

        R eps = Num<R>.From(_tolerances!.Epsilon);

        // setting the sense of the dual LP
        if (SpxSense() == SPxSense.Minimize)
            dualLP.ChangeSense(SPxSense.Maximize);
        else
            dualLP.ChangeSense(SPxSense.Minimize);

        var dualrows = new LPRowSetBase<R>(NCols);
        var dualcols = new LPColSetBase<R>(NRows);
        var col = new DSVectorBase<R>(1);

        int numAddedRows = 0;
        int numVarBoundCols = 0;
        int primalrowsidx = 0;
        int primalcolsidx = 0;

        for (int i = 0; i < NCols; ++i)
        {
            primalColIds[primalcolsidx] = CId(i);
            primalcolsidx++;

            if (Lower(i) <= Num<R>.MinusInfinity && Upper(i) >= Num<R>.Infinity) // unrestricted variables
            {
                dualrows.Create(0, Obj(i), Obj(i));
                numAddedRows++;
            }
            else if (Lower(i) <= Num<R>.MinusInfinity) // no lower bound is set, so the variable is <= 0
            {
                if (Spx.IsZero(Upper(i), eps)) // standard bound variable
                {
                    if (SpxSense() == SPxSense.Minimize)
                        dualrows.Create(0, Obj(i), Num<R>.Infinity);
                    else
                        dualrows.Create(0, Num<R>.MinusInfinity, Obj(i));
                }
                else // additional upper bound on the variable
                {
                    col.Add(numAddedRows, R.One);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        dualrows.Create(0, Obj(i), Obj(i));
                        dualcols.Add(Upper(i), Num<R>.MinusInfinity, col, R.Zero);
                    }
                    else
                    {
                        dualrows.Create(0, Obj(i), Obj(i));
                        dualcols.Add(Upper(i), R.Zero, col, Num<R>.Infinity);
                    }

                    col.Clear();
                    numVarBoundCols++;
                }

                numAddedRows++;
            }
            else if (Upper(i) >= Num<R>.Infinity) // no upper bound set, so the variable is >= 0
            {
                if (Spx.IsZero(Lower(i), eps)) // standard bound variable
                {
                    if (SpxSense() == SPxSense.Minimize)
                        dualrows.Create(0, Num<R>.MinusInfinity, Obj(i));
                    else
                        dualrows.Create(0, Obj(i), Num<R>.Infinity);
                }
                else // additional lower bound on the variable
                {
                    col.Add(numAddedRows, R.One);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        dualrows.Create(0, Obj(i), Obj(i));
                        dualcols.Add(Lower(i), R.Zero, col, Num<R>.Infinity);
                    }
                    else
                    {
                        dualrows.Create(0, Obj(i), Obj(i));
                        dualcols.Add(Lower(i), Num<R>.MinusInfinity, col, R.Zero);
                    }

                    col.Clear();
                    numVarBoundCols++;
                }

                numAddedRows++;
            }
            else if (Spx.NE(Lower(i), Upper(i), eps)) // a boxed variable
            {
                if (Spx.IsZero(Lower(i), eps)) // variable bounded between 0 and upper(i)
                {
                    col.Add(numAddedRows, R.One);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        dualrows.Create(0, Num<R>.MinusInfinity, Obj(i));
                        dualcols.Add(Upper(i), Num<R>.MinusInfinity, col, R.Zero);
                    }
                    else
                    {
                        dualrows.Create(0, Obj(i), Num<R>.Infinity);
                        dualcols.Add(Upper(i), R.Zero, col, Num<R>.Infinity);
                    }

                    col.Clear();
                    numVarBoundCols++;
                }
                else if (Spx.IsZero(Upper(i), eps)) // variable bounded between lower(i) and 0
                {
                    col.Add(numAddedRows, R.One);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        dualrows.Create(0, Obj(i), Num<R>.Infinity);
                        dualcols.Add(Lower(i), R.Zero, col, Num<R>.Infinity);
                    }
                    else
                    {
                        dualrows.Create(0, Num<R>.MinusInfinity, Obj(i));
                        dualcols.Add(Lower(i), Num<R>.MinusInfinity, col, R.Zero);
                    }

                    col.Clear();
                    numVarBoundCols++;
                }
                else // variable bounded between lower(i) and upper(i)
                {
                    dualrows.Create(0, Obj(i), Obj(i));

                    col.Add(numAddedRows, R.One);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        dualcols.Add(Lower(i), R.Zero, col, Num<R>.Infinity);
                        dualcols.Add(Upper(i), Num<R>.MinusInfinity, col, R.Zero);
                    }
                    else
                    {
                        dualcols.Add(Lower(i), Num<R>.MinusInfinity, col, R.Zero);
                        dualcols.Add(Upper(i), R.Zero, col, Num<R>.Infinity);
                    }

                    col.Clear();
                    numVarBoundCols += 2;
                }

                numAddedRows++;
            }
            else
            {
                // fixed variable
                Debug.Assert(Lower(i) == Upper(i));

                dualrows.Create(0, Obj(i), Obj(i));

                col.Add(numAddedRows, R.One);
                dualcols.Add(Lower(i), R.Zero, col, Num<R>.Infinity);
                dualcols.Add(Lower(i), Num<R>.MinusInfinity, col, R.Zero);
                col.Clear();

                numVarBoundCols += 2;
                numAddedRows++;
            }
        }

        // adding the empty rows to the dual LP
        dualLP.AddRows(dualrows);

        // set the dual row ids
        for (int i = 0; i < primalcolsidx; i++)
            dualRowIds[i] = dualLP.RId(i);

        nprimalcols = primalcolsidx;
        ndualrows = primalcolsidx;

        // iterating over each of the rows to create dual columns
        for (int i = 0; i < NRows; ++i)
        {
            // checking the type of the row
            switch (RowType(i))
            {
                case LPRowType.Range: // range constraint, requires the addition of two dual variables
                    Debug.Assert(Lhs(i) > Num<R>.MinusInfinity && Rhs(i) < Num<R>.Infinity);

                    if (SpxSense() == SPxSense.Minimize)
                    {
                        primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                        primalrowsidx++;
                        dualcols.Add(Lhs(i), R.Zero, RowVector(i), Num<R>.Infinity);

                        primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                        primalrowsidx++;
                        dualcols.Add(Rhs(i), Num<R>.MinusInfinity, RowVector(i), R.Zero);
                    }
                    else
                    {
                        primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                        primalrowsidx++;
                        dualcols.Add(Lhs(i), Num<R>.MinusInfinity, RowVector(i), R.Zero);

                        primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                        primalrowsidx++;
                        dualcols.Add(Rhs(i), R.Zero, RowVector(i), Num<R>.Infinity);
                    }

                    break;

                case LPRowType.GreaterEqual: // >= constraint
                    Debug.Assert(Lhs(i) > Num<R>.MinusInfinity);
                    primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                    primalrowsidx++;

                    if (SpxSense() == SPxSense.Minimize)
                        dualcols.Add(Lhs(i), R.Zero, RowVector(i), Num<R>.Infinity);
                    else
                        dualcols.Add(Lhs(i), Num<R>.MinusInfinity, RowVector(i), R.Zero);

                    break;

                case LPRowType.LessEqual: // <= constriant
                    Debug.Assert(Rhs(i) < Num<R>.Infinity);
                    primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                    primalrowsidx++;

                    if (SpxSense() == SPxSense.Minimize)
                        dualcols.Add(Rhs(i), Num<R>.MinusInfinity, RowVector(i), R.Zero);
                    else
                        dualcols.Add(Rhs(i), R.Zero, RowVector(i), Num<R>.Infinity);

                    break;

                case LPRowType.Equal: // Equality constraint
                    Debug.Assert(Spx.EQ(Lhs(i), Rhs(i), eps));
                    primalRowIds[primalrowsidx] = RId(i); // setting the rowid for the primal row
                    primalrowsidx++;
                    dualcols.Add(Rhs(i), Num<R>.MinusInfinity, RowVector(i), Num<R>.Infinity);
                    break;

                default:
                    throw new SPxInternalCodeException("XLPFRD01 This should never happen.");
            }
        }

        // adding the filled columns to the dual LP
        dualLP.AddCols(dualcols);

        // setting the dual column ids
        for (int i = 0; i < primalrowsidx; i++)
            dualColIds[i] = dualLP.CId(i + numVarBoundCols);

        nprimalrows = primalrowsidx;
        ndualcols = primalrowsidx;
    }
}
