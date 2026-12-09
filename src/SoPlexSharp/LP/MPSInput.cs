// Port of mpsinput.h / mpsinput.cpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// MPS file reader: reads an MPS format data file line by line, splitting each line into fields
/// (fixed and free MPS format are both supported, as in SoPlex).
/// </summary>
public sealed class MPSInput
{
    public enum Section
    {
        Name,
        Objsen,
        Objname,
        Rows,
        Columns,
        Rhs,
        Ranges,
        Bounds,
        Endata,
    }

    public enum Sense
    {
        Maximize = 1,
        Minimize = -1,
    }

    public const int MaxLineLen = 256;

    private const char PatchChar = '_';
    private const char Blank = ' ';
    private const int MaxIgnore = 1000;

    private Section _section;
    private readonly TextReader _input;
    private int _lineno;
    private Sense _objsense;
    private bool _hasError;
    private readonly char[] _buf = new char[MaxLineLen + 81];
    private int _bufLen;
    private string? _f0, _f1, _f2, _f3, _f4, _f5;
    private string _probname = "";
    private string _objname = "";
    private bool _isInteger;
    private bool _isNewFormat;
    private int _ignored;
    private bool _eof;

    public MPSInput(TextReader input)
    {
        _section = Section.Name;
        _input = input;
        _lineno = 0;
        _objsense = Sense.Minimize;
        _hasError = false;
        _isInteger = false;
        _isNewFormat = false;
        _ignored = 0;
    }

    public Section CurrentSection => _section;
    public int LineNo => _lineno;
    public string? Field0 => _f0;
    public string? Field1 => _f1;
    public string? Field2 => _f2;
    public string? Field3 => _f3;
    public string? Field4 => _f4;
    public string? Field5 => _f5;
    public string ProbName => _probname;
    public string ObjName => _objname;
    public Sense ObjSense => _objsense;
    public bool HasError => _hasError;
    public bool IsInteger => _isInteger;

    public void SetSection(Section s) => _section = s;

    public void SetProbName(string name) => _probname = name.Length >= MaxLineLen ? name[..(MaxLineLen - 1)] : name;

    public void SetObjName(string name) => _objname = name.Length >= MaxLineLen ? name[..(MaxLineLen - 1)] : name;

    public void SetObjSense(Sense sense) => _objsense = sense;

    public void SyntaxError()
    {
        OStream.Cerr.Write("Syntax error in line ").Write(_lineno).Endl();
        _section = Section.Endata;
        _hasError = true;
    }

    public void EntryIgnored(string what, string whatName, string entity, string entityName)
    {
        if (_ignored < MaxIgnore)
        {
            OStream.Cerr.Write("Warning: line ").Write(_lineno).Write(": ")
                .Write(what).Write(" \"").Write(whatName).Write("\"")
                .Write(" for ").Write(entity).Write(" \"")
                .Write(entityName).Write("\" ignored").Endl();
            ++_ignored;

            if (_ignored == MaxIgnore)
                OStream.Cerr.Write("Warning: This was the ").Write(MaxIgnore)
                    .Write(" ignored entry. No further warnings on ")
                    .Write("ignored entries will be given.").Endl();
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ClearFrom(int pos)
    {
        for (int i = pos; i < 80; i++)
            _buf[i] = Blank;
        _buf[80] = '\0';
        if (_bufLen < 80)
            _bufLen = 80;
    }

    private void PatchField(int beg, int end)
    {
        while (beg <= end && _buf[end] == Blank)
            end--;
        while (beg <= end && _buf[beg] == Blank)
            beg++;
        for (int i = beg; i <= end; i++)
            if (_buf[i] == Blank)
                _buf[i] = PatchChar;
    }

    /// <summary>emulates std::istream::getline(buf, MAX_LINE_LEN): false on failure (too long line / no data at EOF).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private bool GetLine(out bool failNotEof)
    {
        failNotEof = false;
        if (_eof)
            return false;

        int n = 0;
        while (true)
        {
            int c = _input.Read();
            if (c < 0)
            {
                _eof = true;
                _bufLen = n;
                _buf[n] = '\0';
                // C++: eof set; extraction of nothing additionally sets failbit, but eof() is true -> line processed
                return n > 0 || true;
            }
            if (c == '\n')
            {
                _bufLen = n;
                _buf[n] = '\0';
                return true;
            }
            if (n + 1 >= MaxLineLen)
            {
                // buffer full: failbit set (and not at eof)
                _bufLen = n;
                _buf[n] = '\0';
                failNotEof = true;
                return false;
            }
            _buf[n++] = (char)c;
        }
    }

    private int _tokPos;

    private void StrtokInit(int pos) => _tokPos = pos;

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private string? Strtok()
    {
        int i = _tokPos;
        int len = _bufLen;
        while (i < len && _buf[i] == ' ')
            i++;
        if (i >= len || _buf[i] == '\0')
        {
            _tokPos = i;
            return null;
        }
        int start = i;
        while (i < len && _buf[i] != ' ' && _buf[i] != '\0')
            i++;
        string tok = new(_buf, start, i - start);
        // strtok: skip the delimiter, but never move past the terminating '\0'
        _tokPos = (i < len && _buf[i] == ' ') ? i + 1 : i;
        return tok;
    }

    /// <summary>reads an MPS format data line and parse the fields.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public bool ReadLine()
    {
        bool isMarker;
        bool isComment;

        do
        {
            _f0 = _f1 = _f2 = _f3 = _f4 = _f5 = null;
            isMarker = false;

            // Read until we have a non-empty, non-comment line.
            do
            {
                bool hadEofBefore = _eof;
                bool ok = GetLine(out bool failNotEof);
                if (!ok && failNotEof)
                    return false;
                if (hadEofBefore)
                    return false; // C++ would loop forever on an empty line at EOF

                _lineno++;

                isComment = true;

                // Ignore comment lines
                if (_bufLen > 0 && _buf[0] == '*')
                    continue;

                // Normalize line and check for comment line
                int len0 = StrLen();
                for (int i = 0; i < len0; i++)
                {
                    if (_buf[i] == '\t' || _buf[i] == '\n' || _buf[i] == '\r')
                        _buf[i] = Blank;
                    else if (_buf[i] != Blank)
                        isComment = false;
                }
            }
            while (isComment);

            int len = StrLen();
            _bufLen = len;

            if (len < 80)
                ClearFrom(len);

            Debug.Assert(StrLen() >= 80);

            // Look for new section
            if (_buf[0] != Blank)
            {
                StrtokInit(0);
                _f0 = Strtok();
                Debug.Assert(_f0 != null);
                _f1 = Strtok();
                return true;
            }

            if (!_isNewFormat)
            {
                // Test for fixed format comments
                if (_buf[14] == '$' && _buf[13] == ' ')
                    ClearFrom(14);
                else if (_buf[39] == '$' && _buf[38] == ' ')
                    ClearFrom(39);

                // Test for fixed format
                int space = _buf[3]
                            | _buf[12] | _buf[13]
                            | _buf[22] | _buf[23]
                            | _buf[36] | _buf[37] | _buf[38]
                            | _buf[47] | _buf[48]
                            | _buf[61] | _buf[62] | _buf[63];

                if (space == Blank)
                {
                    bool number = false;
                    for (int k = 24; k <= 35; k++)
                        number |= CParse.IsDigit(_buf[k]);

                    // len < 13 is handle ROW lines with embedded spaces in the names correctly
                    if ((_section != Section.Rows && number) || (_section == Section.Rows && len < 13))
                    {
                        // Now we assume fixed format, so we patch possible embedded spaces.
                        PatchField(4, 12);
                        PatchField(14, 22);
                        PatchField(39, 47);
                    }
                    else
                    {
                        _isNewFormat = true;
                    }
                }
                else
                {
                    _isNewFormat = true;
                }
            }

            StrtokInit(1);

            do
            {
                if ((_f1 = Strtok()) == null)
                    break;

                if ((_f2 = Strtok()) == null || _f2[0] == '$')
                {
                    _f2 = null;
                    break;
                }

                if (_f2 == "'MARKER'")
                    isMarker = true;

                if ((_f3 = Strtok()) == null || _f3[0] == '$')
                {
                    _f3 = null;
                    break;
                }

                if (isMarker)
                {
                    if (_f3 == "'INTORG'")
                        _isInteger = true;
                    else if (_f3 == "'INTEND'")
                        _isInteger = false;
                    else
                        break; // unknown marker
                }

                if (_f3 == "'MARKER'")
                    isMarker = true;

                if ((_f4 = Strtok()) == null || _f4[0] == '$')
                {
                    _f4 = null;
                    break;
                }

                if (isMarker)
                {
                    if (_f4 == "'INTORG'")
                        _isInteger = true;
                    else if (_f4 == "'INTEND'")
                        _isInteger = false;
                    else
                        break; // unknown marker
                }

                if ((_f5 = Strtok()) == null || _f5[0] == '$')
                    _f5 = null;
            }
            while (false);
        }
        while (isMarker);

        return true;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private int StrLen()
    {
        int i = 0;
        while (i < _bufLen && _buf[i] != '\0')
            i++;
        return i;
    }

    /// <summary>Inserts a name into the field list, shifting the others.</summary>
    public void InsertName(string name, bool second = false)
    {
        _f5 = _f4;
        _f4 = _f3;
        _f3 = _f2;

        if (second)
            _f2 = name;
        else
        {
            _f2 = _f1;
            _f1 = name;
        }
    }
}
