// Emulation of the formatting behavior of std::ostream (libstdc++) used by the SoPlex output code.
using System.Globalization;
using System.Runtime.CompilerServices;
using System.Numerics;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// A text output stream with the formatting state of a C++ <c>std::ostream</c>: precision, floatfield
/// (fixed/scientific/default), one-shot field width, fill character and adjustment.
/// All number output is culture-invariant and matches libstdc++ exactly.
/// </summary>
public sealed class OStream
{
    public enum FloatField
    {
        Default,
        Fixed,
        Scientific,
    }

    public enum Adjust
    {
        Right,
        Left,
        Internal,
    }

    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    private readonly TextWriter _writer;
    private readonly OStream? _tie;
    private int _width;

    /// <summary>precision used for floating point output (default 6)</summary>
    public int Precision { get; set; } = 6;

    /// <summary>floating point notation</summary>
    public FloatField Field { get; set; } = FloatField.Default;

    /// <summary>fill character for padding</summary>
    public char Fill { get; set; } = ' ';

    /// <summary>adjustment of padded output</summary>
    public Adjust Adjustment { get; set; } = Adjust.Right;

    /// <summary>std::showpos</summary>
    public bool ShowPos { get; set; }

    /// <summary>std::boolalpha</summary>
    public bool BoolAlpha { get; set; }

    /// <summary>true while the stream is in a good state (always true for managed writers unless closed).</summary>
    public bool Good { get; private set; } = true;

    public OStream(TextWriter writer, OStream? tie = null)
    {
        _writer = writer;
        _tie = tie;
    }

    /// <summary>The underlying writer.</summary>
    public TextWriter Writer => _writer;

    private static OStream? _cout;
    private static OStream? _cerr;

    /// <summary>Buffered standard output (std::cout).</summary>
    public static OStream Cout => _cout ??= new OStream(
        new StreamWriter(Console.OpenStandardOutput(), new UTF8Encoding(false), 1 << 16) { AutoFlush = false });

    /// <summary>Standard error (std::cerr), tied to <see cref="Cout"/>.</summary>
    public static OStream Cerr => _cerr ??= new OStream(
        new StreamWriter(Console.OpenStandardError(), new UTF8Encoding(false), 256) { AutoFlush = true }, Cout);

    /// <summary>Replace the standard streams (e.g. for tests).</summary>
    public static void SetStandardStreams(TextWriter cout, TextWriter cerr)
    {
        _cout = new OStream(cout);
        _cerr = new OStream(cerr, _cout);
    }

    /// <summary>Creates a stream writing into a StringBuilder (std::stringstream).</summary>
    public static OStream ForString(StringBuilder sb) => new(new StringWriter(sb, Inv));

    // ------------------------------------------------------------------------------------------
    // manipulators
    // ------------------------------------------------------------------------------------------

    /// <summary>std::setw</summary>
    public OStream SetW(int w)
    {
        _width = w;
        return this;
    }

    /// <summary>std::setprecision</summary>
    public OStream SetPrecision(int p)
    {
        Precision = p;
        return this;
    }

    /// <summary>std::fixed</summary>
    public OStream Fixed()
    {
        Field = FloatField.Fixed;
        return this;
    }

    /// <summary>std::scientific</summary>
    public OStream Scientific()
    {
        Field = FloatField.Scientific;
        return this;
    }

    /// <summary>std::defaultfloat (or unsetf(floatfield))</summary>
    public OStream DefaultFloat()
    {
        Field = FloatField.Default;
        return this;
    }

    /// <summary>std::left</summary>
    public OStream Left()
    {
        Adjustment = Adjust.Left;
        return this;
    }

    /// <summary>std::right</summary>
    public OStream Right()
    {
        Adjustment = Adjust.Right;
        return this;
    }

    /// <summary>std::setfill</summary>
    public OStream SetFill(char c)
    {
        Fill = c;
        return this;
    }

    /// <summary>std::endl: newline and flush</summary>
    public OStream Endl()
    {
        Raw("\n");
        _writer.Flush();
        return this;
    }

    /// <summary>std::flush</summary>
    public OStream Flush()
    {
        _writer.Flush();
        return this;
    }

    // ------------------------------------------------------------------------------------------
    // output
    // ------------------------------------------------------------------------------------------

    private void Raw(string s)
    {
        if (_tie != null)
            _tie.Flush();
        _writer.Write(s);
        _charsWritten += s.Length;
    }

    private long _charsWritten;

    /// <summary>Number of characters written so far (C++ tellp() for freshly opened streams).</summary>
    public long TellP => _charsWritten;

    private void Padded(string s, bool numeric = false)
    {
        int w = _width;
        _width = 0;
        if (s.Length >= w)
        {
            Raw(s);
            return;
        }

        int pad = w - s.Length;
        if (Adjustment == Adjust.Left)
            Raw(s + new string(Fill, pad));
        else if (Adjustment == Adjust.Internal && numeric && s.Length > 0 && (s[0] == '-' || s[0] == '+'))
            Raw(s[0] + new string(Fill, pad) + s[1..]);
        else
            Raw(new string(Fill, pad) + s);
    }

    public OStream Write(string? s)
    {
        Padded(s ?? "");
        return this;
    }

    public OStream Write(char c)
    {
        Padded(c.ToString());
        return this;
    }

    public OStream Write(int v)
    {
        string s = v.ToString(Inv);
        if (ShowPos && v >= 0)
            s = "+" + s;
        Padded(s, true);
        return this;
    }

    public OStream Write(long v)
    {
        string s = v.ToString(Inv);
        if (ShowPos && v >= 0)
            s = "+" + s;
        Padded(s, true);
        return this;
    }

    public OStream Write(uint v)
    {
        Padded(v.ToString(Inv), true);
        return this;
    }

    public OStream Write(ulong v)
    {
        Padded(v.ToString(Inv), true);
        return this;
    }

    public OStream Write(bool b)
    {
        Padded(BoolAlpha ? (b ? "true" : "false") : (b ? "1" : "0"), true);
        return this;
    }

    /// <summary>Formats a double exactly as libstdc++ does for the current stream state.</summary>
    public string FormatDouble(double v)
    {
        char conv = Field switch
        {
            FloatField.Fixed => 'f',
            FloatField.Scientific => 'e',
            _ => 'g',
        };
        return CFmt.FormatDouble(v, conv, Precision, 0, false, ShowPos);
    }

    public OStream Write(double v)
    {
        Padded(FormatDouble(v), true);
        return this;
    }

    public OStream Write(float v) => Write((double)v);

    /// <summary>Output of a Rational (boost format "num/den" or "num").</summary>
    public OStream Write(Rational r)
    {
        Padded(r.ToString(), true);
        return this;
    }

    /// <summary>Generic number output (double or Rational).</summary>
    public OStream Write<R>(R v) where R : INumberBase<R>
    {
        if (typeof(R) == typeof(double))
            return Write(double.CreateTruncating(v));
        if (typeof(R) == typeof(Rational))
            return Write((Rational)(object)v);
        if (typeof(R) == typeof(int))
            return Write(int.CreateTruncating(v));
        if (typeof(R) == typeof(BigFloat))
        {
            BigFloat x = Unsafe.As<R, BigFloat>(ref v);
            Padded(x.BoostStr(Precision, Field == FloatField.Scientific, Field == FloatField.Fixed, false, ShowPos), true);
            return this;
        }

        return Write(v.ToString() ?? "");
    }

    /// <summary>Formats a number as a default-state std::ostream would (precision 6, %g).</summary>
    public static string Format<R>(R v) where R : INumberBase<R>
    {
        if (typeof(R) == typeof(double))
            return CFmt.FormatDouble(double.CreateTruncating(v), 'g', 6, 0, false, false);
        if (typeof(R) == typeof(Rational))
            return ((Rational)(object)v).ToString();
        if (typeof(R) == typeof(BigFloat))
            return Unsafe.As<R, BigFloat>(ref v).BoostStr(6, false, false, false, false);
        return v.ToString() ?? "";
    }
}
