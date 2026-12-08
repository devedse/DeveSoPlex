// Port of spxout.h/.cpp (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Runtime.CompilerServices;

namespace SoPlexSharp;

/// <summary>
/// Wrapper for several output streams. A verbosity level is used to decide which stream to use and whether
/// to really print a given message. The <c>SPX_MSG_*</c> macros of SoPlex are expressed as
/// <c>if (spxout.Begin(level, out var old)) { spxout.Out.Write(...); spxout.End(old); }</c>.
/// </summary>
public sealed class SPxOut
{
    /// <summary>Verbosity level</summary>
    public enum Verbosity
    {
        Error = 0,
        Warning = 1,
        Debug = 2,
        Info1 = 3,
        Info2 = 4,
        Info3 = 5,
    }

    private Verbosity _verbosity;
    private readonly OStream[] _streams;

    public SPxOut()
    {
        _verbosity = Verbosity.Error;
        _streams = new OStream[(int)Verbosity.Info3 + 1];
        _streams[(int)Verbosity.Error] = _streams[(int)Verbosity.Warning] = OStream.Cerr;
        for (int i = (int)Verbosity.Debug; i <= (int)Verbosity.Info3; ++i)
            _streams[i] = OStream.Cout;
    }

    public SPxOut(SPxOut rhs)
    {
        _verbosity = rhs._verbosity;
        _streams = (OStream[])rhs._streams.Clone();
    }

    /// <summary>Assignment (copies verbosity and the non-error streams, as C++ operator=).</summary>
    public SPxOut Assign(SPxOut rhs)
    {
        if (!ReferenceEquals(this, rhs))
            _verbosity = rhs._verbosity;
        for (int i = (int)Verbosity.Debug; i <= (int)Verbosity.Info3; ++i)
            _streams[i] = rhs._streams[i];
        return this;
    }

    /// <summary>current verbosity level</summary>
    public Verbosity CurrentVerbosity
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _verbosity;
        set => _verbosity = value;
    }

    public void SetVerbosity(Verbosity v) => _verbosity = v;

    public Verbosity GetVerbosity() => _verbosity;

    /// <summary>Sets the stream for the specified verbosity level.</summary>
    public void SetStream(Verbosity verbosity, OStream stream) => _streams[(int)verbosity] = stream;

    /// <summary>Returns the stream for the specified verbosity level.</summary>
    public OStream GetStream(Verbosity verbosity) => _streams[(int)verbosity];

    /// <summary>Returns the stream for the current verbosity.</summary>
    public OStream Out => _streams[(int)_verbosity];

    /// <summary>Returns the stream for the current verbosity (C++ getCurrentStream()).</summary>
    public OStream GetCurrentStream() => Out;

    /// <summary>
    /// Enter a message block of level <paramref name="level"/> (SOPLEX_DO_WITH_TMP_VERBOSITY): returns false if
    /// the message is suppressed; otherwise switches to the level's stream (restore with <see cref="End"/>).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Begin(Verbosity level, out Verbosity old)
    {
        old = _verbosity;
        if (level <= _verbosity)
        {
            _verbosity = level;
            return true;
        }
        return false;
    }

    /// <summary>Leave a message block started with <see cref="Begin"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void End(Verbosity old) => _verbosity = old;

    /// <summary>true iff messages of the given level are printed.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Shows(Verbosity level) => level <= _verbosity;

    /// <summary>Prints a complete message (string) at the given level (convenience for simple messages).</summary>
    public void Msg(Verbosity level, string text)
    {
        if (level <= _verbosity)
        {
            Verbosity old = _verbosity;
            _verbosity = level;
            Out.Write(text);
            _verbosity = old;
        }
    }

    /// <summary>SPX_MSG_WARNING with a complete text.</summary>
    public void Warning(string text) => Msg(Verbosity.Warning, text);

    /// <summary>SPX_MSG_INFO1 with a complete text.</summary>
    public void Info1(string text) => Msg(Verbosity.Info1, text);

    /// <summary>SPX_MSG_INFO2 with a complete text.</summary>
    public void Info2(string text) => Msg(Verbosity.Info2, text);

    /// <summary>SPX_MSG_INFO3 with a complete text.</summary>
    public void Info3(string text) => Msg(Verbosity.Info3, text);

    /// <summary>SPX_MSG_ERROR: errors are always printed to std::cerr.</summary>
    public static void Error(string text) => OStream.Cerr.Write(text);

    /// <summary>set floating point output of the stream to scientific with the given precision.</summary>
    public static void SetScientific(OStream stream, int precision = 8) => stream.SetPrecision(precision).Scientific();

    /// <summary>set floating point output of the stream to fixed with the given precision.</summary>
    public static void SetFixed(OStream stream, int precision = 8) => stream.SetPrecision(precision).Fixed();
}
