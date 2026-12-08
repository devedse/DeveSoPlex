// Port of random.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

namespace SoPlexSharp;

/// <summary>
/// Random numbers: KISS random number generator by George Marsaglia (combination of a linear
/// congruential generator, Xorshift and lag-1 multiply-with-carry). Bit-identical to SoPlex.
/// </summary>
public sealed class Random
{
    private const uint DefaultLin = 123456789u;
    private const uint DefaultXor = 362436000u;
    private const uint DefaultMwc = 521288629u;
    private const uint DefaultCst = 7654321u;
    private const ulong RStep = 1103515245ul;
    private const ulong RAdd = 12345ul;

    private uint _seedshift;
    private uint _linSeed;
    private uint _xorSeed;
    private uint _mwcSeed;
    private uint _cstSeed;

    public Random(uint randomseed = 0) => SetSeed(randomseed);

    private double NextRandom()
    {
        // linear congruential
        _linSeed = (uint)(_linSeed * RStep + RAdd);

        // Xorshift
        _xorSeed ^= _xorSeed << 13;
        _xorSeed ^= _xorSeed >> 17;
        _xorSeed ^= _xorSeed << 5;

        // Multiply-with-carry
        ulong t = 698769069ul * _mwcSeed + _cstSeed;
        _cstSeed = (uint)(t >> 32);
        _mwcSeed = (uint)t;

        return unchecked(_linSeed + _xorSeed + _mwcSeed) / (double)uint.MaxValue;
    }

    /// <summary>returns next random number in [minimum, maximum]</summary>
    public double Next(double minimum = 0.0, double maximum = 1.0)
    {
        double randnumber = NextRandom();
        // multiply minimum and maximum separately by randnumber in order to avoid overflow
        return minimum * (1.0 - randnumber) + maximum * randnumber;
    }

    /// <summary>returns the initial seed shift</summary>
    public uint Seed => _seedshift;

    /// <summary>initialize all seeds of the random number generator</summary>
    public void SetSeed(uint initshift)
    {
        _seedshift = initshift;
        unchecked
        {
            // use max to avoid zero after overflowing
            _linSeed = Math.Max(DefaultLin + initshift, 1u);
            _xorSeed = Math.Max(DefaultXor + initshift, 1u);
            _mwcSeed = Math.Max(DefaultMwc + initshift, 1u);
            _cstSeed = DefaultCst + initshift;
        }
        Debug.Assert(_linSeed > 0 && _xorSeed > 0 && _mwcSeed > 0);
        // advance state once to have more random values
        _ = NextRandom();
    }
}
