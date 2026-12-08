// C-compatible number parsing (strtod/atof/atoi semantics of glibc), used by the LP/MPS readers.
using System.Globalization;

namespace SoPlexSharp;

/// <summary>C library compatible parsing helpers.</summary>
public static class CParse
{
    /// <summary>C isspace()</summary>
    public static bool IsSpace(char c) => c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f' || c == '\r';

    /// <summary>C isdigit()</summary>
    public static bool IsDigit(char c) => c >= '0' && c <= '9';

    /// <summary>C atof(): parses the longest valid prefix (after leading whitespace), 0 if none.</summary>
    public static double Atof(string s) => Strtod(s, 0, out _);

    /// <summary>C atof() on a substring.</summary>
    public static double Atof(string s, int start) => Strtod(s, start, out _);

    /// <summary>
    /// C strtod(): parses a floating point number starting at <paramref name="start"/>; <paramref name="end"/> is the
    /// position after the parsed number (== start if no conversion could be performed).
    /// </summary>
    public static double Strtod(string s, int start, out int end)
    {
        int i = start;
        int n = s.Length;

        while (i < n && IsSpace(s[i]))
            i++;

        int numStart = i;
        bool neg = false;

        if (i < n && (s[i] == '+' || s[i] == '-'))
        {
            neg = s[i] == '-';
            i++;
        }

        // infinity / nan
        if (i < n && (s[i] == 'i' || s[i] == 'I'))
        {
            if (MatchCI(s, i, "infinity"))
            {
                end = i + 8;
                return neg ? double.NegativeInfinity : double.PositiveInfinity;
            }
            if (MatchCI(s, i, "inf"))
            {
                end = i + 3;
                return neg ? double.NegativeInfinity : double.PositiveInfinity;
            }
            end = start;
            return 0.0;
        }

        if (i < n && (s[i] == 'n' || s[i] == 'N'))
        {
            if (MatchCI(s, i, "nan"))
            {
                int j = i + 3;
                if (j < n && s[j] == '(')
                {
                    int k = j + 1;
                    while (k < n && (char.IsAsciiLetterOrDigit(s[k]) || s[k] == '_'))
                        k++;
                    if (k < n && s[k] == ')')
                        j = k + 1;
                }
                end = j;
                return neg ? -double.NaN : double.NaN;
            }
            end = start;
            return 0.0;
        }

        // hexadecimal
        if (i + 1 < n && s[i] == '0' && (s[i + 1] == 'x' || s[i + 1] == 'X'))
        {
            double hv = ParseHex(s, i + 2, out int hend, out bool any);
            if (any)
            {
                end = hend;
                return neg ? -hv : hv;
            }
            // "0x" without digits: parses "0"
            end = i + 1;
            return neg ? -0.0 : 0.0;
        }

        int mantStart = i;
        int digits = 0;

        while (i < n && IsDigit(s[i]))
        {
            i++;
            digits++;
        }

        if (i < n && s[i] == '.')
        {
            i++;
            while (i < n && IsDigit(s[i]))
            {
                i++;
                digits++;
            }
        }

        if (digits == 0)
        {
            end = start;
            return 0.0;
        }

        int mantEnd = i;

        // exponent
        if (i < n && (s[i] == 'e' || s[i] == 'E'))
        {
            int j = i + 1;
            if (j < n && (s[j] == '+' || s[j] == '-'))
                j++;
            if (j < n && IsDigit(s[j]))
            {
                while (j < n && IsDigit(s[j]))
                    j++;
                mantEnd = j;
            }
        }

        end = mantEnd;
        string num = s.Substring(mantStart, mantEnd - mantStart);
        double v = double.Parse(num, NumberStyles.AllowDecimalPoint | NumberStyles.AllowExponent, CultureInfo.InvariantCulture);
        _ = numStart;
        return neg ? -v : v;
    }

    private static bool MatchCI(string s, int i, string word)
    {
        if (i + word.Length > s.Length)
            return false;
        for (int k = 0; k < word.Length; k++)
            if (char.ToLowerInvariant(s[i + k]) != word[k])
                return false;
        return true;
    }

    private static int HexVal(char c)
    {
        if (c >= '0' && c <= '9') return c - '0';
        if (c >= 'a' && c <= 'f') return c - 'a' + 10;
        if (c >= 'A' && c <= 'F') return c - 'A' + 10;
        return -1;
    }

    private static double ParseHex(string s, int i, out int end, out bool any)
    {
        int n = s.Length;
        System.Numerics.BigInteger mant = System.Numerics.BigInteger.Zero;
        int exp2 = 0;
        any = false;
        while (i < n && HexVal(s[i]) >= 0)
        {
            mant = mant * 16 + HexVal(s[i]);
            any = true;
            i++;
        }
        if (i < n && s[i] == '.')
        {
            i++;
            while (i < n && HexVal(s[i]) >= 0)
            {
                mant = mant * 16 + HexVal(s[i]);
                exp2 -= 4;
                any = true;
                i++;
            }
        }
        if (!any)
        {
            end = i;
            return 0.0;
        }
        if (i < n && (s[i] == 'p' || s[i] == 'P'))
        {
            int j = i + 1;
            bool eneg = false;
            if (j < n && (s[j] == '+' || s[j] == '-'))
            {
                eneg = s[j] == '-';
                j++;
            }
            if (j < n && IsDigit(s[j]))
            {
                int e = 0;
                while (j < n && IsDigit(s[j]))
                {
                    if (e < 100000)
                        e = e * 10 + (s[j] - '0');
                    j++;
                }
                exp2 += eneg ? -e : e;
                i = j;
            }
        }
        end = i;
        // exact rational -> correctly rounded double
        Rational r = exp2 >= 0
            ? new Rational(mant * System.Numerics.BigInteger.Pow(2, exp2))
            : new Rational(mant, System.Numerics.BigInteger.Pow(2, -exp2));
        return (double)r;
    }

    /// <summary>C atoi(): parses an optional sign and digits after whitespace; 0 if none.</summary>
    public static int Atoi(string s)
    {
        int i = 0;
        while (i < s.Length && IsSpace(s[i]))
            i++;
        bool neg = false;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
        {
            neg = s[i] == '-';
            i++;
        }
        long v = 0;
        while (i < s.Length && IsDigit(s[i]))
        {
            v = v * 10 + (s[i] - '0');
            if (v > int.MaxValue + 1L)
                v = int.MaxValue + 1L;
            i++;
        }
        return (int)(neg ? -v : v);
    }

    /// <summary>C strtol() for bases 2..36: parses after whitespace an optional sign and digits of the base;
    /// returns 0 and <paramref name="end"/> == <paramref name="start"/> if there are no digits; clamps on overflow.</summary>
    public static long Strtol(string s, int start, int @base, out int end)
    {
        int i = start;
        while (i < s.Length && IsSpace(s[i]))
            i++;
        bool neg = false;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
        {
            neg = s[i] == '-';
            i++;
        }
        if (@base == 16 && i + 1 < s.Length && s[i] == '0' && (s[i + 1] == 'x' || s[i + 1] == 'X'))
            i += 2;
        int digitsStart = i;
        System.Numerics.BigInteger v = 0;
        while (i < s.Length)
        {
            char c = s[i];
            int d = c >= '0' && c <= '9' ? c - '0'
                : c >= 'a' && c <= 'z' ? c - 'a' + 10
                : c >= 'A' && c <= 'Z' ? c - 'A' + 10 : 99;
            if (d >= @base)
                break;
            v = v * @base + d;
            i++;
        }
        if (i == digitsStart)
        {
            end = start;
            return 0;
        }
        end = i;
        if (neg)
            v = -v;
        if (v > long.MaxValue)
            return long.MaxValue;
        if (v < long.MinValue)
            return long.MinValue;
        return (long)v;
    }

    /// <summary>C++ std::stoi(): like strtol with base 10, but throws if no conversion could be performed or the
    /// value is out of range.</summary>
    public static int Stoi(string s)
    {
        long v = Strtol(s, 0, 10, out int end);
        if (end == 0)
            throw new ArgumentException("stoi: no conversion", nameof(s));
        if (v > int.MaxValue || v < int.MinValue)
            throw new OverflowException("stoi: out of range");
        return (int)v;
    }

    /// <summary>C++ std::stoul(): like strtoul with base 10 (negative values wrap around), throws if no conversion
    /// could be performed.</summary>
    public static ulong Stoul(string s)
    {
        long v = Strtol(s, 0, 10, out int end);
        if (end == 0)
            throw new ArgumentException("stoul: no conversion", nameof(s));
        return unchecked((ulong)v);
    }

    /// <summary>C++ std::stod(): like strtod, but throws if no conversion could be performed.</summary>
    public static double Stod(string s)
    {
        double v = Strtod(s, 0, out int end);
        if (end == 0)
            throw new ArgumentException("stod: no conversion", nameof(s));
        return v;
    }
}
