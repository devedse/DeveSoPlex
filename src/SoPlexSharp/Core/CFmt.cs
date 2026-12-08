// C-compatible number formatting (printf semantics of glibc) used to reproduce SoPlex output exactly.
using System.Globalization;
using System.Numerics;
using System.Text;

namespace SoPlexSharp;

/// <summary>
/// printf-compatible formatting. Floating point conversions (%e, %f, %g) are exact and round half to even
/// on the exact binary value, exactly like glibc.
/// </summary>
public static class CFmt
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static readonly BigInteger[] Pow10Cache = BuildPow10(400);

    private static BigInteger[] BuildPow10(int n)
    {
        var a = new BigInteger[n];
        a[0] = BigInteger.One;
        for (int i = 1; i < n; i++)
            a[i] = a[i - 1] * 10;
        return a;
    }

    private static BigInteger Pow10(int n) => n < Pow10Cache.Length ? Pow10Cache[n] : BigInteger.Pow(10, n);

    /// <summary>Decomposes a finite, nonzero, positive double into an exact fraction num/den.</summary>
    private static void ToFraction(double x, out BigInteger num, out BigInteger den)
    {
        long bits = BitConverter.DoubleToInt64Bits(x);
        int exp = (int)((bits >> 52) & 0x7FF);
        long mant = bits & 0xFFFFFFFFFFFFFL;
        if (exp == 0)
            exp = 1;
        else
            mant |= 1L << 52;
        exp -= 1075;
        if (exp >= 0)
        {
            num = new BigInteger(mant) << exp;
            den = BigInteger.One;
        }
        else
        {
            num = new BigInteger(mant);
            den = BigInteger.One << -exp;
        }
    }

    /// <summary>round(num/den) with ties to even (num, den &gt;= 0).</summary>
    private static BigInteger RoundHalfEven(BigInteger num, BigInteger den)
    {
        BigInteger q = BigInteger.DivRem(num, den, out BigInteger r);
        int c = (r * 2).CompareTo(den);
        if (c > 0 || (c == 0 && !q.IsEven))
            q += 1;
        return q;
    }

    /// <summary>Exact digits for %e: returns digit string with precision+1 digits and decimal exponent.</summary>
    private static string ExpDigits(double ax, int precision, out int exp10)
    {
        ToFraction(ax, out BigInteger num, out BigInteger den);
        // estimate exponent
        int e = (int)Math.Floor(Math.Log10(ax));
        // correct estimate: want 10^e <= ax < 10^(e+1)
        for (;;)
        {
            int c = e >= 0 ? num.CompareTo(den * Pow10(e)) : (num * Pow10(-e)).CompareTo(den);
            if (c < 0) { e--; continue; }
            int c2 = e + 1 >= 0 ? num.CompareTo(den * Pow10(e + 1)) : (num * Pow10(-(e + 1))).CompareTo(den);
            if (c2 >= 0) { e++; continue; }
            break;
        }
        int shift = precision - e; // multiply by 10^shift
        BigInteger n2 = num, d2 = den;
        if (shift >= 0) n2 *= Pow10(shift); else d2 *= Pow10(-shift);
        BigInteger q = RoundHalfEven(n2, d2);
        string s = q.ToString(Inv);
        if (s.Length > precision + 1)
        {
            // rounding overflow (e.g. 9.99 -> 10.0)
            e++;
            s = s[..(precision + 1)];
        }
        exp10 = e;
        return s;
    }

    /// <summary>Exact digits for %f (integer value of round(ax * 10^precision)).</summary>
    private static string FixedDigits(double ax, int precision)
    {
        if (ax == 0.0)
            return new string('0', precision + 1);
        // fast path: integral values with small magnitude
        ToFraction(ax, out BigInteger num, out BigInteger den);
        BigInteger q = RoundHalfEven(num * Pow10(precision), den);
        string s = q.ToString(Inv);
        if (s.Length < precision + 1)
            s = new string('0', precision + 1 - s.Length) + s;
        return s;
    }

    private static bool HandleSpecial(double x, bool upper, StringBuilder sb, ref bool negative)
    {
        if (double.IsNaN(x))
        {
            negative = BitConverter.DoubleToInt64Bits(x) < 0;
            sb.Append(upper ? "NAN" : "nan");
            return true;
        }
        if (double.IsInfinity(x))
        {
            negative = x < 0;
            sb.Append(upper ? "INF" : "inf");
            return true;
        }
        return false;
    }

    /// <summary>%.{precision}e body (without sign/padding).</summary>
    private static void AppendE(StringBuilder sb, double ax, int precision, bool upper, bool alt)
    {
        int e;
        string digits;
        if (ax == 0.0)
        {
            digits = new string('0', precision + 1);
            e = 0;
        }
        else
            digits = ExpDigits(ax, precision, out e);
        sb.Append(digits[0]);
        if (precision > 0 || alt)
            sb.Append('.');
        sb.Append(digits, 1, precision);
        sb.Append(upper ? 'E' : 'e');
        sb.Append(e < 0 ? '-' : '+');
        int ae = Math.Abs(e);
        if (ae < 10)
            sb.Append('0');
        sb.Append(ae.ToString(Inv));
    }

    /// <summary>%.{precision}f body (without sign/padding).</summary>
    private static void AppendF(StringBuilder sb, double ax, int precision, bool alt)
    {
        string digits = FixedDigits(ax, precision);
        int intLen = digits.Length - precision;
        sb.Append(digits, 0, intLen);
        if (precision > 0 || alt)
            sb.Append('.');
        sb.Append(digits, intLen, precision);
    }

    /// <summary>%.{precision}g body (without sign/padding).</summary>
    private static void AppendG(StringBuilder sb, double ax, int precision, bool upper, bool alt)
    {
        int p = precision == 0 ? 1 : precision;
        int x;
        if (ax == 0.0)
            x = 0;
        else
            _ = ExpDigits(ax, p - 1, out x);

        int start = sb.Length;
        bool useExp = !(p > x && x >= -4);
        if (useExp)
            AppendE(sb, ax, p - 1, upper, alt);
        else
            AppendF(sb, ax, p - 1 - x, alt);

        if (!alt)
        {
            // remove trailing zeros of the fraction part
            int end = sb.Length;
            int expPos = -1;
            if (useExp)
            {
                for (int i = start; i < end; i++)
                    if (sb[i] == 'e' || sb[i] == 'E') { expPos = i; break; }
            }
            int fracEnd = expPos >= 0 ? expPos : end;
            int dot = -1;
            for (int i = start; i < fracEnd; i++)
                if (sb[i] == '.') { dot = i; break; }
            if (dot >= 0)
            {
                int k = fracEnd;
                while (k > dot + 1 && sb[k - 1] == '0')
                    k--;
                if (k == dot + 1)
                    k = dot;
                if (k < fracEnd)
                    sb.Remove(k, fracEnd - k);
            }
        }
    }

    /// <summary>Formats a double like printf with conversion <paramref name="conv"/> ('e','E','f','F','g','G').</summary>
    public static string FormatDouble(double x, char conv, int precision = 6, int width = 0,
        bool leftAlign = false, bool plus = false, bool space = false, bool alt = false, bool zeroPad = false)
    {
        var body = new StringBuilder(32);
        bool negative = false;
        bool upper = char.IsUpper(conv);
        bool special = HandleSpecial(x, upper, body, ref negative);
        if (!special)
        {
            negative = x < 0 || (x == 0 && double.IsNegative(x));
            double ax = Math.Abs(x);
            switch (char.ToLowerInvariant(conv))
            {
                case 'e': AppendE(body, ax, precision, upper, alt); break;
                case 'f': AppendF(body, ax, precision, alt); break;
                default: AppendG(body, ax, precision, upper, alt); break;
            }
        }
        string sign = negative ? "-" : plus ? "+" : space ? " " : "";
        return Pad(sign, body.ToString(), width, leftAlign, zeroPad && !special);
    }

    private static string Pad(string sign, string body, int width, bool left, bool zeroPad)
    {
        int len = sign.Length + body.Length;
        if (len >= width)
            return sign + body;
        if (left)
            return sign + body + new string(' ', width - len);
        if (zeroPad)
            return sign + new string('0', width - len) + body;
        return new string(' ', width - len) + sign + body;
    }

    /// <summary>%.{precision}g</summary>
    public static string G(double x, int precision = 6) => FormatDouble(x, 'g', precision);

    /// <summary>%.{precision}e</summary>
    public static string E(double x, int precision = 6) => FormatDouble(x, 'e', precision);

    /// <summary>%.{precision}f</summary>
    public static string F(double x, int precision = 6) => FormatDouble(x, 'f', precision);

    /// <summary>
    /// C sprintf. Supports flags "-+ #0", width/precision (including '*'), length modifiers (ignored) and the
    /// conversions d i u o x X c s e E f F g G p %.
    /// </summary>
    public static string Sprintf(string format, params object?[] args)
    {
        var sb = new StringBuilder(format.Length + 16);
        int ai = 0;
        int i = 0;
        while (i < format.Length)
        {
            char ch = format[i++];
            if (ch != '%')
            {
                sb.Append(ch);
                continue;
            }
            if (i < format.Length && format[i] == '%')
            {
                sb.Append('%');
                i++;
                continue;
            }

            bool left = false, plus = false, space = false, alt = false, zero = false;
            for (; i < format.Length; i++)
            {
                char f = format[i];
                if (f == '-') left = true;
                else if (f == '+') plus = true;
                else if (f == ' ') space = true;
                else if (f == '#') alt = true;
                else if (f == '0') zero = true;
                else break;
            }

            int width = 0;
            if (i < format.Length && format[i] == '*')
            {
                width = Convert.ToInt32(args[ai++], Inv);
                if (width < 0) { left = true; width = -width; }
                i++;
            }
            else
            {
                while (i < format.Length && char.IsAsciiDigit(format[i]))
                    width = width * 10 + (format[i++] - '0');
            }

            int precision = -1;
            if (i < format.Length && format[i] == '.')
            {
                i++;
                precision = 0;
                if (i < format.Length && format[i] == '*')
                {
                    precision = Convert.ToInt32(args[ai++], Inv);
                    i++;
                }
                else
                {
                    while (i < format.Length && char.IsAsciiDigit(format[i]))
                        precision = precision * 10 + (format[i++] - '0');
                }
            }

            // length modifiers
            while (i < format.Length && "hlLqjzt".IndexOf(format[i]) >= 0)
                i++;

            if (i >= format.Length)
                break;

            char conv = format[i++];
            object? arg = ai < args.Length ? args[ai++] : null;

            switch (conv)
            {
                case 'd':
                case 'i':
                {
                    long v = Convert.ToInt64(arg, Inv);
                    string digits = Math.Abs((decimal)v).ToString(Inv);
                    if (precision >= 0)
                    {
                        if (precision == 0 && v == 0) digits = "";
                        else if (digits.Length < precision) digits = new string('0', precision - digits.Length) + digits;
                    }
                    string sign = v < 0 ? "-" : plus ? "+" : space ? " " : "";
                    sb.Append(Pad(sign, digits, width, left, zero && precision < 0));
                    break;
                }
                case 'u':
                case 'o':
                case 'x':
                case 'X':
                {
                    ulong v = arg switch
                    {
                        int iv => unchecked((uint)iv),
                        long lv => unchecked((ulong)lv),
                        uint uv => uv,
                        ulong ulv => ulv,
                        _ => Convert.ToUInt64(arg, Inv),
                    };
                    string digits = conv switch
                    {
                        'u' => v.ToString(Inv),
                        'o' => Convert.ToString(unchecked((long)v), 8),
                        'x' => v.ToString("x", Inv),
                        _ => v.ToString("X", Inv),
                    };
                    if (precision >= 0 && digits.Length < precision)
                        digits = new string('0', precision - digits.Length) + digits;
                    string prefix = alt && v != 0 ? (conv == 'x' ? "0x" : conv == 'X' ? "0X" : conv == 'o' ? "0" : "") : "";
                    sb.Append(Pad(prefix, digits, width, left, zero && precision < 0));
                    break;
                }
                case 'c':
                {
                    string s = arg is char c ? c.ToString() : ((char)Convert.ToInt32(arg, Inv)).ToString();
                    sb.Append(Pad("", s, width, left, false));
                    break;
                }
                case 's':
                {
                    string s = arg?.ToString() ?? "(null)";
                    if (precision >= 0 && s.Length > precision)
                        s = s[..precision];
                    sb.Append(Pad("", s, width, left, false));
                    break;
                }
                case 'e':
                case 'E':
                case 'f':
                case 'F':
                case 'g':
                case 'G':
                {
                    double v = arg is Rational r ? (double)r : Convert.ToDouble(arg, Inv);
                    sb.Append(FormatDouble(v, conv, precision < 0 ? 6 : precision, width, left, plus, space, alt, zero));
                    break;
                }
                case 'p':
                    sb.Append(Pad("", "0x" + (arg?.GetHashCode() ?? 0).ToString("x", Inv), width, left, false));
                    break;
                default:
                    sb.Append('%').Append(conv);
                    break;
            }
        }
        return sb.ToString();
    }
}
