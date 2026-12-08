using System.Text;

namespace SoPlexSharp.Tests;

/// <summary>std::ostream / printf emulation used to reproduce the output of the C++ code exactly</summary>
public class FormatTests
{
    private static string Out(Action<OStream> write)
    {
        var sb = new StringBuilder();
        var os = OStream.ForString(sb);
        write(os);
        os.Flush();
        return sb.ToString();
    }

    [Fact]
    public void FloatFieldsAndPrecision()
    {
        Assert.Equal("0.1", Out(os => os.Write(0.1)));
        Assert.Equal("1e+100", Out(os => os.Write(1e100)));
        Assert.Equal("3.14", Out(os => os.Fixed().SetPrecision(2).Write(3.14159)));
        Assert.Equal("-4.647531428571429e+02", Out(os => os.Scientific().SetPrecision(15).Write(-464.7531428571429)));
        Assert.Equal("+1.0e-16", Out(os => { os.ShowPos = true; os.Scientific().SetPrecision(1).Write(1e-16); }));
    }

    [Fact]
    public void WidthAndAdjustment()
    {
        Assert.Equal("   42", Out(os => os.SetW(5).Write(42)));
        Assert.Equal("42   |", Out(os => os.Left().SetW(5).Write(42).Write("|")));
        Assert.Equal("x       7", Out(os => os.Left().SetW(8).Write("x").Write(7)));
    }

    [Theory]
    [InlineData("%d", 42, "42")]
    [InlineData("%.3f", 2.0, "2.000")]
    [InlineData("%g", 1e-5, "1e-05")]
    [InlineData("%.15e", 0.5, "5.000000000000000e-01")]
    public void Sprintf(string format, object value, string expected) => Assert.Equal(expected, CFmt.Sprintf(format, value));

    [Fact]
    public void ParsesLikeC()
    {
        Assert.Equal(1e-6, CParse.Atof("1e-6abc"));
        Assert.Equal(12, CParse.Atoi("  12x"));
        Assert.Equal(1, CParse.Strtol("1", 0, 4, out _));
        Assert.Equal(0, CParse.Strtol("yes", 0, 5, out int end));
        Assert.Equal(0, end);
    }
}
