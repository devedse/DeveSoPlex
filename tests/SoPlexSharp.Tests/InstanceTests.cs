// Port of the instance test suite of SoPlex (check/CMakeLists.txt): every instance is solved with every settings
// file and validated against the known optimal objective value ("Validation : Success").
namespace SoPlexSharp.Tests;

public abstract class InstanceTestBase
{
    public static readonly (string Name, string OptVal)[] SuccessInstances =
    [
        ("adlittle", "0.22549496316238038228101176621492e6"),
        ("afiro", "-0.46475314285714285714285714285714e3"),
        ("agg", "-0.35991767286576506712640824319636e8"),
        ("beaconfd", "0.335924858072e5"),
        ("blend", "-0.30812149845828220173774356124984e2"),
        ("bore3d", "0.13730803942084927215581987251301e4"),
        ("brandy", "0.15185098964881283835426751550618e4"),
        ("capri", "0.26900129137681610087717280693754e4"),
        ("etamacro", "-0.7557152333749133350792583667773e3"),
        ("finnis", "0.17279106559561159432297900375543e6"),
        ("grow7", "-0.47787811814711502616766956242865e8"),
        ("israel", "-0.89664482186304572966200464196045e6"),
        ("kb2", "-0.17499001299062057129526866493726e4"),
        ("lotfi", "-0.2526470606188e2"),
        ("recipe", "-0.266616e3"),
        ("sc105", "-0.52202061211707248062628010857689e2"),
        ("sc205", "-0.52202061211707248062628010857689e2"),
        ("sc50a", "-0.64575077058564509026860413914575e2"),
        ("sc50b", "-0.7e2"),
        ("scagr25", "-0.14753433060768523167790925075974e8"),
        ("scagr7", "-0.2331389824330984e7"),
        ("scfxm1", "0.18416759028348943683579089143655e5"),
        ("scorpion", "0.18781248227381066296479411763586e4"),
        ("scrs8", "0.90429695380079143579923107948844e3"),
        ("scsd1", "0.86666666743333647292533502995263e1"),
        ("seba", "0.157116e5"),
        ("share1b", "-0.7658931857918568112797274346007e5"),
        ("bgetam", "+infinity"),
        ("box1", "+infinity"),
        ("ex72a", "+infinity"),
        ("forest6", "+infinity"),
        ("galenet", "+infinity"),
        ("gams10am", "+infinity"),
        ("klein1", "+infinity"),
        ("refinery", "+infinity"),
        ("woodinfe", "+infinity"),
        ("gas11", "-infinity"),
    ];

    public static readonly (string Name, string OptVal)[] LpInstances =
    [
        ("afiro", "-0.46475314285714285714285714285714e3"),
        ("scagr25", "-0.14753433060768523167790925075974e8"),
    ];

    public static TheoryData<string, string, string> Cases()
    {
        var data = new TheoryData<string, string, string>();

        foreach (var (name, optval) in SuccessInstances)
            data.Add(name, "mps", optval);

        foreach (var (name, optval) in LpInstances)
            data.Add(name, "lp", optval);

        return data;
    }

    /// <summary>settings file name without extension; null for the default settings</summary>
    protected abstract string? Setting { get; }

    /// <summary>instance/setting combinations that fail in C++ SoPlex without MPFR as well (there, the exact solve
    /// needs precision boosting to recover from numerical troubles; the C++ suite runs "exact" only with MPFR)</summary>
    private static readonly HashSet<(string, string?)> ExpectedFailures = [("gams10am", "exact")];

    protected void Run(string name, string ending, string optval)
    {
        string? settingsFile = Setting == null ? null : Path.Combine(TestUtil.SettingsDir, Setting + ".set");
        string output = TestUtil.RunWithValidation(TestUtil.Instance(name + "." + ending), settingsFile, optval);

        if (ExpectedFailures.Contains((name, Setting)))
            Assert.Contains("Validation          : Fail", output);
        else
            Assert.Contains("Validation          : Success", output);
    }
}

public class InstanceTestsDefault : InstanceTestBase
{
    protected override string? Setting => null;

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsDefaultCol : InstanceTestBase
{
    protected override string? Setting => "default-col";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsDefaultRow : InstanceTestBase
{
    protected override string? Setting => "default-row";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsDevex : InstanceTestBase
{
    protected override string? Setting => "devex";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsInternalSimplifier : InstanceTestBase
{
    protected override string? Setting => "internalsimplifier";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsPapiloSimplifier : InstanceTestBase
{
    // PaPILO is not available: as in a C++ build without PaPILO the parameter is rejected and the internal
    // simplifier is used
    protected override string? Setting => "papilosimplifier";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsPolish1 : InstanceTestBase
{
    protected override string? Setting => "polish1";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsPolish2 : InstanceTestBase
{
    protected override string? Setting => "polish2";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsSteep : InstanceTestBase
{
    protected override string? Setting => "steep";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}

public class InstanceTestsExact : InstanceTestBase
{
    protected override string? Setting => "exact";

    [Theory, MemberData(nameof(Cases))]
    public void Solve(string name, string ending, string optval) => Run(name, ending, optval);
}
