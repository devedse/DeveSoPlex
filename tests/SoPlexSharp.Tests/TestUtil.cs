// Helpers shared by the tests.
using System.Text;
using SoPlexSharp;

namespace SoPlexSharp.Tests;

internal static class TestUtil
{
    public static string InstanceDir => Path.Combine(AppContext.BaseDirectory, "instances");

    public static string SettingsDir => Path.Combine(AppContext.BaseDirectory, "settings");

    public static string Instance(string name) => Path.Combine(InstanceDir, name);

    /// <summary>creates a SoPlex instance whose output goes to the returned buffer</summary>
    public static SoPlex CreateQuiet(out StringBuilder output)
    {
        output = new StringBuilder();
        var os = new OStream(new StringWriter(output));
        var sp = new SoPlex();

        foreach (SPxOut.Verbosity v in Enum.GetValues<SPxOut.Verbosity>())
            sp.spxout.SetStream(v, os);

        sp.SetIntParam(IntParam.Verbosity, 0);
        return sp;
    }

    /// <summary>runs an instance like the C++ ctest suite does: soplex --extsol=optval [--loadset=setting] file;
    /// returns the validation output</summary>
    public static string RunWithValidation(string file, string? settingsFile, string optval)
    {
        var sp = CreateQuiet(out StringBuilder output);

        if (settingsFile != null)
            Assert.True(sp.LoadSettingsFile(settingsFile), "settings file " + settingsFile);

        sp.SetIntParam(IntParam.Verbosity, 0);

        var validation = new Validation<double>();
        Assert.True(validation.UpdateExternalSolution(optval));

        // if the LP is parsed rationally and might be solved rationally, the CLI chooses automatic syncmode
        if (sp.GetIntParam(IntParam.ReadMode) == SoPlexConst.ReadModeRational
            && sp.GetIntParam(IntParam.SolveMode) != SoPlexConst.SolveModeReal)
            sp.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);

        var rownames = new NameSet();
        var colnames = new NameSet();
        Assert.True(sp.ReadFile(file, rownames, colnames), "reading " + file);

        sp.Optimize();
        validation.ValidateSolveReal(sp);
        sp.spxout.GetStream(SPxOut.Verbosity.Info1).Flush();

        return output.ToString();
    }
}
