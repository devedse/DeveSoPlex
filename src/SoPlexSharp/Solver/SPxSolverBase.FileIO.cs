// Port of spxfileio.hpp and spxwritestate.hpp (SoPlex 9.0.0): basis file I/O and state dump.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.

namespace SoPlexSharp;

public partial class SPxSolverBase<R>
{
    /// <summary>Read basis from <paramref name="filename"/> in MPS format.</summary>
    public virtual bool ReadBasisFile(string filename, NameSet? rowNames, NameSet? colNames)
    {
        using TextReader? file = SpxFileIO.OpenRead(filename);

        if (file == null)
            return false;

        return _basis.ReadBasis(file, rowNames, colNames);
    }

    /// <summary>Write basis to <paramref name="filename"/> in MPS format.</summary>
    public virtual bool WriteBasisFile(string filename, NameSet? rowNames, NameSet? colNames, bool cpxFormat = true)
    {
        StreamWriter writer;

        try
        {
            writer = new StreamWriter(filename);
        }
        catch (Exception)
        {
            return false;
        }

        using (writer)
        {
            var os = new OStream(writer);
            // C++ passes no cpxFormat here (default false)
            _basis.WriteBasis(os, rowNames, colNames);
            os.Flush();
        }

        return true;
    }

    /// <summary>
    /// Write LP, basis and parameter settings of the LP solver to files (filename.set, filename.mps,
    /// filename.bas).
    /// </summary>
    public virtual bool WriteState(string filename, NameSet? rowNames = null, NameSet? colNames = null,
        bool cpxFormat = false, bool writeZeroObjective = false)
    {
        string ofname;

        // write parameter settings
        ofname = filename + ".set";

        StreamWriter setWriter;

        try
        {
            setWriter = new StreamWriter(ofname);
        }
        catch (Exception)
        {
            return false;
        }

        using (setWriter)
        {
            var ofs = new OStream(setWriter);

            ofs.Write("# SoPlex version ").Write(Spx.Version / 100)
                .Write(".").Write((Spx.Version / 10) % 10)
                .Write(".").Write(Spx.Version % 10).Endl().Endl();
            ofs.Write("# run SoPlex as follows:").Endl();
            ofs.Write("# bin/soplex --loadset=spxcheck.set --readbas=spxcheck.bas spxcheck.mps\n").Endl();
            ofs.Write("int:representation = ").Write(Rep == Representation.Column ? "1" : "2").Endl();
            ofs.Write("int:factor_update_max = ").Write(_basis.GetMaxUpdates()).Endl();
            ofs.Write("int:pricer = ");

            switch (_thepricer!.GetName())
            {
                case "Auto":
                    ofs.Write(" 0").Endl();
                    break;
                case "Dantzig":
                    ofs.Write("1").Endl();
                    break;
                case "ParMult":
                    ofs.Write("2").Endl();
                    break;
                case "Devex":
                    ofs.Write("3").Endl();
                    break;
                case "Steep":
                    ofs.Write("4").Endl();
                    break;
                case "SteepEx":
                    ofs.Write("5").Endl();
                    break;
            }

            ofs.Write("int:ratiotester = ");

            switch (_theratiotester!.GetName())
            {
                case "Default":
                    ofs.Write("0").Endl();
                    break;
                case "Harris":
                    ofs.Write("1").Endl();
                    break;
                case "Fast":
                    ofs.Write("2").Endl();
                    break;
                case "Bound Flipping":
                    ofs.Write("3").Endl();
                    break;
            }

            ofs.Write("real:feastol = ").Write(_tolerances!.FloatingPointFeastol).Endl();
            ofs.Write("real:opttol = ").Write(_tolerances.FloatingPointOpttol).Endl();
            ofs.Write("real:epsilon_zero = ").Write(Epsilon()).Endl();
            ofs.Write("real:infty = ").Write(Spx.Infinity).Endl();
            ofs.Write("uint:random_seed = ").Write(Random.Seed).Endl();
            ofs.Flush();
        }

        // write LP
        ofname = filename + ".mps";

        StreamWriter mpsWriter;

        try
        {
            mpsWriter = new StreamWriter(ofname);
        }
        catch (Exception)
        {
            return false;
        }

        using (mpsWriter)
        {
            var os = new OStream(mpsWriter);
            WriteMPS(os, rowNames, colNames, null, writeZeroObjective);
            os.Flush();
        }

        // write basis
        ofname = filename + ".bas";
        return WriteBasisFile(ofname, rowNames, colNames, cpxFormat);
    }
}
