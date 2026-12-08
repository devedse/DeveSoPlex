// Port of spxfileio.h (SoPlex 9.0.0): file input with transparent gzip support (zstr::ifstream in C++).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.IO.Compression;
using System.Text;

namespace SoPlexSharp;

/// <summary>File helpers: open (possibly gzipped) text files for reading.</summary>
public static class SpxFileIO
{
    /// <summary>Opens a text file for reading; gzip compressed files are decompressed transparently. Null on failure.</summary>
    public static TextReader? OpenRead(string filename)
    {
        FileStream fs;
        try
        {
            fs = new FileStream(filename, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 16);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
        {
            return null;
        }

        int b1 = fs.ReadByte();
        int b2 = fs.ReadByte();
        fs.Position = 0;

        Stream s = fs;
        if (b1 == 0x1f && b2 == 0x8b)
            s = new BufferedStream(new GZipStream(fs, CompressionMode.Decompress), 1 << 16);

        // Latin1 maps bytes 1:1 to chars, like C++ char streams
        return new StreamReader(s, Encoding.Latin1, false, 1 << 16);
    }

    /// <summary>Opens a text file for writing (ASCII/Latin1, like C++ std::ofstream).</summary>
    public static StreamWriter? OpenWrite(string filename)
    {
        try
        {
            return new StreamWriter(filename, false, Encoding.Latin1, 1 << 16);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
        {
            return null;
        }
    }
}
