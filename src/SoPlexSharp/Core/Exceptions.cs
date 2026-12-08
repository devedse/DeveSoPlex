// Port of exceptions.h (SoPlex 9.0.0). Copyright (c) 1996-2026 ZIB, Apache License 2.0.
namespace SoPlexSharp;

/// <summary>Exception base class (SPxException).</summary>
public class SPxException : Exception
{
    public SPxException() : this("") { }
    public SPxException(string message) : base(message) { }
    public SPxException(string message, Exception inner) : base(message, inner) { }

    /// <summary>Returns the exception message (C++ <c>what()</c>).</summary>
    public string What() => Message;
}

/// <summary>Exception class for out of memory exceptions.</summary>
public class SPxMemoryException : SPxException
{
    public SPxMemoryException() { }
    public SPxMemoryException(string message) : base(message) { }
    public SPxMemoryException(string message, Exception inner) : base(message, inner) { }
}

/// <summary>Exception class for status exceptions during the computations.</summary>
public class SPxStatusException : SPxException
{
    public SPxStatusException() { }
    public SPxStatusException(string message) : base(message) { }
    public SPxStatusException(string message, Exception inner) : base(message, inner) { }
}

/// <summary>Exception class for things that should NEVER happen.</summary>
public class SPxInternalCodeException : SPxException
{
    public SPxInternalCodeException() { }
    public SPxInternalCodeException(string message) : base(message) { }
    public SPxInternalCodeException(string message, Exception inner) : base(message, inner) { }
}

/// <summary>Exception class for incorrect usage of interface methods.</summary>
public class SPxInterfaceException : SPxException
{
    public SPxInterfaceException() { }
    public SPxInterfaceException(string message) : base(message) { }
    public SPxInterfaceException(string message, Exception inner) : base(message, inner) { }
}
