// Port of timer.h, notimer.h, usertimer.h/.cpp, wallclocktimer.h/.cpp, timerfactory.h (SoPlex 9.0.0).
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
using System.Diagnostics;

using System.Runtime.InteropServices;

namespace SoPlexSharp;

/// <summary>Wrapper for the system time query methods (abstract stopwatch).</summary>
public abstract class Timer
{
    /// <summary>types of timers</summary>
    public enum TimerType
    {
        /// <summary>no timer</summary>
        Off = 0,
        /// <summary>user time</summary>
        UserTime = 1,
        /// <summary>wallclock time</summary>
        WallclockTime = 2,
    }

    protected enum TimerStatus
    {
        Reset,
        Stopped,
        Running,
    }

    protected TimerStatus _status = TimerStatus.Reset;

    /// <summary>initialize timer, set timing accounts to zero.</summary>
    public abstract void Reset();

    /// <summary>start timer, resume accounting user, system and real time.</summary>
    public abstract void Start();

    /// <summary>stop timer, return accounted user time.</summary>
    public abstract double Stop();

    /// <summary>return type of timer</summary>
    public abstract TimerType Type { get; }

    /// <summary>return accounted time (updates the last time).</summary>
    public abstract double Time();

    /// <summary>return last accounted time without rechecking the clock</summary>
    public abstract double LastTime();

    /// <summary>Copies state of another timer of the same type.</summary>
    public abstract Timer Clone();
}

/// <summary>Dummy timer that does not measure anything.</summary>
public sealed class NoTimer : Timer
{
    public override void Reset() { }
    public override void Start() { }
    public override double Stop() => 0.0;
    public override TimerType Type => TimerType.Off;
    public override double Time() => 0.0;
    public override double LastTime() => 0.0;
    public override Timer Clone() => new NoTimer();
}

/// <summary>Measures user (CPU) time of the process.</summary>
public sealed class UserTimer : Timer
{
    private long _uAccount; // ticks (100ns)
    private long _uTicks;
    private double _lasttime;

    private static double Ticks2Sec(long ticks) => ticks / (double)TimeSpan.TicksPerSecond;

    private void UpdateTicks() => _uTicks = ProcessUserTime.Ticks();

    public override void Reset()
    {
        _status = TimerStatus.Reset;
        _uAccount = 0;
        _lasttime = 0.0;
    }

    public override void Start()
    {
        if (_status != TimerStatus.Running)
        {
            UpdateTicks();
            _uAccount -= _uTicks;
            _status = TimerStatus.Running;
        }
        _lasttime = 0;
    }

    public override double Stop()
    {
        if (_status == TimerStatus.Running)
        {
            UpdateTicks();
            _uAccount += _uTicks;
            _status = TimerStatus.Stopped;
        }
        return Ticks2Sec(_uAccount);
    }

    public override TimerType Type => TimerType.UserTime;

    public override double Time()
    {
        if (_status == TimerStatus.Running)
        {
            UpdateTicks();
            _lasttime = Ticks2Sec(_uTicks + _uAccount);
        }
        else
        {
            _lasttime = Ticks2Sec(_uAccount);
        }
        return _lasttime;
    }

    public override double LastTime() => _lasttime;

    public override Timer Clone() => (UserTimer)MemberwiseClone();
}

/// <summary>Measures wallclock (real) time.</summary>
public sealed class WallclockTimer : Timer
{
    private long _account; // Stopwatch ticks
    private double _lasttime;

    private static double Ticks2Sec(long ticks) => ticks / (double)Stopwatch.Frequency;

    public override void Reset()
    {
        _status = TimerStatus.Reset;
        _account = 0;
        _lasttime = 0.0;
    }

    public override void Start()
    {
        if (_status != TimerStatus.Running)
        {
            _account -= Stopwatch.GetTimestamp();
            _status = TimerStatus.Running;
        }
        _lasttime = 0.0;
    }

    public override double Stop()
    {
        if (_status == TimerStatus.Running)
        {
            _account += Stopwatch.GetTimestamp();
            _status = TimerStatus.Stopped;
            _lasttime = Ticks2Sec(_account);
        }
        return _lasttime;
    }

    public override TimerType Type => TimerType.WallclockTime;

    public override double Time()
    {
        if (_status == TimerStatus.Running)
            _lasttime = Ticks2Sec(_account + Stopwatch.GetTimestamp());
        return _lasttime;
    }

    public override double LastTime() => _lasttime;

    public override Timer Clone() => (WallclockTimer)MemberwiseClone();
}

/// <summary>Class to create new timers and to switch types of existing ones.</summary>
public static class TimerFactory
{
    /// <summary>create timers and allocate memory for them</summary>
    public static Timer CreateTimer(Timer.TimerType ttype) => ttype switch
    {
        Timer.TimerType.Off => new NoTimer(),
        Timer.TimerType.UserTime => new UserTimer(),
        Timer.TimerType.WallclockTime => new WallclockTimer(),
        _ => throw new ArgumentOutOfRangeException(nameof(ttype), "wrong timer specified"),
    };

    /// <summary>switch the type of an existing timer</summary>
    public static Timer SwitchTimer(Timer timer, Timer.TimerType ttype)
        => ttype != timer.Type ? CreateTimer(ttype) : timer;
}

/// <summary>Fast access to the user CPU time (C++ UserTimer uses times()). On Linux this calls
/// getrusage(RUSAGE_THREAD) directly: the solver runs on the calling thread and every timer start/stop pair lies
/// within one synchronous call, so the thread's user time equals the process user time spent in SoPlex (without
/// the runtime's background threads); it is about four times cheaper than RUSAGE_SELF in a multi-threaded process
/// and much cheaper than Environment.CpuUsage, which is used on other platforms.</summary>
internal static partial class ProcessUserTime
{
    private const int RusageThread = 1;

    [StructLayout(LayoutKind.Sequential)]
    private unsafe struct RUsage
    {
        public long UtimeSec;
        public long UtimeUsec;
        public fixed long Rest[30]; // remaining fields of struct rusage (144 bytes in total on Linux x64)
    }

    [LibraryImport("libc", EntryPoint = "getrusage")]
    private static partial int GetRUsage(int who, out RUsage usage);

    private static readonly bool s_useRusage = OperatingSystem.IsLinux() && Environment.Is64BitProcess;

    /// <summary>user CPU time in TimeSpan ticks (100 ns)</summary>
    public static long Ticks()
    {
        if (s_useRusage)
        {
            try
            {
                if (GetRUsage(RusageThread, out RUsage usage) == 0)
                    return usage.UtimeSec * TimeSpan.TicksPerSecond + usage.UtimeUsec * 10;
            }
            catch (Exception e) when (e is DllNotFoundException or EntryPointNotFoundException)
            {
                // fall through
            }
        }

        return Environment.CpuUsage.UserTime.Ticks;
    }
}
