// Enumerations of spxbasis.h and spxsolver.h (SoPlex 9.0.0), top-level in C#.
// Copyright (c) 1996-2026 ZIB, Apache License 2.0.
namespace SoPlexSharp;

/// <summary>Basis status (C++ SPxBasisBase::SPxStatus).</summary>
public enum SPxBasisStatus
{
    /// <summary>No Problem has been loaded to the basis.</summary>
    NoProblem = -2,
    /// <summary>Basis is singular.</summary>
    Singular = -1,
    /// <summary>Basis is not known to be dual nor primal feasible.</summary>
    Regular = 0,
    /// <summary>Basis is dual feasible.</summary>
    Dual = 1,
    /// <summary>Basis is primal feasible.</summary>
    Primal = 2,
    /// <summary>Basis is optimal, i.e. dual and primal feasible.</summary>
    Optimal = 3,
    /// <summary>LP has been proven to be primal unbounded.</summary>
    Unbounded = 4,
    /// <summary>LP has been proven to be primal infeasible.</summary>
    Infeasible = 5,
}

/// <summary>Status of a variable (C++ SPxBasisBase::Desc::Status).</summary>
public enum DescStatus
{
    /// <summary>primal variable is set to its lower bound</summary>
    POnLower = -4,
    /// <summary>primal variable is set to its upper bound</summary>
    POnUpper = -2,
    /// <summary>primal variable is left free, but unset</summary>
    PFree = -1,
    /// <summary>primal variable is fixed to both bounds</summary>
    PFixed = POnUpper + POnLower,
    /// <summary>dual variable is left free, but unset</summary>
    DFree = 1,
    /// <summary>dual variable is set to its upper bound</summary>
    DOnUpper = 2,
    /// <summary>dual variable is set to its lower bound</summary>
    DOnLower = 4,
    /// <summary>dual variable has two bounds</summary>
    DOnBoth = DOnLower + DOnUpper,
    /// <summary>primal or dual variable is undefined</summary>
    DUndefined = 8,
}

/// <summary>LP basis representation (C++ SPxSolverBase::Representation).</summary>
public enum Representation
{
    /// <summary>rowwise representation.</summary>
    Row = -1,
    /// <summary>columnwise representation.</summary>
    Column = 1,
}

/// <summary>Algorithmic type (C++ SPxSolverBase::Type).</summary>
public enum SimplexType
{
    /// <summary>Entering Simplex.</summary>
    Enter = -1,
    /// <summary>Leaving Simplex.</summary>
    Leave = 1,
}

/// <summary>Pricing type (C++ SPxSolverBase::Pricing).</summary>
public enum Pricing
{
    /// <summary>Full pricing.</summary>
    Full,
    /// <summary>Partial pricing.</summary>
    Partial,
}

/// <summary>Variable status (C++ SPxSolverBase::VarStatus).</summary>
public enum VarStatus
{
    /// <summary>variable set to its upper bound.</summary>
    OnUpper,
    /// <summary>variable set to its lower bound.</summary>
    OnLower,
    /// <summary>variable fixed to identical bounds.</summary>
    Fixed,
    /// <summary>free variable fixed to zero.</summary>
    Zero,
    /// <summary>variable is basic.</summary>
    Basic,
    /// <summary>nothing known about basis status (possibly due to a singular basis in transformed problem)</summary>
    Undefined,
}

/// <summary>Solver status (C++ SPxSolverBase::Status).</summary>
public enum SPxSolverStatus
{
    /// <summary>an error occurred.</summary>
    Error = -15,
    /// <summary>No ratiotester loaded</summary>
    NoRatioTester = -14,
    /// <summary>No pricer loaded</summary>
    NoPricer = -13,
    /// <summary>No linear solver loaded</summary>
    NoSolver = -12,
    /// <summary>not initialised error</summary>
    NotInit = -11,
    /// <summary>solve() aborted due to detection of cycling.</summary>
    AbortCycling = -8,
    /// <summary>solve() aborted due to time limit.</summary>
    AbortTime = -7,
    /// <summary>solve() aborted due to iteration limit.</summary>
    AbortIter = -6,
    /// <summary>solve() aborted due to objective limit.</summary>
    AbortValue = -5,
    /// <summary>Basis is singular, numerical troubles?</summary>
    Singular = -4,
    /// <summary>No Problem has been loaded.</summary>
    NoProblem = -3,
    /// <summary>LP has a usable Basis (maybe LP is changed).</summary>
    Regular = -2,
    /// <summary>algorithm is running</summary>
    Running = -1,
    /// <summary>nothing known on loaded problem.</summary>
    Unknown = 0,
    /// <summary>LP has been solved to optimality.</summary>
    Optimal = 1,
    /// <summary>LP has been proven to be primal unbounded.</summary>
    Unbounded = 2,
    /// <summary>LP has been proven to be primal infeasible.</summary>
    Infeasible = 3,
    /// <summary>LP is primal infeasible or unbounded.</summary>
    INForUNBD = 4,
    /// <summary>LP has beed solved to optimality but unscaled solution contains violations.</summary>
    OptimalUnscaledViolations = 5,
}

/// <summary>objective for solution polishing (C++ SPxSolverBase::SolutionPolish).</summary>
public enum SolutionPolish
{
    /// <summary>don't perform modifications on optimal basis</summary>
    Off,
    /// <summary>maximize number of basic slack variables, i.e. more variables on bounds</summary>
    Integrality,
    /// <summary>minimize number of basic slack variables, i.e. more variables between bounds</summary>
    Fractionality,
}

/// <summary>Violation type used by pricers (C++ SPxPricer::ViolationType).</summary>
public enum ViolationType
{
    NotViolated = 0,
    Violated = 1,
    ViolatedAndChecked = 2,
}

/// <summary>String helpers for the solver enums (C++ operator&lt;&lt;).</summary>
public static class SolverEnumText
{
    public static string ToText(this SPxBasisStatus status) => status switch
    {
        SPxBasisStatus.NoProblem => "NO_PROBLEM",
        SPxBasisStatus.Singular => "SINGULAR",
        SPxBasisStatus.Regular => "REGULAR",
        SPxBasisStatus.Dual => "DUAL",
        SPxBasisStatus.Primal => "PRIMAL",
        SPxBasisStatus.Optimal => "OPTIMAL",
        SPxBasisStatus.Unbounded => "UNBOUNDED",
        SPxBasisStatus.Infeasible => "INFEASIBLE",
        _ => "?other?",
    };

    public static char ToChar(this DescStatus stat) => stat switch
    {
        DescStatus.POnLower => 'L',
        DescStatus.POnUpper => 'U',
        DescStatus.PFree => 'F',
        DescStatus.PFixed => 'X',
        DescStatus.DFree => 'f',
        DescStatus.DOnUpper => 'u',
        DescStatus.DOnLower => 'l',
        DescStatus.DOnBoth => 'x',
        DescStatus.DUndefined => '.',
        _ => throw new SPxInternalCodeException("XSPXDE01 This should never happen."),
    };

    public static string ToText(this VarStatus status) => status switch
    {
        VarStatus.Basic => "BASIC",
        VarStatus.Fixed => "FIXED",
        VarStatus.OnLower => "ON_LOWER",
        VarStatus.OnUpper => "ON_UPPER",
        VarStatus.Zero => "ZERO",
        VarStatus.Undefined => "UNDEFINED",
        _ => "?invalid?",
    };

    public static string ToText(this SPxSolverStatus status) => status switch
    {
        SPxSolverStatus.Error => "ERROR",
        SPxSolverStatus.NoRatioTester => "NO_RATIOTESTER",
        SPxSolverStatus.NoPricer => "NO_PRICER",
        SPxSolverStatus.NoSolver => "NO_SOLVER",
        SPxSolverStatus.NotInit => "NOT_INIT",
        SPxSolverStatus.AbortCycling => "ABORT_CYCLING",
        SPxSolverStatus.AbortTime => "ABORT_TIME",
        SPxSolverStatus.AbortIter => "ABORT_ITER",
        SPxSolverStatus.AbortValue => "ABORT_VALUE",
        SPxSolverStatus.Singular => "SINGULAR",
        SPxSolverStatus.NoProblem => "NO_PROBLEM",
        SPxSolverStatus.Regular => "REGULAR",
        SPxSolverStatus.Running => "RUNNING",
        SPxSolverStatus.Unknown => "UNKNOWN",
        SPxSolverStatus.Optimal => "OPTIMAL",
        SPxSolverStatus.Unbounded => "UNBOUNDED",
        SPxSolverStatus.Infeasible => "INFEASIBLE",
        _ => "?other?",
    };

    public static string ToText(this SimplexType t) => t switch
    {
        SimplexType.Enter => "ENTER",
        SimplexType.Leave => "LEAVE",
        _ => "?other?",
    };

    public static string ToText(this Representation r) => r switch
    {
        Representation.Row => "ROW",
        Representation.Column => "COLUMN",
        _ => "?other?",
    };
}
