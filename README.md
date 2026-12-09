# DeveSoPlex

A complete C# (.NET 10) port of [SoPlex 9.0.0](https://soplex.zib.de), the Sequential object-oriented simPlex
linear programming solver of the Zuse Institute Berlin (ZIB). The library is published on NuGet as `DeveSoPlex`
(namespace `SoPlexSharp`); the command line tool `soplex` is attached to the GitHub releases for Linux (x64, arm64)
and Windows (x64).

This is an unofficial port; it is not affiliated with or endorsed by ZIB. For the original SoPlex, see
[soplex.zib.de](https://soplex.zib.de).

## What SoPlex does

SoPlex solves **linear programs (LPs)**: given a goal and a set of limits, it finds the best possible decision. A
typical example: *"I have trucks, warehouses and shops. Each route has a cost, each warehouse holds a limited amount,
each shop needs a certain amount delivered. Which deliveries minimize the total cost?"* Written down as an LP (for
example an `.mps` or `.lp` file), SoPlex returns the optimal plan, or proves that no valid plan exists or that the
cost can be lowered without limit. This kind of problem sits inside planning, scheduling, logistics and finance
tools, and SoPlex is also the LP engine inside the SCIP optimization suite.

SoPlex has two modes:

* **Normal mode** computes with ordinary floating-point numbers (`double`). It is fast, and the answers carry tiny
  rounding errors (4.9999999999 instead of 5).
* **Exact mode** returns exact fractions (e.g. −406659/875) that are guaranteed correct. This is used in research and
  verification, where "almost right" is not good enough.

The port is a 1:1 algorithmic translation: for floating-point solves it performs exactly the same pivots as the C++
library and produces bit-identical solutions, and for exact rational solves it performs the same iterative
refinements and returns the same rational solutions. It contains

* the primal and dual simplex method (row and column representation, entering and leaving algorithm),
* all pricers (auto, Dantzig, partial multiple, Devex, quick steepest edge, steepest edge),
  all ratio testers (textbook, Harris, fast, bound flipping) and crash basis starters,
* the sparse LU factorization with Forest-Tomlin updates,
* all scalers (equilibrium, geometric, least squares) and the internal presolver (`SPxMainSM`),
* the SoPlex API (LP modification, solution and basis queries, basis inverse access, parameters,
  settings files, LP/MPS/basis file IO),
* exact rational LP solving by iterative refinement with rational LU factorization and rational
  reconstruction (`System.Numerics.BigInteger` based `Rational` type),
* precision boosting for exact solving: when the double precision solver runs into numerical trouble, a second
  simplex solver continues with 50, 57, 85, ... digits (`BigFloat`, a multiple precision float type that rounds
  exactly like the MPFR library used by C++ SoPlex),
* the command line interface (`soplex`), producing the same output as the C++ binary.

## Building

Requires the .NET 10 SDK. With the .NET 11 SDK installed, the CLI is built for .NET 11 (the library and the NuGet
package stay on .NET 10); the released CLI binaries are built that way, because .NET 11 NativeAOT code is faster
(about 7% on exact solves).

```sh
dotnet build -c Release                       # library, CLI, tests, tools
dotnet test -c Release                        # 438 tests (unit tests + the SoPlex instance test suite)

# native, self-contained CLI (recommended for performance: no JIT warm-up)
dotnet publish src/SoPlexSharp.Cli -c Release -r linux-x64 -p:PublishAot=true -o out
out/soplex --help
```

## Command line

The CLI accepts the same options as the C++ `soplex` binary, e.g.

```sh
soplex -x -y lp.mps                                   # solve, print primal and dual solution
soplex -q -c --int:pricer=3 lp.lp                     # Devex pricing, statistics and solution check
soplex -X -Y --readmode=1 --solvemode=2 -f0 -o0 lp.mps  # exact rational solve
soplex --loadset=my.set --writebas=lp.bas lp.mps
```

## Library

```sh
dotnet add package DeveSoPlex
```

```csharp
using SoPlexSharp;

var soplex = new SoPlex();                              // SoPlexBase<double>
soplex.SetIntParam(IntParam.ObjSense, SoPlexConst.ObjSenseMaximize);

var empty = new DSVectorBase<double>(0);
soplex.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));   // obj, column, upper, lower
soplex.AddColReal(new LPColBase<double>(1.0, empty, Spx.Infinity, 0.0));

var row = new DSVectorBase<double>(2);
row.Add(0, 1.0);
row.Add(1, 2.0);
soplex.AddRowReal(new LPRowBase<double>(-Spx.Infinity, row, 4.0));         // lhs, row, rhs

if (soplex.Optimize() == SPxSolverStatus.Optimal)
{
    var x = new VectorBase<double>(soplex.NumCols);
    soplex.GetPrimal(x);
    Console.WriteLine($"{soplex.ObjValueReal()} {x[0]} {x[1]}");
}

// exact solve of the same LP
soplex.SetIntParam(IntParam.SyncMode, SoPlexConst.SyncModeAuto);  // keep a rational copy of the LP
soplex.SetIntParam(IntParam.SolveMode, SoPlexConst.SolveModeRational);
soplex.SetRealParam(RealParam.FeasTol, 0.0);
soplex.SetRealParam(RealParam.OptTol, 0.0);
soplex.Optimize();
Rational exact = soplex.ObjValueRational();
```

Naming follows .NET conventions (`addRowReal` → `AddRowReal`, `intParam(OBJSENSE)` →
`GetIntParam(IntParam.ObjSense)`, `SOLVEMODE_RATIONAL` → `SoPlexConst.SolveModeRational`); infinity is
`Spx.Infinity` (1e100) as in SoPlex. The mapping of all C++ concepts is described in [PORTING.md](PORTING.md).

## Validation

* `tests/SoPlexSharp.Tests` contains the SoPlex instance test suite (37 instances in MPS and 2 in LP format, each with
  the default, column/row representation, Devex, steepest edge, internal/PaPILO simplifier, both solution polishing
  settings and the exact settings, validated against the known optimal objective values) plus unit tests.
* `BigFloat` is checked bit for bit against MPFR: 6,600 committed test vectors (generated by `tools/MpfrVectors`),
  and 550,000 more were checked during development (additions, subtractions with every amount of cancellation,
  products, quotients, square roots, exact ties and ties decided by bits far below the guard bits, conversions from
  fractions and to double, at 53 to 423 bits).
* `tools/CrossCheck` compares the port against a C++ build of SoPlex run for run. Floating-point solves were
  compared on all test instances with more than 40 different settings combinations (pricers, ratio testers,
  starters, scalers, representations, algorithms, simplifier, polishing, perturbation, tolerances, limits, ...)
  and on larger generated LPs; exact solves on all instances with the iterative refinement and precision boosting
  options (boosting up to 285 digits, including the "maximum precision reached" path) and after a preceding
  floating-point solve of the same object, and 105 exact solves from a production application, 17 of which need
  precision boosting. All runs produce identical iteration counts, statuses, objective values and solution vectors,
  and the complete solver output (iteration log, refinement log, statistics) is identical apart from timings. Exceptions are three upstream defects documented in PORTING.md: for
  lifting and for exact solving after a floating-point solve the port fixes the C++ behavior (verified against C++
  patched the same way); ETA factor updates are broken upstream (undefined behavior in C++).
* The CLI output equals the output of the C++ binary apart from the version/library lines and timings.

## What is not ported, and whether it matters

**For normal mode and exact mode, nothing is missing**: the port takes exactly the same steps and gives exactly the
same answers as the original, including precision boosting. Everything below is either an add-on library, an
alternative arithmetic for normal mode, or a way to call SoPlex from another language. In technical terms, the port
corresponds to a C++ SoPlex build with MPFR (precision boosting) but without the optional PaPILO and quadmath
libraries.

| Not ported | What it is | Does it matter? |
|---|---|---|
| PaPILO presolver (`simplifier=2`) | Optional add-on library that simplifies a problem before solving | No: SoPlex's own built-in simplifier is the default and is fully ported |
| Higher-precision arithmetic (`--arithmetic=1/2`) | Command-line option that runs the whole normal-mode solver with 34-digit or more precise numbers | Hardly: slower and rarely used; exact mode is the usual answer when precision matters |
| C API (`soplex_interface`) | Lets C programs (and other languages, through C) call SoPlex | No: in C# you use the library directly |
| Copying a solver object | C++ copy constructor and assignment of `SoPlex` objects | No: create a new instance and load the problem again |
| Functions taking GMP's fraction type (`mpq_t`) | C++ API overloads for the GMP library's rational numbers | No: the port has its own `Rational` type |
| Developer-only self-checks (`testsoplex.hpp`) | Extra consistency checks in special debug builds | No: they don't change results |

**Precision boosting.** Exact mode normally works by solving with floating-point numbers and then repeatedly
correcting the result until it is exactly right (iterative refinement). On numerically nasty problems those
floating-point solves are too imprecise to get there. Precision boosting then retries with 50, 57, 85 or more digits
of precision (C++ SoPlex uses the MPFR library for this). The port implements it with `BigFloat`, a multiple
precision binary floating point type that rounds every operation exactly like MPFR and follows Boost's rules for the
precision of results, so the boosted solves take the same steps as in C++. It is on by default
(`bool:precision_boosting`), as in a C++ build with MPFR; the related parameters (`int:multiprecision_limit`,
`real:precision_boosting_factor`, `bool:boosted_warm_start`, `bool:adapt_tols_to_multiprecision`,
`bool:iterative_refinement`) behave as in C++. The precision setting is per thread, so solves on different threads do
not influence each other.

**Other differences**

* One option is broken in the original as well: ETA factor updates (`int:factor_update_type=0`). C++ SoPlex 9.0
  may crash there; the port does not crash, but the results are not usable either (mostly status unknown).
* Two upstream defects that crash C++ SoPlex or give wrong results are fixed: lifting (`bool:lifting=1`) and exact
  solving after a floating-point solve of the same object (including `--int:checkmode=2`). See "Known upstream
  defect" in PORTING.md.
* The user-time timer uses the calling thread's CPU time on Linux (`getrusage(RUSAGE_THREAD)`), which is cheaper
  than the process time in a multi-threaded .NET process; timings are only used for reporting and time limits.

## Performance

Solving time in seconds (minimum of 5 interleaved runs) of the NativeAOT-published CLI against the C++ `soplex`
binary (SoPlex 9.0.0, GCC 14 `-O3`), default settings. Both perform exactly the same iterations. The LPs are
generated with `python3 tools/CrossCheck/genlp.py <dir>`; measured on a shared 4-core VM, so the absolute numbers are
noisy; the ratios varied by about ±0.05 between repeated benchmark runs.

| LP | rows × columns | nonzeros | iterations | C++ | C# | C# / C++ |
|---|---|---|---|---|---|---|
| transport120 | 240 × 14400 | 28800 | 429 | 0.05 | 0.05 | 1.0 |
| random2k | 2000 × 4000 | 19984 | 10591 | 1.02 | 1.24 | 1.21 |
| random4k | 4000 × 8000 | 31991 | 9753 | 1.37 | 1.62 | 1.18 |
| setcover | 3000 × 12000 | 83782 | 14961 | 3.53 | 4.06 | 1.15 |

On the 40 small NETLIB-style MPS test instances, the total wall-clock time including process start and reading is
0.36 s for C# and 0.34 s for C++. The remaining gap of the floating-point solver is code generation in the tight sparse
loops (ratio test, sparse triangular solves, matrix-vector products); allocations are negligible (GC pauses below 2% of
the run time). After warm-up, the JIT-compiled library (as used from NuGet) is about 10% faster than
the NativeAOT CLI on these floating-point solves (dynamic PGO, AVX2) and as fast on exact solves.

Exact solving with precision boosting is faster than C++ with MPFR on LPs whose data are exact doubles: on 105 exact
solves from a production application (17 of them boosted), the total time was 12.2 s for C# and 15.8 s for C++ (7.9 s
and 11.2 s for the 17 boosted ones; one process per LP, NativeAOT CLI built with .NET 10). Solved one after another in
one process with the JIT-compiled library (as a NuGet consumer does), the 105 LPs take about 12.3 s once warmed up and
15 s in the first pass, which includes the JIT warm-up. The package targets .NET 10 and runs unchanged on .NET 11
(compared in "Performance notes" in PORTING.md: NativeAOT code is about 6-8% faster there, which is why the released
CLI binaries are built for .NET 11, while the JIT-compiled library is about 4% slower on exact solves). Exact solves
of LPs with general fractions (e.g. decimal data) are slower than C++ (up to 1.8x on the generated benchmark LPs),
because `BigInteger` gcd, division and multiplication in the rational LU factorization are slower than GMP. See
"Performance notes" in PORTING.md for what was optimized.

## License

Apache License 2.0, the license of SoPlex itself: the port is a derivative work of SoPlex, so it is distributed
under the same license. Ported source files keep the SoPlex copyright notice and state which C++ file they were
translated from. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
