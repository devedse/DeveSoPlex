# SoPlexSharp porting notes

C# (.NET 10, C# 14) port of SoPlex 9.0.0 (git 09faeaa). Goal: 1:1 algorithmic port (identical pivoting/iteration
behavior for `double`, identical refinement for exact solves), idiomatic C#, maximal performance.

Verification against the C++ library: `tools/CrossCheck` (C++ drivers, C# counterpart, comparison script; see its
README). The C++ reference used during the port was built in Release mode with Boost, GMP, MPFR and zlib, i.e. with
precision boosting, which the port implements as well (see "Precision boosting" below).

## Conventions (keep consistent!)

* Namespace `SoPlexSharp` (flat). Folder per module: Core, Numerics, Vectors, LP, LinearAlgebra, Solver, Pricing,
  RatioTest, Starter, Scaling, Presolve, SoPlex. Big C++ classes split over `.hpp` files -> `partial` classes.
* Templates -> generics with ONE constraint everywhere: `where R : struct, INumber<R>` (works for double and
  Rational). Float-only helpers live in `Spx` (Ldexp/Frexp/Sqrt/NextAfter via `typeof(R)==typeof(double)`
  branches, JIT folded). Constants: `Num<R>.Infinity/MinusInfinity/Zero/One/MinusOne/Half/NegZero`,
  `Num<R>.From(double)`. Tolerances are `double` (class `Tolerances`, properties).
* C++ specializations for Rational -> `if (typeof(R) == typeof(Rational))` branches.
* Naming: public members PascalCase; fields `_name` (C++ `theFvec` -> `_theFvec`, `m_foo` -> `_foo`).
  Zero-arg cheap getters -> properties (`Size`, `Dim`, `Num`, `Max`, `NRows`, `NCols`), except where C++ has
  overloads with arguments (`Lhs()`, `Lhs(i)`, `RowVector(i)` stay methods).
* Value semantics: C++ `a = b` (operator=) -> `a.Assign(b)`; C++ `a.assign(b)` (assign nonzeros only) ->
  `a.AssignValues(b)`. In-place arithmetic uses C# 14 compound operators (`v += w`, `v *= x`) or the named
  `PlusAssign/MinusAssign/MulAssign/DivAssign` (needed to call base implementations). Inner product: `a * b`.
* Pointers into arrays -> (array, offset). `SVectorBase<R>` = view on `Nonzero<R>[] _mem` at `_off`
  (`_memused`, `_memsize`). `SSVectorBase` composes an `IdxSet _iset` (C++ inherits IdxSet).
  Raw C++ `R* p` params in CLUFactor -> `R[]` (always base pointers).
* Rings/lists with pointers -> index based arrays (CLUFactor: `_uRowNext/_uRowPrev`, head = dim; pivot rings use
  one `PNode[]` pool). SVSetBase list/ClassSet -> `DLPSV` objects + `DataSet<T>` slots.
* `assert` -> `Debug.Assert`; `ENABLE_CONSISTENCY_CHECKS` -> `#if ENABLE_CONSISTENCY_CHECKS`.
* Output: `OStream` emulates std::ostream (precision/width/fixed/scientific, exact glibc rounding via `CFmt`);
  `OStream.Cout`/`Cerr`. `SPX_MSG_INFOx(spxout, ...)` -> `if (spxout.Begin(level, out var old)) { spxout.Out.Write(..); spxout.End(old); }`
  or `spxout.Msg(level, text)` for plain strings. printf -> `CFmt.Sprintf`. atof/strtod -> `CParse`.
* Exceptions: `SPxException`, `SPxStatusException`, `SPxInternalCodeException`, `SPxInterfaceException`,
  `SPxMemoryException`. C++ `catch(...)` -> `catch (Exception)`.
* Enums are TOP-LEVEL (not nested in generic classes): `SPxSense`, `LPRowType`, `SLinSolverStatus`,
  `SPxBasisStatus` (SPxBasisBase::SPxStatus), `DescStatus` (Desc::Status: POnLower=-4, POnUpper=-2, PFree=-1,
  PFixed=-6, DFree=1, DOnUpper=2, DOnLower=4, DOnBoth=6, DUndefined=8), `VarStatus`, `SPxSolverStatus`
  (SPxSolverBase::Status), `Representation` (Row=-1, Column=1), `SimplexType` (Enter=-1, Leave=1),
  `Pricing`, `SolutionPolish`.
* Multiple inheritance:
  * `SPxLPBase : LPRowSetBase, LPColSetBase` -> composition `_rows`, `_cols` (both are `SVSetBase`).
  * `SPxSolverBase : SPxLPBase, SPxBasisBase` -> solver inherits SPxLPBase and owns `_basis`
    (a nested subclass overriding the virtual `Factorize()` to call the solver's `Factorize()`; C++
    `SPxBasisBase<R>::factorize()` qualified calls -> `FactorizeBase()`).
  * `SLUFactor : SLinSolver, CLUFactor` -> `SLUFactor : CLUFactor, ISLinSolver`.
* Upstream bugs found are ported faithfully when they only affect non-default paths and are documented with
  a comment (e.g. `CLUFactor.SolveUpdateLeft(eps,...)` reuses `k`; SPxId `==` compares addresses ->
  `enterId != baseId(leaveIdx)` in leave.hpp is always true). Clear memory errors (stale pointers after realloc)
  are fixed.
* Known upstream defect: ETA factor updates (`int:factor_update_type=0`) are broken in SoPlex 9.0 itself (a debug
  build fails `assert(*idx >= 0 && *idx < thedim)` in `CLUFactor::solveUpdateLeft`, the release build may segfault,
  e.g. afiro with simplifier/scaler off). The C# port never reads uninitialized memory there (the arrays are
  zero-initialized, so the bad indices stay in range): all 84 runs of the test instances end normally, but mostly
  with status unknown and a few with wrong infeasible/unbounded claims, so the option is unusable as in C++. All other
  settings were verified bit-identical.
* Known upstream defect: with `bool:lifting=1`, `_lift()` adds columns and rows without extending `_colTypes` /
  `_rowTypes`, so `_computeBoundsViolation()` / `_computeSidesViolation()` read past their end (in the release build
  e.g. agg, grow7 and vtp-base end with status UNKNOWN). The port appends FREE/FIXED range types for the lifting
  columns/rows in `Lift()` and truncates them again in `Project()` (verified against C++ with the same fix).
* Known upstream defect: switching to exact solving after a floating-point solve (e.g. `solvemode=2` or
  `syncmode=1` set on an object that already solved its real LP) uses the persistently scaled real LP. C++ syncs the
  rational LP from the scaled values, so the exact solve solves the scaled LP (status optimal, but wrong exact dual
  values, e.g. afiro), and afterwards the real LP is flagged as scaled without a scaler, so e.g. `lowerReal()`
  segfaults; the debug build fails the assertion `old.lp_scaler == nullptr` in the converting `SPxLPBase` assignment.
  Syncing the unscaled LP alone is not enough (iterative refinement would mix the scaled real LP with unscaled
  rational data and end with status ERROR), so the port syncs the unscaled LP (`SyncLPRationalInternal`), unscales
  the real LP at the start of `OptimizeRational` (as `_optimize` does when the scaler is switched off) and omits that
  assertion; verified against C++ with the same two changes (API and CLI). The same sync is used by rational solution
  checks after a floating-point solve: with `--int:checkmode=2` the C++ CLI reports correct solutions as infeasible
  in the original problem (e.g. adlittle, violation ~110), the port reports them feasible. Solves that start in exact
  mode are not affected.
* Not ported (external libraries / bindings): PaPILO presolver (behaves as a build without PaPILO), C API
  (`soplex_interface.*`), float128 / long double / `--arithmetic=1/2` builds. Rational = own `Rational` over
  `BigInteger` (GMP replacement); the boosted number type (boost::multiprecision over MPFR) = own `BigFloat`.

## Precision boosting

C++ SoPlex with MPFR (`SOPLEX_HAS_MPFR`) runs a second solver `SPxSolverBase<BP>` with
`BP = boost::multiprecision::number<mpfr_float_backend<0>, et_off>` when the double precision solver fails during
exact solving, and increases `BP::default_precision()` (50 digits, then 57, then times
`precision_boosting_factor`). The port implements this in `SoPlex/SoPlexBase.Boosted.cs` with
`SPxSolverBase<BigFloat>` (all solver components are generic and are used unchanged).

`Numerics/BigFloat.cs` reproduces MPFR and Boost exactly where it matters for identical results:
* every `+ - * /`, `sqrt`, conversion from `Rational` (mpfr_set_q) and to `double` (mpfr_get_d) is correctly rounded
  to nearest, ties to even, at the precision of the result; `ldexp`/`frexp`/conversion to `Rational` are exact;
* the precision of a result follows boost's default `preserve_related_precision`: arithmetic, abs, sqrt, ldexp and
  frexp give max(default precision, operand precisions), negation and copies keep the precision of the value, values
  converted from other types get the default precision (checked against Boost 1.83 / MPFR 4.2);
* decimal digits are converted to bits with boost's `digits10_2_2` (50 digits = 168 bits, 57 = 191, 85 = 284);
* output uses boost's `mpfr_float_backend::str` / `format_float_string` rules (iteration log of the boosted solver).
The default precision is a `[ThreadStatic]` value (boost: global), so parallel solves on different threads are
independent. Values whose precision is above the current default only arise when one `SoPlex` object is reused after
a boosted solve; for C++ zeros keep the precision they were created with while `BigFloat` zeros have none, so in
such reuse scenarios the boosted solver may round differently than C++ (results stay exact). Fresh solves match
C++ exactly.

Mantissas up to 256 bits are stored inline (no allocation per operation); larger ones on the heap.
`tools/MpfrVectors` generates test vectors with MPFR for `BigFloat` (committed subset in the test project).

C++ quirks that are kept: the boosted solver shares the `Tolerances` object with the double solver (so the boosting
epsilons stay in effect afterwards), its iteration log shows the basis metric column (its printbasismetric is never
set), the boosted real solve restores a singular basis from the last copied boosted basis arrays, and the statistics
of the boosted solve record the LU counters of the double precision factorization.

## Status

All C++ sources of SoPlex 9.0.0 (`src/soplex.*`, `src/soplex/*`, `src/soplexmain.cpp`) are ported except the parts
listed under "Not ported" above.

| C++ file(s) | C# | Verification |
|---|---|---|
| spxdefines, stablesum, random, timers, spxout, exceptions, sorter, idxset, didxset, datakey, dataset, classset, nameset, dataarray, spxalloc, cring | Core/* | unit tests |
| rational.h, ratrecon | Numerics/Rational.cs, Numerics/RatRecon.cs | unit tests, exact solves |
| boost::multiprecision mpfr_float (BoostedReal) | Numerics/BigFloat.cs | MPFR test vectors (bit for bit) |
| vectorbase, svectorbase, dsvectorbase, unitvectorbase, ssvectorbase, svsetbase, basevectors | Vectors/* | via solver |
| lprowbase, lpcolbase, lprowsetbase, lpcolsetbase, spxlpbase(+_real,_rational), mpsinput, spxid, spxfileio | LP/* | LP/MPS read+write identical to C++ |
| clufactor, slufactor, slinsolver, updatevector | LinearAlgebra/CLUFactor*.cs, SLUFactor.cs, SLinSolver.cs | bit-identical solves |
| clufactor_rational, slufactor_rational, slinsolver_rational | LinearAlgebra/CLUFactorRational*.cs, SLUFactorRational.cs | exact solves identical |
| spxbasis, spxdesc, spxchangebasis | Solver/SPxBasisBase.cs, BasisDesc.cs | bit-identical |
| spxsolver, spxsolve, enter, leave, spxvecs, spxbounds, spxshift, spxquality, changesoplex, spxwritestate, spxfileio | Solver/SPxSolverBase*.cs | bit-identical |
| spxpricer, spxautopr, spxdantzigpr, spxparmultpr, spxdevexpr, spxsteeppr, spxsteepexpr, spxhybridpr, spxweightpr | Pricing/* | bit-identical |
| spxratiotester, spxdefaultrt, spxharrisrt, spxfastrt, spxboundflippingrt | RatioTest/* | bit-identical |
| spxstarter, spxweightst, spxsumst, spxvectorst | Starter/* | bit-identical |
| spxscaler, spxequilisc, spxgeometsc, spxleastsqsc | Scaling/* | bit-identical |
| spxsimplifier, spxmainsm, spxpapilo (stub) | Presolve/* | bit-identical |
| soplex.h/.hpp, solvereal, solverational (incl. precision boosting), statistics, solbase, validation | SoPlex/* | real, exact and boosted solves identical |
| soplexmain.cpp | SoPlexSharp.Cli | output identical (except version/library lines, timings) |

## Performance notes

* Hot loops use unchecked array access (`Arr.At`, asserted in Debug builds) where the C++ code uses raw pointers:
  ratio test (`SPxFastRT.MinDelta/MaxDelta`), sparse matrix-vector products (`SSVectorBase.Assign2productFull`,
  `Setup`), sparse triangular solves (`CLUFactor.VSolveUright`, `SolveLleft`), the integer heaps of the LU
  factorization and `SPxSolverBase.UpdateFtest`. Loop invariants (basis status arrays, infinity, `fastDelta`) are
  hoisted into locals; the floating-point operations and their order are unchanged.
* Growth policies follow the C++ containers: `DIdxSet.SetMax` grows geometrically (C++ grows by one element per
  `addIdx` and relies on `realloc` extending in place) and `VectorBase.ReDim` grows like `std::vector`
  (max(newdim, 2 * size)); growing to the exact size made reading LPs with many columns quadratic.
* `Spx.Infinity` is a constant like C++ `infinity`, so the JIT folds it in comparisons.
* C++ casts of out-of-range doubles to int give INT_MIN on x86-64 (.NET saturates); `Spx.CvtInt` reproduces this
  where it is visible (order of magnitude output for huge denominators).
* `Rational` addition, multiplication (and so subtraction and division), comparison and canonicalization have
  fast paths for denominators that are powers of two: trailing zero counts and shifts instead of
  `BigInteger.GreatestCommonDivisor` (Lehmer) and division. Iterative refinement on LPs whose data are exact doubles
  works almost only with such numbers; GMP's `mpz_gcd` gets this cheaply by removing common factors of two first.
  On the slowest exact steps of the production application this halved the rational time (e.g. 1.65 s -> 1.10 s,
  C++ 1.10 s). The canonical form is unique, so results are identical; `RationalTests` compares the paths
  against a plain gcd reference. Removing common factors of two before every gcd (for general fractions, like
  `mpz_gcd`) was measured too and gave no gain, so it is not done.
* Exact solves with general fractions (e.g. decimal LP data) spend more time than C++ in the rational LU
  factorization and solves (`CLUFactorRational`): `BigInteger` gcd, division and multiplication are slower than
  GMP's assembly and subquadratic algorithms (generated `random2k` exact: 5.3 s vs 2.9 s, of which rational
  factorization 2.0 s vs 0.7 s). GC settings make no difference there.
* JIT warm-up (NuGet consumers run the library JIT-compiled): with tiered compilation, methods with loops start
  unoptimized and are replaced mid-loop (on-stack replacement), which made the first of several solves in a process
  much slower. About 260 methods with loops that went through on-stack replacement in exact and floating-point
  benchmark runs are marked `[MethodImpl(MethodImplOptions.AggressiveOptimization)]`, so they are compiled
  optimized right away. Not marked are the hottest floating-point simplex kernels (ratio test, pricing, sparse
  triangular solves, `SSVectorBase.Setup`/`Assign2product*`): they gain about 6% from dynamic PGO, which
  `AggressiveOptimization` turns off. Effect on 105 exact solves in one process (CPU time of the solving thread):
  first pass 17.1 s -> 15.3 s, later passes unchanged; floating-point solves unchanged after warm-up. The
  application setting `TieredCompilationQuickJitForLoops=false` gives about the same first pass for exact solves
  but costs the floating-point kernels their PGO; ReadyToRun compilation did not help.
* `SSVectorBase<double>.Setup` (the dense scan for nonzeros after a full matrix-vector product) is vectorized with
  `Vector256` (AVX2) or `Vector128` (SSE2, NEON); it records the same indices in the same order and writes the same
  values (+0.0 for every entry not above epsilon, including -0.0 and NaN) as the scalar loop (`VectorTests`).
  Floating-point solves of the generated benchmark LPs: 4.6% faster (JIT). Other loops of the simplex are sparse
  (indexed) or accumulate sums whose order must not change, so they are not vectorized.
* `BigFloat` arithmetic is most of the time of the boosted solves (making every addition, multiplication and
  division twice as expensive slowed the largest production step from 4.6 s to 7.2 s). Additions/subtractions and
  multiplications whose operands and result have the same number of limbs (at most 4) take a fast path with one
  guard limb plus a sticky bit, and the 3 limb case (129 to 192 bits: 50 and 57 digits, the first two boosting
  precisions) is unrolled so that the mantissas stay in registers; results are rounded exactly as before (checked
  against 550,000 MPFR vectors, including generator blocks for ties decided by a sticky part far below the guard bits
  and for every amount of cancellation, which caught deliberately broken variants that the earlier vectors
  missed). The struct has `[SkipLocalsInit]` (every stack buffer is cleared or fully written before it is read).
  105 exact solves in one process: 13.2 s -> 11.3 s CPU after warm-up (-14%), first pass 15.5 s -> 13.5 s.
  The multiplication fast path also covers up to 8 limbs (128 digits). Divisions of operands with the same number
  of limbs (at most 8) run Knuth's algorithm D on 64 bit limbs instead of 32 bit digits, with `UInt128.DivRem` for
  the 128 by 64 bit steps (it uses the hardware divide; `X86Base.X64.DivRem` is still experimental): about 1.8x
  faster at 50/57 digits and 1.6x at 85 digits. Random vectors almost never reach the rare branches of algorithm D (saturated quotient estimate,
  add back), so `DivisionMatchesExactRationalQuotient` divides structured operands (limbs of all ones, near-equal
  values) and compares with the exact quotient rounded by the rational conversion. Values above 4 limbs (85 digits
  and more) are still stored on the heap and their additions take the general path: in the production data only
  1.6% of all `BigFloat` operations (one of 105 solves) are at 85 digits.
* .NET 11 (11.0.1) runs the library unchanged (all tests and MPFR vectors pass when built for `net11.0`).
  Compared with .NET 10 on the production exact solves and the generated floating-point LPs: the NativeAOT CLI is
  about 6-8% faster on exact and 0-3% faster on floating-point solves; the JIT-compiled library (one process,
  after warm-up) is about 4% slower on exact and 1.5% faster on floating-point solves. Recompiling for `net11.0`
  makes no difference beyond the runtime, so the package keeps targeting `net10.0` (LTS), which .NET 11 applications
  can use as it is. The CLI targets `net11.0` when built with the .NET 11 SDK (as the released binaries are) and
  `net10.0` otherwise.
* The CLI can be published with NativeAOT (`-p:PublishAot=true`): there is no JIT warm-up. After warm-up the JIT
  is as fast on exact solves and about 10% faster on floating-point solves (dynamic PGO, AVX2).
