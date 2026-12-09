# Cross-checking SoPlexSharp against C++ SoPlex

The port is validated by running the C++ library and the C# port on the same inputs and comparing a one-line
summary (status, iteration count, objective value, sums of primal/dual/reduced cost/slack vectors, violations,
number of basic variables; for exact solves also the number of refinements and the exact rational values).

1. Build SoPlex 9.0.0 (C++) and compile the drivers against it:

       g++ -O2 -DNDEBUG -std=c++17 -I<soplex>/src -I<build> sptest.cpp  -o sptest  -L<build>/lib -lsoplex -Wl,-rpath,<build>/lib -lgmp -lmpfr -lz
       g++ -O2 -DNDEBUG -std=c++17 -I<soplex>/src -I<build> sptestq.cpp -o sptestq -L<build>/lib -lsoplex -Wl,-rpath,<build>/lib -lgmp -lmpfr -lz

2. Build the C# tool: `dotnet build tools/CrossCheck -c Release`

3. Compare, e.g. all test instances with several pricers:

       python3 tools/CrossCheck/compare.py --cpp-dir <dir of sptest> \
           --cs "dotnet tools/CrossCheck/bin/Release/net10.0/CrossCheck.dll" \
           --settings ";int:pricer=1;int:pricer=3;int:simplifier=0 int:scaler=0" tests/SoPlexSharp.Tests/instances/*.mps

   Add `--exact` to compare exact rational solves (with the default settings, i.e. with precision boosting; pass
   `bool:precision_boosting=0` to compare iterative refinement alone). With `--exact`, the pseudo-setting `mixed` first reads and solves
   the LP in floating point and then switches the same object to exact solving.

`genlp.py <dir>` writes larger random LPs (transportation, random sparse, set covering) for benchmarks.
