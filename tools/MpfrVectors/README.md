# MPFR test vectors for BigFloat

`BigFloat` (src/SoPlexSharp/Numerics/BigFloat.cs) must round exactly like MPFR, the multiple precision library C++
SoPlex uses for precision boosting. `mpfrvectors.cpp` computes reference results with MPFR for random and adversarial
operands (exact ties, cancellation, far apart exponents, mixed precisions from 53 to 423 bits) for addition,
subtraction, multiplication, division, square root, conversion from rationals and conversion to double.

    g++ -O2 mpfrvectors.cpp -o mpfrvectors -lmpfr -lgmp
    ./mpfrvectors 600 2026 > ../../tests/SoPlexSharp.Tests/bigfloat-vectors.txt   # the committed vectors
    ./mpfrvectors 30000 99 > /tmp/more.txt
    BIGFLOAT_VECTORS=/tmp/more.txt dotnet test tests/SoPlexSharp.Tests --filter MatchesMpfrVectors
