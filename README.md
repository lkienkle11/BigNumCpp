# BigNumCpp

[![BigNum Cross-Platform CI (Accuracy & Benchmark)](https://github.com/lkienkle11/BigNumCpp/actions/workflows/ci.yml/badge.svg)](https://github.com/lkienkle11/BigNumCpp/actions/workflows/ci.yml)

High-performance, arbitrary-precision **`BigInt`** and **`BigDecimal`** library for **C++11 and newer** (tested up to C++20), designed to behave like native C++ numeric primitives with full STL, stream, bitwise, file I/O, and `<cmath>`-style mathematical function support across **Windows (MSVC & MinGW), Linux, and macOS (Intel & Apple Silicon)**.

---

## Key Features

- **Compact Native Footprint & 128-bit SBO:**
  - `sizeof(BigInt) == 24` bytes (`sizeof(BigDecimal) == 32` bytes), all data members `private`.
  - Inline 128-bit Small Buffer Optimization (up to 2 `uint64_t` limbs): zero heap allocations for small/64-bit/128-bit arithmetic and bit operations.
- **Fast Algorithms for Arbitrary Precision:**
  - Base-$2^{64}$ limbs with native `__int128` (GCC/Clang), `<intrin.h>` (`_umul128`/`_udiv128` on MSVC), and a verified pure C++11 64-bit fallback (`BIGNUM_NO_INT128=ON`).
  - **Multiplication:** 64x64->128 fast path, schoolbook base case, and single-arena Karatsuba ($O(N^{1.585})$).
  - **Division:** Fast single-limb scalar division, stack Knuth Algorithm D up to 512-bit, and Burnikel-Ziegler divide-and-conquer division for large operands.
  - **Decimal Parse & Formatting:** Fast 19/38-digit loops and cached $10^{19 \cdot 2^k}$ divide-and-conquer formatting/parsing into a single buffer.
  - **Number Theory:** Binary GCD (Stein's algorithm), LCM, `powMod`, Miller-Rabin `isPrime`, `fact`, `isPalindrome`, `reverse`.
- **Infinite Two's-Complement Bitwise Operations:**
  - Full `&`, `|`, `^`, `~`, `<<`, `>>` over arbitrary-length signed integers, plus `bitLength()`, `popcount()`, `trailingZeros()`, `testBit()`, `setBit()`, `clearBit()`, `flipBit()`.
- **Full `<cmath>`-Equivalent Math Library (`BigInt` & `BigDecimal`):**
  - **Trigonometric & Inverse:** `sin`, `cos`, `tan`, `cot`, `cotan`, `sec`, `csc`, `asin`, `acos`, `atan`, `atan2`, `acot` (with high-precision Payne-Hanek-style range reduction and angle halving/doubling).
  - **Hyperbolic & Inverse:** `sinh`, `cosh`, `tanh`, `coth`, `asinh`, `acosh`, `atanh`.
  - **Exponential, Logarithmic & Roots:** `exp`, `exp2`, `expm1`, `ln`, `log`, `log1p`, `log2`, `log10`, `logwithbase`, `sqrt`, `cbrt`, `nthRoot`, `hypot`, `pow`.
  - **Rounding & Utilities:** `ceil`, `floor`, `trunc`, `round`, `rint`, `fabs`, `fmod`, `remainder`, `modf`, `copysign`, `signbit`, `fdim`, `fma`, `min`, `max`, `clamp`.
  - **Constants (arbitrary `scale`):** `pi(scale)`, `tau(scale)`, `e_const(scale)`, `phi(scale)`.
- **Seamless C++ Ecosystem Integration:**
  - Convenient aliases `bigint` / `bigdecimal` and user-defined literals `"..."_bi`, `"..."_bd`.
  - Cross-type promotion (`BigInt` <-> integrals/floats/`BigDecimal`).
  - `std::istream` / `std::ostream` (`dec`/`hex`/`oct`/`uppercase`), `std::hash`, `std::numeric_limits`, `std::swap`, `std::format` (C++20+), and binary/text file helpers (`BigNumIO`).

---

## Repository Layout

```text
.
├── bigint.hpp                   # Umbrella public header (includes all modules below)
├── main.cpp                     # Interactive playground & examples
├── CMakeLists.txt               # C++11+ build configuration (MSVC / GCC / Clang)
├── include/bignum/
│   ├── platform.hpp             # Compiler/OS abstraction (GCC/Clang/MSVC/no-int128)
│   ├── bigint.hpp               # BigInt class & inline 64/128-bit fast paths
│   ├── bigdecimal.hpp           # BigDecimal class, rounding modes, cross-promotion
│   ├── bignum_math.hpp          # Complete math library declarations (BigInt & BigDecimal)
│   ├── bignum_io.hpp            # High-speed text & aligned binary file I/O
│   └── bignum_stl.hpp           # std::hash & std::numeric_limits specializations
├── src/
│   ├── bigint_core.cpp          # Memory management, radix/D&C decimal parse & formatting
│   ├── bigint_arith.cpp         # Karatsuba, Knuth D, Burnikel-Ziegler division
│   ├── bigint_bits.cpp          # Arbitrary two's-complement bitwise operations
│   ├── bigint_math.cpp          # gcd, lcm, pow, powMod, sqrt, cbrt, fact, isPrime
│   ├── bigdecimal.cpp           # Arbitrary-scale decimal arithmetic & rounding
│   ├── bigdecimal_math.cpp      # Transcendental, trig, hyperbolic, root & constant impls
│   └── bignum_io.cpp            # File/binary serialization implementation
├── tests/
│   ├── test_runner.cpp          # 101,068 distinct scenarios + micro/worst-case benchmarks
│   └── python_cross_verify.py   # 11,703-scenario cross-verifier vs 140-digit Python
└── .github/workflows/ci.yml     # Cross-OS GitHub Actions CI (Windows, Linux, macOS)
```

---

## Quick Start

### Linux / macOS (GCC / Clang, C++11 default)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/bignum_tests
./build/bigint_demo
```

### Build with C++17 / C++20 or Portable Flags

```bash
# C++20 build
cmake -S . -B build_cxx20 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=20
cmake --build build_cxx20 -j

# Portable cross-CPU build (no -march=native / -mcpu=native)
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DBIGNUM_PORTABLE=ON

# Force pure 64-bit C++11 fallback without __int128
cmake -S . -B build_no128 -DCMAKE_BUILD_TYPE=Release -DBIGNUM_NO_INT128=ON
```

### Windows (MSVC / Visual Studio)

```powershell
cmake -S . -B build -A x64 -DBIGNUM_PORTABLE=ON
cmake --build build --config Release -j
.\build\Release\bignum_tests.exe
.\build\Release\bigint_demo.exe
```

### Python 140-Digit Cross-Verification

Requires `build` to be compiled first:

```bash
python3 tests/python_cross_verify.py
```

---

## Usage Example

```cpp
#include "bigint.hpp"
#include <iostream>

int main() {
    bigint a = "9876543210987654321098765432109876543210"_bi;
    bigint b = -1234567890123456789LL;

    std::cout << "a * b = " << (a * b) << "\n";
    std::cout << "1 << 256 bitLength = " << (bigint(1) << 256).bitLength() << "\n";
    std::cout << "50! = " << bignum::fact(50) << "\n";

    // Exact decimal arithmetic & high-precision math
    bigdecimal d = "0.1"_bd + 0.2;
    std::cout << "0.1 + 0.2 == 0.3? " << (d == "0.3"_bd) << "\n";
    std::cout << "pi(40) = " << bignum::pi(40) << "\n";
    std::cout << "sin(100, 30d) = " << bignum::sin(bigint(100), 30) << "\n";
    std::cout << "ln(1e100, 30d) = " << bignum::ln("1e100"_bd, 30) << "\n";
}
```

---

## Verification & Performance

- **C++ Test Suite (`tests/test_runner.cpp`):**
  - **101,068 distinct scenarios** (**318,845 verified assertions**) covering string parsing (valid + error inputs), all `BigInt` limb/Karatsuba/Burnikel-Ziegler regimes, all `BigDecimal` rounding modes and promotions, transcendental identities and domain checks, number theory, STL interoperability, and binary/text file I/O.
  - Verified clean under **AddressSanitizer + UndefinedBehaviorSanitizer** (0 memory errors, 0 UB).
- **Python Cross-Verification (`tests/python_cross_verify.py`):**
  - **11,703 scenarios** verified against Python `int` and 140-digit `decimal.Decimal` (`PARSE_INT`, `PARSE_DEC`, error parsing, `INT_OPS`, `DEC_OPS`, trig/inverse-trig/hyperbolic, exp/log/roots/pow, `MATH_EXTRA`, `INT_MATH`).
- **Low-Resource Docker Benchmark (`alpine:latest` x86_64, `--cpus=0.10 --memory=64m --memory-swap=64m`):**
  - Full 101,068-scenario suite + 20k/40k-digit worst-case benchmarks completed with **Peak RSS = 10,036 KB (~9.8 MB)** and **0 swaps** (`1.64s user + 0.04s sys` CPU time).
  - Host (Apple Silicon ARM64, Release C++11): 64-bit `BigInt` `*` **1.77 ns/op**, `BigDecimal` same-scale `+=` **2.10 ns/op**, `40k / 20k` Burnikel-Ziegler `divmod` **424.6 us/op**, `ln(1e100) @34d` **600 ns/op**, `sin(29d) @34d` **6.51 us/op**.
