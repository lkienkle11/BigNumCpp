#include "bigint.hpp"

#include <algorithm>
#include <filesystem>
#include <format>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <unordered_map>
#include <vector>

int main() {
    std::cout << "=== Native C++ BigInt & BigDecimal Interactive Playground ===\n";
    std::cout << "sizeof(bigint) = " << sizeof(bigint)
              << " bytes, sizeof(bigdecimal) = " << sizeof(bigdecimal) << " bytes\n\n";

    // 1. Primitive-like BigInt usage (arbitrary precision, 0 heap alloc up to 128-bit)
    bigint a = "9876543210987654321098765432109876543210"_bi;
    bigint b = -1234567890123456789LL;
    std::cout << "[BigInt Arithmetic]\n";
    std::cout << "a = " << a << "\n";
    std::cout << "b = " << b << "\n";
    std::cout << "a + b = " << (a + b) << "\n";
    std::cout << "a * b = " << (a * b) << "\n";
    std::cout << "a / b = " << (a / b) << ", rem = " << (a % b) << "\n";
    std::cout << "5 + b * 2 = " << (5 + b * 2) << "\n\n";

    // 2. Infinite Bitwise Operations (two's complement)
    bigint mask = (bigint(1) << 128) - 1;
    std::cout << "[Infinite Bitwise]\n";
    std::cout << "(1 << 128) - 1 = " << mask << " (hex: 0x" << mask.toHex() << ")\n";
    std::cout << "~0 = " << (~bigint(0)) << ", (-5) & 3 = " << (bigint(-5) & 3) << "\n";
    std::cout << "bitLength(1 << 256) = " << (bigint(1) << 256).bitLength() << "\n\n";

    // 3. Math functions
    std::cout << "[Math Functions]\n";
    std::cout << "50! = " << bignum::fact(50) << "\n";
    std::cout << "2^200 = " << bignum::pow(bigint(2), bigint(200)) << "\n";
    std::cout << "sqrt(10^40) = " << bignum::sqrt(bignum::pow(bigint(10), bigint(40))) << "\n";
    bigint mersenne89 = (bigint(1) << 89) - 1;
    std::cout << "Is 2^89 - 1 prime? " << (bignum::isPrime(mersenne89) ? "YES" : "NO") << "\n\n";

    // 4. BigDecimal & Cross-Type Promotion (BigInt <-> double <-> BigDecimal)
    bigdecimal d1 = 0.1;
    bigdecimal d2 = 0.2;
    bigdecimal d3 = "0.3"_bd;
    std::cout << "[BigDecimal & Cross-Type Promotion]\n";
    std::cout << "0.1 + 0.2 == 0.3 ? " << ((d1 + d2 == d3) ? "TRUE (Exact!)" : "FALSE") << "\n";
    std::cout << "BigInt(10) / 4.0 = " << (bigint(10) / 4.0) << "\n";
    std::cout << "BigInt(3) + 0.14159 = " << (bigint(3) + 0.14159) << "\n";
    std::cout << "1 / 3 (default 34 digits) = " << (bigdecimal(1) / 3) << "\n";
    std::cout << "sqrt(2, 50 digits) = " << bignum::sqrt(bigdecimal(2), 50) << "\n\n";

    // 5. C++ STL Containers, Streams, std::format & File I/O
    std::vector<bigint> nums = {bigint(42), bigint(-100), a, bigint(7)};
    std::sort(nums.begin(), nums.end());
    std::unordered_map<bigint, std::string> lookup;
    lookup[a] = "huge_value";

    std::cout << "[STL & Format & File I/O]\n";
    std::cout << std::format("Sorted min={}, max={}, map[a]={}\n",
                             nums.front(), nums.back(), lookup[a]);

    std::string tmp_bin = (std::filesystem::temp_directory_path() / "demo_bigint.bin").string();
    BigNumIO::writeBinaryFile(tmp_bin, a);
    bigint loaded = BigNumIO::readBigIntBinaryFile(tmp_bin);
    std::cout << "Binary file roundtrip match? " << ((loaded == a) ? "YES" : "NO") << "\n";
    std::filesystem::remove(tmp_bin);

    // 6. Interactive section: feel free to edit or test your own expressions!
    std::cout << "\nEnter two integers (or type Ctrl+D to exit) to test (+, -, *, /, %):\n> ";
    bigint x, y;
    if (std::cin >> x >> y) {
        std::cout << "x + y = " << (x + y) << "\n";
        std::cout << "x - y = " << (x - y) << "\n";
        std::cout << "x * y = " << (x * y) << "\n";
        if (!y.isZero()) {
            std::cout << "x / y = " << (x / y) << ", x % y = " << (x % y) << "\n";
        }
    }
    return 0;
}
