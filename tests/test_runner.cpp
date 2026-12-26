#include "bigint.hpp"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using namespace bignum;

namespace {

uint64_t g_checks = 0;

#define CHECK(cond)                                                                             \
    do {                                                                                        \
        if (!(cond)) {                                                                          \
            std::cerr << "CHECK FAILED at line " << __LINE__ << ": " << #cond << "\n";          \
            std::abort();                                                                       \
        }                                                                                       \
        ++g_checks;                                                                             \
    } while (0)

#define CHECK_THROWS(expr)                                                                      \
    do {                                                                                        \
        bool threw = false;                                                                     \
        try {                                                                                   \
            (void)(expr);                                                                       \
        } catch (...) {                                                                         \
            threw = true;                                                                       \
        }                                                                                       \
        if (!threw) {                                                                           \
            std::cerr << "EXPECTED EXCEPTION at line " << __LINE__ << ": " << #expr << "\n";    \
            std::abort();                                                                       \
        }                                                                                       \
        ++g_checks;                                                                             \
    } while (0)

// Compile-time checks (valid in C++11 and all newer standards)
static_assert(sizeof(BigInt) == 24, "BigInt size check");
static_assert(sizeof(BigDecimal) == 32, "BigDecimal size check");
#if __cplusplus >= 202002L
constexpr BigInt kZero{};
static_assert(kZero.isZero(), "constexpr zero check");
#endif

BigInt random_bigint(std::mt19937_64& rng, size_t max_limbs, bool allow_negative = true) {
    size_t len = (rng() % max_limbs) + 1;
    std::string hex;
    hex.reserve(len * 16 + 2);
    if (allow_negative && (rng() & 1)) {
        hex.push_back('-');
    }
    static const char kHex[] = "0123456789abcdef";
    for (size_t i = 0; i < len * 16; ++i) {
        hex.push_back(kHex[rng() & 15]);
    }
    return BigInt(hex, 16);
}

BigDecimal random_bigdecimal(std::mt19937_64& rng, size_t max_limbs, int64_t max_scale) {
    BigInt u = random_bigint(rng, max_limbs, true);
    int64_t s = static_cast<int64_t>(rng() % static_cast<uint64_t>(max_scale + 1));
    return BigDecimal(u, s);
}

std::string temp_dir_prefix() {
    const char* tmp = std::getenv("TMPDIR");
    std::string base = (tmp && tmp[0]) ? std::string(tmp) : std::string("/tmp");
    if (!base.empty() && base.back() != '/') base.push_back('/');
    return base;
}

void test_deterministic_edge_cases() {
    // Zero variants and normalization
    CHECK(BigInt() == 0);
    CHECK(BigInt(0) == 0);
    CHECK(BigInt("0") == 0);
    CHECK(BigInt("-0") == 0);
    CHECK(BigInt("+0000") == 0);
    CHECK(BigInt("-0000") == 0);
    CHECK((-BigInt(0)).toString() == "0");
    CHECK((-BigInt(0)) == BigInt(0));

    // Reassignment & self-assignment
    BigInt a = 1000000000000000000LL;
    a = 5;
    CHECK(a == 5 && a.limbCount() == 1);
    a = BigInt("99999999999999999999999999999999999999999999999999");
    {
        BigInt& self_ref = a;
        a = self_ref;
    }
    CHECK(a.toString() == "99999999999999999999999999999999999999999999999999");
    a = 0;
    CHECK(a.isZero() && a.limbCount() == 0);

    // SBO <-> Heap transitions (2 limbs -> 3 limbs -> 2 limbs)
    BigInt two_limbs = (BigInt(1) << 127) - 1;
    CHECK(two_limbs.limbCount() == 2);
    BigInt three_limbs = two_limbs * 4;
    CHECK(three_limbs.limbCount() == 3);
    BigInt back_to_two = three_limbs / 4;
    CHECK(back_to_two == two_limbs && back_to_two.limbCount() == 2);

    // Signed integer limits
    BigInt min64 = std::numeric_limits<int64_t>::min();
    BigInt max64 = std::numeric_limits<int64_t>::max();
    CHECK(min64.toInt64() == std::numeric_limits<int64_t>::min());
    CHECK(max64.toInt64() == std::numeric_limits<int64_t>::max());
    CHECK(min64 - 1 < min64);
    CHECK(max64 + 1 > max64);
    CHECK(min64 * -1 == BigInt(std::numeric_limits<int64_t>::max()) + 1);

    // Increment / Decrement semantics
    BigInt inc = 10;
    CHECK(inc++ == 10 && inc == 11);
    CHECK(++inc == 12 && inc == 12);
    CHECK(inc-- == 12 && inc == 11);
    CHECK(--inc == 10 && inc == 10);

    // Symmetry with C++ primitive types
    CHECK(5 + BigInt(7) == 12);
    CHECK(5 - BigInt(7) == -2);
    CHECK(5 * BigInt(7) == 35);
    CHECK(100 / BigInt(7) == 14);
    CHECK(100 % BigInt(7) == 2);
    CHECK(0 < BigInt(1));
    CHECK(-10 < BigInt(-5));
    CHECK(("12345"_bi + 5) == 12350);

    // Division by zero & invalid inputs
    CHECK_THROWS(BigInt(10) / 0);
    CHECK_THROWS(BigInt(10) % 0);
    CHECK_THROWS(BigInt(""));
    CHECK_THROWS(BigInt("-"));
    CHECK_THROWS(BigInt("123abc"));
    CHECK_THROWS(BigDecimal(""));
    CHECK_THROWS(BigDecimal("1.2.3"));
    CHECK_THROWS(BigDecimal(1) / 0);
    CHECK_THROWS(BigDecimal(std::numeric_limits<double>::quiet_NaN()));

    // Knuth Algorithm D corner cases
    {
        BigInt n1 = (BigInt(1) << 192) - 1;
        BigInt d1 = (BigInt(1) << 128) - 1;
        std::pair<BigInt, BigInt> qr1 = divmod(n1, d1);
        CHECK(qr1.first * d1 + qr1.second == n1 && qr1.second.abs() < d1.abs());

        BigInt n2 = (BigInt(0x7fffffffffffffffULL) << 192) + (BigInt(1) << 64) - 1;
        BigInt d2 = (BigInt(0x7fffffffffffffffULL) << 64) + 0xffffffffffffffffULL;
        std::pair<BigInt, BigInt> qr2 = divmod(n2, d2);
        CHECK(qr2.first * d2 + qr2.second == n2 && qr2.second.abs() < d2.abs());
    }

    // Infinite two's complement bitwise semantics
    CHECK(~BigInt(0) == -1);
    CHECK(~BigInt(-1) == 0);
    CHECK(~BigInt(5) == -6);
    CHECK((BigInt(-5) & BigInt(3)) == 3);
    CHECK((BigInt(-5) | BigInt(3)) == -5);
    CHECK((BigInt(-5) ^ BigInt(3)) == -8);
    CHECK((BigInt(-1) & BigInt(-1)) == -1);
    CHECK((BigInt(-1) ^ BigInt(-1)) == 0);
    CHECK((BigInt(-1) >> 1000) == -1);
    CHECK((BigInt(-5) >> 1) == -3);
    CHECK((BigInt(1) << 500).testBit(500));
    CHECK(!(BigInt(1) << 500).testBit(499));
    CHECK(BigInt(-1).testBit(10000));
    CHECK(BigInt(0).setBit(200).flipBit(200) == 0);
    CHECK(BigInt(0).setBit(200).clearBit(200) == 0);
    CHECK((BigInt(1) << 300).bitLength() == 301);
    CHECK((BigInt(1) << 300).trailingZeros() == 300);
    CHECK(((BigInt(1) << 300) - 1).popcount() == 300);

    // Math functions
    CHECK(gcd(BigInt(-48), BigInt(18)) == 6);
    CHECK(lcm(BigInt(12), BigInt(18)) == 36);
    CHECK(pow(BigInt(2), BigInt(128)) == (BigInt(1) << 128));
    CHECK(powMod(BigInt(2), BigInt(100), BigInt(1000000007)) == 976371285);
    CHECK(sqrt(BigInt("15241578750190521")) == 123456789);
    CHECK(fact(20) == BigInt("2432902008176640000"));
    CHECK(log2(BigInt(1024)) == 10);
    CHECK(log10(BigInt("10000000000")) == 10);
    CHECK(logwithbase(BigInt(81), BigInt(3)) == 4);
    CHECK(antilog2(BigInt(10)) == 1024);
    CHECK(antilog10(BigInt(5)) == 100000);
    CHECK(reverse(BigInt("-12340")) == -4321);
    CHECK(isPalindrome(BigInt("123454321")));
    CHECK(!isPalindrome(BigInt("123456")));
    CHECK(isPrime((BigInt(1) << 89) - 1));
    CHECK(isPrime((BigInt(1) << 107) - 1));
    CHECK(isPrime((BigInt(1) << 127) - 1));
    CHECK(!isPrime(BigInt(561)));
    CHECK(!isPrime(BigInt(1729)));
    CHECK(!isPrime(BigInt(41041)));

    // BigDecimal exactness, rounding modes, and cross-type interactions
    CHECK(BigDecimal(0.1) + BigDecimal(0.2) == BigDecimal("0.3"));
    CHECK(BigDecimal("1.0") == BigDecimal("1.00"));
    CHECK(BigDecimal("1.0") == BigInt(1));
    CHECK(BigInt(2) + 0.5 == BigDecimal("2.5"));
    CHECK(0.5 + BigInt(2) == BigDecimal("2.5"));
    CHECK(BigInt(10) / 4.0 == BigDecimal("2.5"));
    CHECK(BigInt(2) < 2.5);
    CHECK(BigInt(2) == 2.0);
    CHECK(BigDecimal("1.5") * BigInt(4) == 6);
    CHECK((BigDecimal(1) / BigDecimal(8)) == BigDecimal("0.125"));
    CHECK(BigDecimal(1).divideExact(BigDecimal(8)) == BigDecimal("0.125"));
    CHECK_THROWS(BigDecimal(1).divideExact(BigDecimal(3)));
    CHECK((BigDecimal("1.5") / BigDecimal("1e40")).toPlainString() ==
          "0.00000000000000000000000000000000000000015");
    CHECK(BigDecimal("2.5").setScale(0, RoundingMode::HALF_EVEN) == 2);
    CHECK(BigDecimal("3.5").setScale(0, RoundingMode::HALF_EVEN) == 4);
    CHECK(BigDecimal("2.5").setScale(0, RoundingMode::HALF_UP) == 3);
    CHECK(BigDecimal("2.5").setScale(0, RoundingMode::HALF_DOWN) == 2);
    CHECK(BigDecimal("-2.1").setScale(0, RoundingMode::FLOOR) == -3);
    CHECK(BigDecimal("-2.1").setScale(0, RoundingMode::CEILING) == -2);
    CHECK(BigDecimal("-2.9").setScale(0, RoundingMode::DOWN) == -2);
    CHECK(BigDecimal("-2.1").setScale(0, RoundingMode::UP) == -3);
    CHECK_THROWS(BigDecimal("2.1").setScale(0, RoundingMode::UNNECESSARY));
    CHECK(pow(BigDecimal("1.5"), 3) == BigDecimal("3.375"));
    CHECK(pow(BigDecimal("2"), -3) == BigDecimal("0.125"));
    BigDecimal s2 = sqrt(BigDecimal(2), 50);
    CHECK((s2 * s2 - BigDecimal(2)).abs() < BigDecimal("1e-48"));
    CHECK(BigDecimal::fromExactBinaryFloat(0.5) == BigDecimal("0.5"));

    // STL, streams, C FILE*, and BigNumIO
    std::vector<BigInt> vec;
    vec.push_back(BigInt(30));
    vec.push_back(BigInt(-5));
    vec.push_back(BigInt(10));
    vec.push_back(BigInt(0));
    std::sort(vec.begin(), vec.end());
    CHECK(vec[0] == -5 && vec[1] == 0 && vec[2] == 10 && vec[3] == 30);

    std::map<BigDecimal, std::string> mp;
    mp[BigDecimal("1.50")] = "one_half";
    CHECK(mp[BigDecimal("1.5")] == "one_half");

    std::unordered_map<BigInt, int> umap;
    umap[BigInt("123456789012345678901234567890")] = 77;
    CHECK(umap[BigInt("123456789012345678901234567890")] == 77);

    std::unordered_map<BigDecimal, int> dmap;
    dmap[BigDecimal("3.1400")] = 99;
    CHECK(dmap[BigDecimal("3.14")] == 99);

    std::ostringstream oss;
    oss << BigInt(255) << " " << std::hex << BigInt(255) << " " << std::dec << BigDecimal("12.34");
    CHECK(oss.str() == "255 ff 12.34");

#if __cplusplus >= 202002L && defined(__cpp_lib_format) && __cpp_lib_format >= 202110L
    CHECK(std::format("{}+{}", BigInt(123), BigDecimal("4.5")) == "123+4.5");
#endif

    // File & Binary I/O roundtrip (C++11 compatible paths)
    std::string prefix = temp_dir_prefix();
    std::string txt_file = prefix + "bignum_test_nums.txt";
    std::string bin_int_file = prefix + "bignum_test_big.bin";
    std::string bin_dec_file = prefix + "bignum_test_dec.bin";
    std::string c_fp_file = prefix + "bignum_test_fprint.txt";

    BigInt huge = pow(BigInt(1234567), BigInt(20));
    BigDecimal hdec("98765432109876543210.000123456789");
    std::vector<BigInt> lines_in;
    lines_in.push_back(BigInt(1));
    lines_in.push_back(huge);
    lines_in.push_back(BigInt(-42));
    CHECK(BigNumIO::writeLines(txt_file, lines_in));
    CHECK(BigNumIO::replaceLine(txt_file, 0, BigInt(999)));
    std::vector<BigInt> read_lines = BigNumIO::readBigIntLines(txt_file);
    CHECK(read_lines.size() == 3 && read_lines[0] == 999 && read_lines[1] == huge &&
          read_lines[2] == -42);

    CHECK(BigNumIO::writeBinaryFile(bin_int_file, huge));
    CHECK(BigNumIO::readBigIntBinaryFile(bin_int_file) == huge);
    CHECK(BigNumIO::writeBinaryFile(bin_dec_file, hdec));
    CHECK(BigNumIO::readBigDecimalBinaryFile(bin_dec_file) == hdec);

    char cbuf[128];
    size_t flen = BigNumIO::formatToBuffer(cbuf, sizeof(cbuf), hdec);
    CHECK(flen == hdec.toString().size() && std::string(cbuf) == hdec.toString());

    std::FILE* fp = std::fopen(c_fp_file.c_str(), "w");
    CHECK(fp != nullptr);
    CHECK(BigNumIO::fprint(fp, huge, "\n"));
    CHECK(BigNumIO::fprint(fp, hdec, "\n"));
    std::fclose(fp);
    std::vector<BigDecimal> fp_lines = BigNumIO::readBigDecimalLines(c_fp_file);
    CHECK(fp_lines.size() == 2 && fp_lines[0] == huge && fp_lines[1] == hdec);

    std::remove(txt_file.c_str());
    std::remove(bin_int_file.c_str());
    std::remove(bin_dec_file.c_str());
    std::remove(c_fp_file.c_str());

    // Very large unbalanced & balanced Karatsuba stress (up to ~3,800 decimal digits)
    BigInt big1 = pow(BigInt(123456789), BigInt(400));
    BigInt big2 = pow(BigInt(987654321), BigInt(120));
    BigInt prod = big1 * big2;
    std::pair<BigInt, BigInt> kqr1 = divmod(prod, big2);
    CHECK(kqr1.first == big1 && kqr1.second.isZero());
    std::pair<BigInt, BigInt> kqr2 = divmod(prod + 12345, big1);
    CHECK(kqr2.first == big2 && kqr2.second == 12345);
}

#if defined(__SIZEOF_INT128__)
void test_128bit_hardware_oracle(std::mt19937_64& rng) {
    for (int iter = 0; iter < 3000; ++iter) {
        int128_t a = 0;
        int128_t b = 0;
        if (rng() % 4 == 0) {
            a = static_cast<int128_t>(static_cast<int64_t>(rng()));
        } else {
            uint128_t lo = rng();
            uint128_t hi = rng() & ((1ULL << 54) - 1);
            int128_t v = static_cast<int128_t>((hi << 64) | lo);
            a = (rng() & 1) ? -v : v;
        }
        if (rng() % 4 == 0) {
            b = static_cast<int128_t>(static_cast<int64_t>(rng()));
        } else {
            uint128_t lo = rng();
            uint128_t hi = rng() & ((1ULL << 54) - 1);
            int128_t v = static_cast<int128_t>((hi << 64) | lo);
            b = (rng() & 1) ? -v : v;
        }
        if (b == 0) b = 1;
        BigInt ba(a);
        BigInt bb(b);

        CHECK((ba + bb) == BigInt(a + b));
        CHECK((ba - bb) == BigInt(a - b));
        CHECK((ba / bb) == BigInt(a / b));
        CHECK((ba % bb) == BigInt(a % b));
        CHECK((ba & bb) == BigInt(a & b));
        CHECK((ba | bb) == BigInt(a | b));
        CHECK((ba ^ bb) == BigInt(a ^ b));
        CHECK((~ba) == BigInt(~a));
        CHECK((ba < bb) == (a < b));
        CHECK((ba == bb) == (a == b));

        int64_t s1 = static_cast<int64_t>(rng());
        int64_t s2 = static_cast<int64_t>(rng());
        CHECK(BigInt(s1) * BigInt(s2) == BigInt(static_cast<int128_t>(s1) * static_cast<int128_t>(s2)));
    }
}
#endif

void test_large_bigint_invariants(std::mt19937_64& rng) {
    for (int iter = 0; iter < 5000; ++iter) {
        size_t limbs_a = (iter % 10 == 0) ? 48 : 10;
        size_t limbs_b = (iter % 10 == 0) ? 40 : 8;
        BigInt a = random_bigint(rng, limbs_a, true);
        BigInt b = random_bigint(rng, limbs_b, true);
        if (b.isZero()) b = 17;
        BigInt c = random_bigint(rng, 6, true);

        CHECK((a + b) - b == a);
        CHECK((a - b) + b == a);
        CHECK(a * b == b * a);
        if (iter % 5 == 0) {
            CHECK(a * (b + c) == a * b + a * c);
        }

        std::pair<BigInt, BigInt> qr = divmod(a, b);
        CHECK(qr.first * b + qr.second == a);
        CHECK(qr.second.abs() < b.abs());
        if (!qr.second.isZero()) CHECK(qr.second.sign() == a.sign());

        CHECK(((a & b) | (a ^ b)) == (a | b));
        CHECK(~(a & b) == ((~a) | (~b)));
        int shift = static_cast<int>(rng() % 200);
        CHECK(((a << shift) >> shift) == a);

        if (iter % 8 == 0) {
            CHECK(BigInt(a.toString(10), 10) == a);
            CHECK(BigInt(a.toString(16), 16) == a);
            CHECK(BigInt(a.toString(2), 2) == a);
        }

        if (iter % 20 == 0) {
            BigInt pos_a = a.abs();
            BigInt s = sqrt(pos_a);
            CHECK(s * s <= pos_a && (s + 1) * (s + 1) > pos_a);
            BigInt g = gcd(a, b);
            CHECK((a % g).isZero() && (b % g).isZero());
        }
    }
}

void test_bigdecimal_invariants(std::mt19937_64& rng) {
    for (int iter = 0; iter < 5000; ++iter) {
        BigDecimal x = random_bigdecimal(rng, 4, 30);
        BigDecimal y = random_bigdecimal(rng, 4, 30);
        BigDecimal z = random_bigdecimal(rng, 3, 20);
        if (y.isZero()) y = BigDecimal("1.25");

        CHECK((x + y) - y == x);
        CHECK(x * y == y * x);
        CHECK((x + y) * z == x * z + y * z);

        BigDecimal q = x.divideToIntegralValue(y);
        BigDecimal r = x % y;
        CHECK(q * y + r == x);
        CHECK(r.abs() < y.abs());

        if (iter % 4 == 0) {
            CHECK(BigDecimal(x.toString()) == x);
            BigInt ix = x.toBigInt();
            CHECK((ix + y) == (y + ix));
        }
    }
}

} // namespace

int main() {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng(0xDEADBEEFCAFEBABEULL);

    test_deterministic_edge_cases();
#if defined(__SIZEOF_INT128__)
    test_128bit_hardware_oracle(rng);
#endif
    test_large_bigint_invariants(rng);
    test_bigdecimal_invariants(rng);

    std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::cout << "===========================================\n";
    std::cout << "ALL BIGNUM TESTS PASSED! (C++ standard: " << __cplusplus << ")\n";
    std::cout << "Total verified assertions/cases: " << g_checks << "\n";
    std::cout << "Elapsed time: " << ms << " ms\n";
    std::cout << "===========================================\n";
    return 0;
}
