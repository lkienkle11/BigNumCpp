#include "bigint.hpp"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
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

uint64_t g_scenarios = 0;
uint64_t g_assertions = 0;

#define CHECK(cond)                                                                             \
    do {                                                                                        \
        if (!(cond)) {                                                                          \
            std::cerr << "CHECK FAILED at line " << __LINE__ << ": " << #cond << "\n";          \
            std::abort();                                                                       \
        }                                                                                       \
        ++g_assertions;                                                                         \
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
        ++g_assertions;                                                                         \
    } while (0)

static_assert(sizeof(BigInt) == 24, "BigInt size check");
static_assert(sizeof(BigDecimal) == 32, "BigDecimal size check");
#if __cplusplus >= 202002L
constexpr BigInt kZero{};
static_assert(kZero.isZero(), "constexpr zero check");
#endif

BigInt random_bigint_bits(std::mt19937_64& rng, size_t max_bits, bool allow_negative = true) {
    size_t bits = (rng() % max_bits) + 1;
    size_t limbs = (bits + 63) / 64;
    std::string hex;
    hex.reserve(limbs * 16 + 2);
    if (allow_negative && (rng() & 1)) {
        hex.push_back('-');
    }
    static const char kHex[] = "0123456789abcdef";
    for (size_t i = 0; i < limbs * 16; ++i) {
        hex.push_back(kHex[rng() & 15]);
    }
    BigInt res(hex, 16);
    size_t shift = limbs * 64 - bits;
    if (shift > 0) res >>= static_cast<int64_t>(shift);
    return res;
}

BigDecimal random_bigdecimal_scaled(std::mt19937_64& rng, size_t max_bits, int64_t max_scale) {
    BigInt u = random_bigint_bits(rng, max_bits, true);
    int64_t s = static_cast<int64_t>(rng() % static_cast<uint64_t>(max_scale + 1));
    return BigDecimal(u, s);
}

std::string temp_dir_prefix() {
    const char* tmp = std::getenv("TMPDIR");
    std::string base = (tmp && tmp[0]) ? std::string(tmp) : std::string("/tmp");
    if (!base.empty() && base.back() != '/') base.push_back('/');
    return base;
}

// =========================================================================
// GROUP 1: 5,000+ Distinct String Parse Scenarios (valid + invalid)
// =========================================================================
void run_parse_string_scenarios(std::mt19937_64& rng) {
    // Fixed critical boundary & invalid parse cases
    CHECK(BigInt("0") == 0);
    CHECK(BigInt("+0") == 0);
    CHECK(BigInt("-0") == 0);
    CHECK(BigInt("00000000000000000000000000") == 0);
    CHECK(BigInt("-0000000000000000000000000") == 0);
    CHECK(BigInt("+-42") == -42);
    CHECK(BigInt("--42") == 42);
    CHECK(BigInt("0b11111111", 2) == 255);
    CHECK(BigInt("-0B101010", 2) == -42);
    CHECK(BigInt("0xDeadBeef", 16) == BigInt("3735928559"));
    CHECK(BigInt("-0X10000000000000000", 16) == -(BigInt(1) << 64));
    CHECK(BigInt("777", 8) == 511);
    CHECK(BigInt("zzzz", 36) == 36 * 36 * 36 * 36 - 1);

    CHECK_THROWS(BigInt(static_cast<const char*>(nullptr)));
    CHECK_THROWS(BigInt(""));
    CHECK_THROWS(BigInt("+"));
    CHECK_THROWS(BigInt("-"));
    CHECK_THROWS(BigInt(" 123"));
    CHECK_THROWS(BigInt("123 "));
    CHECK_THROWS(BigInt("12_34"));
    CHECK_THROWS(BigInt("12.34"));
    CHECK_THROWS(BigInt("0x"));
    CHECK_THROWS(BigInt("0b"));
    CHECK_THROWS(BigInt("0x1g", 16));
    CHECK_THROWS(BigInt("123", 1));
    CHECK_THROWS(BigInt("123", 37));

    CHECK(BigDecimal("0").toPlainString() == "0");
    CHECK(BigDecimal("-0.0000").toPlainString() == "0");
    CHECK(BigDecimal(".5") == BigDecimal("0.5"));
    CHECK(BigDecimal("-.5") == BigDecimal("-0.5"));
    CHECK(BigDecimal("+.25") == BigDecimal("0.25"));
    CHECK(BigDecimal("5.") == BigDecimal("5"));
    CHECK(BigDecimal("-5.") == BigDecimal("-5"));
    CHECK(BigDecimal("000123.45000") == BigDecimal("123.45"));
    CHECK(BigDecimal("1e5") == BigDecimal(100000));
    CHECK(BigDecimal("1E-5") == BigDecimal("0.00001"));
    CHECK(BigDecimal("1.2345e+2") == BigDecimal("123.45"));
    CHECK(BigDecimal("-0.000123e4") == BigDecimal("-1.23"));
    CHECK(BigDecimal("0.000e-999999") == 0);

    CHECK_THROWS(BigDecimal(static_cast<const char*>(nullptr)));
    CHECK_THROWS(BigDecimal(""));
    CHECK_THROWS(BigDecimal("+"));
    CHECK_THROWS(BigDecimal("-"));
    CHECK_THROWS(BigDecimal("."));
    CHECK_THROWS(BigDecimal("-."));
    CHECK_THROWS(BigDecimal("1.2.3"));
    CHECK_THROWS(BigDecimal("1e"));
    CHECK_THROWS(BigDecimal("1e+"));
    CHECK_THROWS(BigDecimal("1e1.5"));
    CHECK_THROWS(BigDecimal("1e99999999999999999999999"));
    CHECK_THROWS(BigDecimal(" 1.5"));
    CHECK_THROWS(BigDecimal("1.5 "));
    CHECK_THROWS(BigDecimal("abc"));
    g_scenarios += 40;

    // 1,500 distinct randomized BigInt decimal strings across 1..600 digits + leading zeros
    for (int i = 0; i < 1500; ++i) {
        size_t len = (i < 100) ? static_cast<size_t>((i % 45) + 1) : static_cast<size_t>((rng() % 500) + 1);
        std::string s;
        if (rng() & 1) s.push_back('-');
        else if (rng() % 5 == 0) s.push_back('+');
        size_t lead_z = rng() % 6;
        s.append(lead_z, '0');
        std::string core;
        core.reserve(len);
        core.push_back(static_cast<char>('1' + (rng() % 9)));
        for (size_t j = 1; j < len; ++j) {
            core.push_back(static_cast<char>('0' + (rng() % 10)));
        }
        s.append(core);
        BigInt v(s);
        std::string expected = (s[0] == '-') ? ("-" + core) : core;
        CHECK(v.toString() == expected);
        ++g_scenarios;
    }

    // 1,000 distinct radix strings (base 2, 8, 16, 36)
    static const int radices[4] = {2, 8, 16, 36};
    static const char kDigits[] = "0123456789abcdefghijklmnopqrstuvwxyz";
    for (int i = 0; i < 1000; ++i) {
        int base = radices[i & 3];
        size_t len = (rng() % 80) + 1;
        std::string s;
        bool neg = (rng() & 1) != 0;
        if (neg) s.push_back('-');
        if (base == 16 && (rng() & 1)) s.append("0x");
        if (base == 2 && (rng() & 1)) s.append("0b");
        std::string core;
        core.push_back(kDigits[1 + (rng() % static_cast<uint64_t>(base - 1))]);
        for (size_t j = 1; j < len; ++j) {
            core.push_back(kDigits[rng() % static_cast<uint64_t>(base)]);
        }
        s.append(core);
        BigInt v(s, base);
        std::string out = v.toString(base);
        std::string exp = neg ? ("-" + core) : core;
        CHECK(out == exp);
        ++g_scenarios;
    }

    // 1,500 distinct BigDecimal strings (scientific, dot variations, huge frac)
    for (int i = 0; i < 1500; ++i) {
        size_t int_d = rng() % 40;
        size_t frac_d = (i % 50 == 0) ? 300 : (rng() % 40);
        if (int_d == 0 && frac_d == 0) frac_d = 1;
        std::string s;
        if (rng() & 1) s.push_back('-');
        for (size_t j = 0; j < int_d; ++j) s.push_back(static_cast<char>('0' + (rng() % 10)));
        if (frac_d > 0) {
            s.push_back('.');
            for (size_t j = 0; j < frac_d; ++j) s.push_back(static_cast<char>('0' + (rng() % 10)));
        }
        int exp_v = static_cast<int>(rng() % 61) - 30;
        if (rng() & 1) {
            s.push_back((rng() & 1) ? 'e' : 'E');
            if (exp_v >= 0 && (rng() & 1)) s.push_back('+');
            s.append(std::to_string(exp_v));
        }
        BigDecimal d(s);
        CHECK(BigDecimal(d.toPlainString()) == d);
        CHECK(BigDecimal(d.toScientificString()) == d);
        ++g_scenarios;
    }

    // 1,000 corrupted invalid strings that must all throw
    for (int i = 0; i < 1000; ++i) {
        std::string bad = "1234567890";
        size_t pos = rng() % (bad.size() + 1);
        static const char bad_chars[] = {'a', 'Z', ' ', '_', '/', ':', '!', '@', '\t'};
        char ch = bad_chars[rng() % sizeof(bad_chars)];
        bad.insert(bad.begin() + static_cast<std::ptrdiff_t>(pos), ch);
        CHECK_THROWS(BigInt(bad));
        CHECK_THROWS(BigDecimal(bad));
        ++g_scenarios;
    }
}

// =========================================================================
// GROUP 2: 30,000 Distinct BigInt Arithmetic & Bitwise Scenarios (All Regimes)
// =========================================================================
void run_bigint_all_regimes_scenarios(std::mt19937_64& rng) {
#if defined(__SIZEOF_INT128__)
    // Regime A & B: 1..64 bits (5,000) & 65..128 bits (5,000) verified against __int128 hardware
    for (int i = 0; i < 10000; ++i) {
        size_t max_b = (i < 5000) ? 62 : 118;
        BigInt ba = random_bigint_bits(rng, max_b, true);
        BigInt bb = random_bigint_bits(rng, max_b, true);
        if (bb.isZero()) bb = 1;
        int128_t a = ba.toInt128();
        int128_t b = bb.toInt128();

        CHECK((ba + bb) == BigInt(a + b));
        CHECK((ba - bb) == BigInt(a - b));
        if (max_b <= 62) {
            CHECK((ba * bb) == BigInt(a * b));
        }
        CHECK((ba / bb) == BigInt(a / b));
        CHECK((ba % bb) == BigInt(a % b));
        CHECK((ba & bb) == BigInt(a & b));
        CHECK((ba | bb) == BigInt(a | b));
        CHECK((ba ^ bb) == BigInt(a ^ b));
        CHECK((~ba) == BigInt(~a));
        CHECK((ba < bb) == (a < b));
        ++g_scenarios;
    }
#endif

    // Regimes C, D, E, F: 129..512 bits (6,000), 513..2048 bits (6,000), >2048 bits (4,000), Unbalanced (4,000)
    static const size_t bit_caps[4] = {512, 2048, 6000, 4000};
    static const int counts[4] = {6000, 6000, 4000, 4000};
    for (int reg = 0; reg < 4; ++reg) {
        for (int i = 0; i < counts[reg]; ++i) {
            size_t ba_bits = bit_caps[reg];
            size_t bb_bits = (reg == 3) ? 180 : bit_caps[reg];
            BigInt a = random_bigint_bits(rng, ba_bits, true);
            BigInt b = random_bigint_bits(rng, bb_bits, true);
            if (b.isZero()) b = 19;

            // Varied operation selection across scenarios to keep execution fast yet thorough
            int kind = i % 5;
            if (kind == 0) {
                CHECK((a + b) - b == a);
                CHECK((a - b) + b == a);
                BigInt t = a;
                t += b;
                t -= b;
                CHECK(t == a);
            } else if (kind == 1) {
                CHECK(a * b == b * a);
                BigInt c = random_bigint_bits(rng, 256, true);
                CHECK(a * (b + c) == a * b + a * c);
            } else if (kind == 2) {
                std::pair<BigInt, BigInt> qr = divmod(a, b);
                CHECK(qr.first * b + qr.second == a);
                CHECK(qr.second.abs() < b.abs());
                if (!qr.second.isZero()) CHECK(qr.second.sign() == a.sign());
            } else if (kind == 3) {
                CHECK(((a & b) | (a ^ b)) == (a | b));
                CHECK(~(a & b) == ((~a) | (~b)));
                int sh = static_cast<int>((rng() % 300) + 1);
                CHECK(((a << sh) >> sh) == a);
                size_t bit_idx = static_cast<size_t>(rng() % 256);
                CHECK(a.flipBit(bit_idx).testBit(bit_idx) == !a.testBit(bit_idx));
            } else {
                CHECK(a.abs() >= 0);
                CHECK(copysign(a, b).isNegative() == (b.isNegative() && !a.isZero()));
                CHECK(fma(a, b, a) == a * b + a);
            }
            ++g_scenarios;
        }
    }

    // Pathological Knuth Algorithm D & SBO-Heap boundary thrashing
    for (int k = 2; k <= 20; ++k) {
        BigInt dv = (BigInt(0x8000000000000001ULL) << (64 * (k - 1))) - 1;
        BigInt du = (dv << (64 * k)) - 1;
        std::pair<BigInt, BigInt> qr = divmod(du, dv);
        CHECK(qr.first * dv + qr.second == du && qr.second >= 0 && qr.second < dv);
        ++g_scenarios;
    }
    BigInt edge = (BigInt(1) << 128) - 1;
    for (int i = 0; i < 1000; ++i) {
        edge += 2;
        edge -= 2;
        CHECK(edge.limbCount() == 2);
        ++g_scenarios;
    }
}

// =========================================================================
// GROUP 3: 25,000 Distinct BigDecimal, Rounding & Cross-Type Scenarios
// =========================================================================
void run_bigdecimal_scenarios(std::mt19937_64& rng) {
    // 5,000 float/double/long double exactness & conversion scenarios
    for (int i = 0; i < 5000; ++i) {
        double d = static_cast<double>(static_cast<int>(rng() % 20001) - 10000) /
                   static_cast<double>((rng() % 1000) + 1);
        BigDecimal bd(d);
        BigDecimal bdf(static_cast<float>(d));
        BigDecimal bdl(static_cast<long double>(d));
        CHECK(std::fabs(bd.toDouble() - d) <= 1e-12 * std::max(1.0, std::fabs(d)));
        CHECK(std::fabs(static_cast<double>(bdf.toDouble()) - static_cast<double>(static_cast<float>(d))) <=
              1e-5 * std::max(1.0, std::fabs(d)));
        CHECK(bdl.sign() == (d > 0 ? 1 : (d < 0 ? -1 : 0)));
        if (i < 500) {
            BigDecimal ex = BigDecimal::fromExactBinaryFloat(d);
            CHECK(std::fabs(ex.toDouble() - d) <= 1e-15 * std::max(1.0, std::fabs(d)));
        }
        ++g_scenarios;
    }

    // 5,000 RoundingMode scenarios across all 8 modes
    static const RoundingMode modes[7] = {
        RoundingMode::UP, RoundingMode::DOWN, RoundingMode::CEILING,
        RoundingMode::FLOOR, RoundingMode::HALF_UP, RoundingMode::HALF_DOWN,
        RoundingMode::HALF_EVEN
    };
    for (int i = 0; i < 5000; ++i) {
        int base_int = static_cast<int>(rng() % 200) - 100;
        int frac_hundredths = static_cast<int>(rng() % 100);
        std::ostringstream oss;
        if (base_int < 0) oss << '-';
        oss << std::abs(base_int) << '.' << std::setw(2) << std::setfill('0') << frac_hundredths;
        BigDecimal v(oss.str());
        RoundingMode m = modes[i % 7];
        BigDecimal r = v.setScale(0, m);
        CHECK((r - v).abs() < 1);
        if (frac_hundredths == 0) {
            CHECK(v.setScale(0, RoundingMode::UNNECESSARY) == v);
        } else {
            CHECK_THROWS(v.setScale(0, RoundingMode::UNNECESSARY));
        }
        ++g_scenarios;
    }

    // 10,000 arithmetic, scale gap, remainder, modf, cross-type BigInt <-> double <-> BigDecimal
    for (int i = 0; i < 10000; ++i) {
        BigDecimal x = random_bigdecimal_scaled(rng, 160, 40);
        BigDecimal y = random_bigdecimal_scaled(rng, 140, 40);
        if (y.isZero()) y = BigDecimal("1.25");

        int kind = i % 4;
        if (kind == 0) {
            CHECK((x + y) - y == x);
            CHECK((x - y) + y == x);
        } else if (kind == 1) {
            CHECK(x * y == y * x);
            BigDecimal z = random_bigdecimal_scaled(rng, 80, 15);
            CHECK(fma(x, y, z) == x * y + z);
        } else if (kind == 2) {
            BigDecimal q = x.divideToIntegralValue(y);
            BigDecimal r = fmod(x, y);
            CHECK(q * y + r == x && r.abs() < y.abs());
            BigDecimal rem_ieee = remainder(x, y);
            CHECK(rem_ieee.abs() * 2 <= y.abs());
        } else {
            BigDecimal ip;
            BigDecimal fp = modf(x, &ip);
            CHECK(ip + fp == x && fp.abs() < 1);
            BigInt ix = x.toBigInt();
            CHECK(ix + y == y + ix);
            CHECK((ix + 0.25) == BigDecimal(ix) + BigDecimal("0.25"));
            CHECK(bignum::min(ix, y) <= bignum::max(ix, y));
        }
        ++g_scenarios;
    }

    // 5,000 divideExact scenarios (2^a * 5^b vs non-terminating)
    for (int i = 0; i < 5000; ++i) {
        BigInt num = random_bigint_bits(rng, 128, true);
        int p2 = static_cast<int>(rng() % 8);
        int p5 = static_cast<int>(rng() % 6);
        BigInt den = (BigInt(1) << p2) * pow(BigInt(5), BigInt(p5));
        if (i % 2 == 0) {
            BigDecimal q = BigDecimal(num).divideExact(BigDecimal(den));
            CHECK(q * den == num);
        } else {
            BigInt bad_den = den * 3;
            if ((num % 3).isZero()) ++num;
            CHECK_THROWS(BigDecimal(num).divideExact(BigDecimal(bad_den)));
        }
        ++g_scenarios;
    }
}

// =========================================================================
// GROUP 4: 20,000 Transcendental, Trig, Hyperbolic, Log, Root & Math Scenarios
// =========================================================================
void run_math_scenarios(std::mt19937_64& rng) {
    // 2,000 Trig scenarios (sin, cos, tan, cot/cotan, sec, csc) incl. huge angles & BigInt overloads
    for (int i = 0; i < 2000; ++i) {
        BigDecimal x;
        if (i % 5 == 0) {
            // Huge angle where double loses all precision
            BigInt big_i = random_bigint_bits(rng, 90, true);
            x = BigDecimal(big_i) + BigDecimal("0.123456789");
        } else {
            int64_t m = static_cast<int64_t>(rng() % 200000) - 100000;
            x = BigDecimal(m) / 1000;
        }
        BigDecimal s = sin(x, 26);
        BigDecimal c = cos(x, 26);
        CHECK((s * s + c * c - BigDecimal(1)).abs() < BigDecimal("1e-24"));
        if (i % 4 == 0 && c.abs() > BigDecimal("0.05")) {
            BigDecimal t = tan(x, 26);
            CHECK((t - s.divide(c, 28, RoundingMode::HALF_EVEN)).abs() < BigDecimal("1e-23"));
            if (s.abs() > BigDecimal("0.05")) {
                BigDecimal ct = cotan(x, 26);
                CHECK((t * ct - BigDecimal(1)).abs() < BigDecimal("1e-22"));
                CHECK((sec(x, 24) * c - BigDecimal(1)).abs() < BigDecimal("1e-21"));
                CHECK((csc(x, 24) * s - BigDecimal(1)).abs() < BigDecimal("1e-21"));
            }
        }
        // BigInt direct overload check
        if (i % 20 == 0) {
            BigInt xi(static_cast<int64_t>(i + 1));
            CHECK((sin(xi, 24) * sin(xi, 24) + cos(xi, 24) * cos(xi, 24) - 1).abs() < BigDecimal("1e-22"));
        }
        ++g_scenarios;
    }

    // 2,000 Inverse Trig scenarios (asin, acos, atan, atan2, acot)
    for (int i = 0; i < 2000; ++i) {
        int64_t num = static_cast<int64_t>(rng() % 1998) - 999;
        BigDecimal u = BigDecimal(num) / 1000; // in [-0.999, 0.999]
        if (i % 3 == 0) {
            BigDecimal a = asin(u, 26);
            CHECK((sin(a, 26) - u).abs() < BigDecimal("1e-23"));
        } else if (i % 3 == 1) {
            BigDecimal a = acos(u, 26);
            CHECK((cos(a, 26) - u).abs() < BigDecimal("1e-23"));
        } else {
            BigDecimal big_u = u * BigDecimal((i % 9 == 2) ? 100000 : 10);
            BigDecimal a = atan(big_u, 26);
            CHECK((tan(a, 26) - big_u).abs() < BigDecimal("1e-18") * big_max(BigDecimal(1), big_u.abs()));
            CHECK((acot(big_u, 26) + a - pi(28) / 2).abs() < BigDecimal("1e-24"));
        }
        if (i % 5 == 0) {
            BigDecimal py = random_bigdecimal_scaled(rng, 20, 4);
            BigDecimal px = random_bigdecimal_scaled(rng, 20, 4);
            if (!px.isZero() || !py.isZero()) {
                BigDecimal ang = atan2(py, px, 24);
                CHECK(ang >= -pi(25) && ang <= pi(25));
            }
        }
        ++g_scenarios;
    }
    CHECK_THROWS(asin(BigDecimal("1.0001")));
    CHECK_THROWS(acos(BigDecimal("-1.0001")));
    CHECK_THROWS(atan2(BigDecimal(0), BigDecimal(0)));

    // 2,000 Hyperbolic & Inverse Hyperbolic scenarios (sinh, cosh, tanh, coth, asinh, acosh, atanh)
    for (int i = 0; i < 2000; ++i) {
        int64_t m = static_cast<int64_t>(rng() % 2000) - 1000;
        BigDecimal x = BigDecimal(m) / 200; // in [-5, 5]
        if (i % 2 == 0) {
            BigDecimal sh = sinh(x, 26);
            BigDecimal ch = cosh(x, 26);
            CHECK((ch * ch - sh * sh - BigDecimal(1)).abs() < BigDecimal("1e-21"));
            CHECK((asinh(sh, 26) - x).abs() < BigDecimal("1e-22"));
            if (!x.isZero()) {
                CHECK((tanh(x, 24) * coth(x, 24) - BigDecimal(1)).abs() < BigDecimal("1e-21"));
            }
        } else {
            BigDecimal ax = x.abs() + 1; // >= 1
            BigDecimal ac = acosh(ax, 26);
            CHECK((cosh(ac, 26) - ax).abs() < BigDecimal("1e-21"));
            BigDecimal u = x / 6; // |u| < 1
            BigDecimal at = atanh(u, 26);
            CHECK((tanh(at, 26) - u).abs() < BigDecimal("1e-22"));
        }
        ++g_scenarios;
    }
    CHECK_THROWS(coth(BigDecimal(0)));
    CHECK_THROWS(acosh(BigDecimal("0.9999")));
    CHECK_THROWS(atanh(BigDecimal(1)));
    CHECK_THROWS(atanh(BigDecimal(-1)));

    // 4,000 Exp, Expm1, Ln, Log1p, Log2, Log10, Pow scenarios (incl. tiny anti-cancellation & huge 1e500)
    for (int i = 0; i < 4000; ++i) {
        if (i % 4 == 0) {
            BigDecimal tiny("1e-25");
            tiny *= BigDecimal(static_cast<int64_t>((rng() % 900) + 1));
            BigDecimal e1 = expm1(tiny, 50);
            BigDecimal l1 = log1p(e1, 50);
            CHECK((l1 - tiny).abs() < BigDecimal("1e-48"));
        } else if (i % 4 == 1) {
            BigDecimal v = random_bigdecimal_scaled(rng, 40, 10).abs() + BigDecimal("0.01");
            BigDecimal l = ln(v, 28);
            CHECK((exp(l, 28) - v).abs() < BigDecimal("1e-22") * big_max(BigDecimal(1), v));
        } else if (i % 4 == 2) {
            int e = static_cast<int>((rng() % 400) + 1);
            BigDecimal p10 = BigDecimal(pow(BigInt(10), BigInt(e)));
            CHECK((log10(p10, 26) - BigDecimal(e)).abs() < BigDecimal("1e-22"));
            BigDecimal p2 = BigDecimal(BigInt(1) << e);
            CHECK((log2(p2, 26) - BigDecimal(e)).abs() < BigDecimal("1e-22"));
        } else {
            BigDecimal base = BigDecimal(static_cast<int>((rng() % 50) + 2)) / 10;
            BigDecimal ex = BigDecimal(static_cast<int>((rng() % 30) + 1)) / 10;
            BigDecimal r = pow(base, ex, 26);
            CHECK(r.isPositive());
        }
        ++g_scenarios;
    }

    // 5,000 Roots & Hypot & Rounding/Clamp/Min/Max scenarios (BigInt + BigDecimal)
    for (int i = 0; i < 5000; ++i) {
        BigInt n = random_bigint_bits(rng, 300, false);
        BigInt s = sqrt(n);
        CHECK(s * s <= n && (s + 1) * (s + 1) > n);

        BigInt sn = random_bigint_bits(rng, 250, true);
        BigInt c = cbrt(sn);
        if (sn >= 0) {
            CHECK(c * c * c <= sn && (c + 1) * (c + 1) * (c + 1) > sn);
        } else {
            CHECK(c * c * c >= sn && (c - 1) * (c - 1) * (c - 1) < sn);
        }

        if (i % 5 == 0) {
            BigDecimal dx = random_bigdecimal_scaled(rng, 40, 8);
            BigDecimal dy = random_bigdecimal_scaled(rng, 40, 8);
            BigDecimal h = hypot(dx, dy, 26);
            CHECK((h * h - (dx * dx + dy * dy)).abs() <
                  BigDecimal("1e-20") * big_max(BigDecimal(1), h * h));
            BigDecimal cd = cbrt(dx, 24);
            CHECK((cd * cd * cd - dx).abs() < BigDecimal("1e-18") * big_max(BigDecimal(1), dx.abs()));
            if (dx.isPositive()) {
                BigDecimal r5 = nthRoot(dx, 5, 24);
                CHECK((pow(r5, 5) - dx).abs() < BigDecimal("1e-16") * big_max(BigDecimal(1), dx));
            }
        }
        ++g_scenarios;
    }

    // 5,000 BigInt & BigDecimal min/max/clamp/ceil/floor/trunc/round/constants checks
    CHECK(pi(40).toString().rfind("3.141592653589793238462643383279502884197", 0) == 0);
    CHECK((tau(34) - pi(36) * 2).abs() < BigDecimal("1e-33"));
    CHECK(e_const(40).toString().rfind("2.718281828459045235360287471352662497757", 0) == 0);
    CHECK((phi(34) * phi(34) - phi(34) - 1).abs() < BigDecimal("1e-33"));
    for (int i = 0; i < 5000; ++i) {
        BigInt ia = random_bigint_bits(rng, 256, true);
        BigInt ib = random_bigint_bits(rng, 256, true);
        BigInt lo = bignum::min(ia, ib);
        BigInt hi = bignum::max(ia, ib);
        CHECK(lo <= hi);
        CHECK(bignum::clamp(ia + ib, lo, hi) >= lo && bignum::clamp(ia + ib, lo, hi) <= hi);
        CHECK(ceil(ia) == ia && floor(ia) == ia && trunc(ia) == ia && round(ia) == ia);
        CHECK(fdim(hi, lo) == hi - lo && fdim(lo, hi) == 0);
        ++g_scenarios;
    }
}

// =========================================================================
// GROUP 5: 20,000 Number Theory, STL Containers & File I/O Scenarios
// =========================================================================
void run_number_theory_stl_io_scenarios(std::mt19937_64& rng) {
    // 10,000 GCD, LCM, powMod, isPrime, factorial, reverse/palindrome scenarios
    for (int i = 0; i < 10000; ++i) {
        BigInt a = random_bigint_bits(rng, 180, true);
        BigInt b = random_bigint_bits(rng, 180, true);
        BigInt g = gcd(a, b);
        if (!a.isZero() || !b.isZero()) {
            CHECK((a % g).isZero() && (b % g).isZero());
            CHECK(gcd(a / g, b / g) == 1);
            CHECK(lcm(a, b) * g == a.abs() * b.abs());
        }
        if (i % 50 == 0) {
            // Fermat check against known large primes
            BigInt m61 = (BigInt(1) << 61) - 1;
            BigInt base = (a.abs() % (m61 - 2)) + 2;
            CHECK(powMod(base, m61 - 1, m61) == 1);
        }
        ++g_scenarios;
    }

    // Known primes, Carmichael, strong pseudoprimes, factorial, palindrome
    static const char* carmichaels[] = {"561", "1105", "1729", "2465", "2821", "6601", "8911", "41041", "341550071728321"};
    for (int i = 0; i < 9; ++i) {
        CHECK(!isPrime(BigInt(carmichaels[i])));
        ++g_scenarios;
    }
    CHECK(isPrime((BigInt(1) << 61) - 1));
    CHECK(isPrime((BigInt(1) << 89) - 1));
    CHECK(isPrime((BigInt(1) << 107) - 1));
    CHECK(isPrime((BigInt(1) << 127) - 1));
    CHECK(!isPrime(((BigInt(1) << 61) - 1) * ((BigInt(1) << 89) - 1)));
    CHECK(fact(20) == BigInt("2432902008176640000"));
    CHECK(isPalindrome(BigInt("12345678987654321")));
    CHECK(reverse(BigInt("-1234500")) == -54321);

    // 5,000 STL containers (sort, map, unordered_map, stream hex/oct/dec)
    std::unordered_map<BigInt, int> umap;
    std::unordered_map<BigDecimal, int> dmap;
    for (int i = 0; i < 5000; ++i) {
        BigInt v = random_bigint_bits(rng, 200, true);
        umap[v] = i;
        CHECK(umap[v] == i);
        BigDecimal d(v, static_cast<int64_t>(i % 15));
        dmap[d] = i;
        CHECK(dmap[d] == i);
        if (i % 100 == 0) {
            std::ostringstream oss;
            oss << std::hex << v;
            BigInt parsed(oss.str(), 16);
            CHECK(parsed == v);
        }
        ++g_scenarios;
    }

    // 5,000 Binary serialization & file I/O scenarios
    for (int i = 0; i < 4980; ++i) {
        BigInt v = random_bigint_bits(rng, 300, true);
        std::vector<uint8_t> bytes = BigNumIO::serialize(v);
        CHECK(BigNumIO::deserializeBigInt(bytes.data(), bytes.size()) == v);
        BigDecimal dv(v, static_cast<int64_t>(i % 25));
        std::vector<uint8_t> dbytes = BigNumIO::serialize(dv);
        CHECK(BigNumIO::deserializeBigDecimal(dbytes.data(), dbytes.size()) == dv);
        ++g_scenarios;
    }

    std::string prefix = temp_dir_prefix();
    std::string txt_file = prefix + "bignum_test_nums.txt";
    std::string bin_int_file = prefix + "bignum_test_big.bin";
    std::string bin_dec_file = prefix + "bignum_test_dec.bin";
    BigInt huge = pow(BigInt(1234567), BigInt(20));
    BigDecimal hdec("98765432109876543210.000123456789");
    std::vector<BigInt> lines_in;
    lines_in.push_back(BigInt(1));
    lines_in.push_back(huge);
    lines_in.push_back(BigInt(-42));
    CHECK(BigNumIO::writeLines(txt_file, lines_in));
    CHECK(BigNumIO::replaceLine(txt_file, 0, BigInt(999)));
    std::vector<BigInt> read_lines = BigNumIO::readBigIntLines(txt_file);
    CHECK(read_lines.size() == 3 && read_lines[0] == 999 && read_lines[1] == huge && read_lines[2] == -42);
    CHECK(BigNumIO::writeBinaryFile(bin_int_file, huge));
    CHECK(BigNumIO::readBigIntBinaryFile(bin_int_file) == huge);
    CHECK(BigNumIO::writeBinaryFile(bin_dec_file, hdec));
    CHECK(BigNumIO::readBigDecimalBinaryFile(bin_dec_file) == hdec);
    std::remove(txt_file.c_str());
    std::remove(bin_int_file.c_str());
    std::remove(bin_dec_file.c_str());
    g_scenarios += 20;
}

// =========================================================================
// BENCHMARKS (Happy cases + Adversarial Worst-Cases + Parse + Transcendental)
// =========================================================================
template <typename Fn>
void bench_case(volatile uint64_t& sink, const char* label, int iters, Fn fn) {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    uint64_t acc = fn(iters);
    std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    sink ^= acc;
    double ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    double ns_per_op = ns / static_cast<double>(iters);
    double ms_total = ns / 1e6;
    std::cout << "  " << std::left << std::setw(38) << label
              << std::right << std::setw(8) << iters << " ops | "
              << std::fixed << std::setprecision(2) << std::setw(8) << ms_total << " ms | "
              << std::setw(9) << ns_per_op << " ns/op\n";
}

struct BenchAdd64 {
    BigInt a, b;
    uint64_t operator()(int n) const {
        BigInt acc = a;
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) { acc += b; h ^= acc.toUInt64(); }
        return h;
    }
};
struct BenchMul64 {
    BigInt a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        BigInt x = a;
        for (int i = 0; i < n; ++i) { h ^= (x * b).toUInt64(); ++x; }
        return h;
    }
};
struct BenchDiv128 {
    BigInt a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        BigInt x = a;
        for (int i = 0; i < n; ++i) { h ^= (x / b).toUInt64(); ++x; }
        return h;
    }
};
struct BenchMulBig {
    BigInt a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h ^= (a * b).toUInt64();
        return h;
    }
};
struct BenchDivBig {
    BigInt a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h ^= divmod(a, b).first.toUInt64();
        return h;
    }
};
struct BenchGcdBig {
    BigInt a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h ^= gcd(a, b).toUInt64();
        return h;
    }
};
struct BenchToStrBig {
    BigInt a;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h += a.toString().size();
        return h;
    }
};
struct BenchParseInt {
    std::string s;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) { BigInt v(s); h ^= v.toUInt64(); }
        return h;
    }
};
struct BenchParseDec {
    std::string s;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) { BigDecimal v(s); h ^= v.unscaledValue().toUInt64(); }
        return h;
    }
};
struct BenchDecAdd {
    BigDecimal a, b;
    uint64_t operator()(int n) const {
        BigDecimal acc = a;
        for (int i = 0; i < n; ++i) acc += b;
        return acc.unscaledValue().toUInt64();
    }
};
struct BenchDecMul {
    BigDecimal a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h ^= (a * b).unscaledValue().toUInt64();
        return h;
    }
};
struct BenchDecDiv {
    BigDecimal a, b;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) h ^= (a / b).unscaledValue().toUInt64();
        return h;
    }
};
struct BenchTrig {
    BigDecimal x;
    int kind;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) {
            BigDecimal r = (kind == 0) ? sin(x, 34)
                         : (kind == 1 ? cos(x, 34)
                         : (kind == 2 ? tan(x, 34) : cot(x, 34)));
            h ^= r.unscaledValue().toUInt64();
        }
        return h;
    }
};
struct BenchAdvMath {
    BigDecimal x, y;
    int kind;
    uint64_t operator()(int n) const {
        uint64_t h = 0;
        for (int i = 0; i < n; ++i) {
            BigDecimal r = (kind == 0) ? ln(x, 34)
                         : (kind == 1 ? log10(x, 34)
                         : (kind == 2 ? exp(y, 34)
                         : (kind == 3 ? pow(x, y, 34)
                         : (kind == 4 ? atan(x, 34) : sinh(y, 34)))));
            h ^= r.unscaledValue().toUInt64();
        }
        return h;
    }
};

void run_benchmarks() {
    volatile uint64_t sink = 0;
    std::cout << "\n--- Core & Worst-Case Benchmarks ---\n";
    const BigInt a64(12345678901234567LL), b64(98765432109876543LL);
    const BigInt a128 = (BigInt(1) << 100) + 123456789ULL;
    const BigInt b128 = (BigInt(1) << 95) + 987654321ULL;

    bench_case(sink, "BigInt 64-bit += (dependent)", 1000000, BenchAdd64{a64, b64});
    bench_case(sink, "BigInt 64-bit * (64x64->128)", 1000000, BenchMul64{a64, b64});
    bench_case(sink, "BigInt 128-bit divmod", 500000, BenchDiv128{a128, b128});

    BigInt f0(0), f1(1);
    for (int i = 2; i <= 2000; ++i) { BigInt f2 = f0 + f1; f0 = std::move(f1); f1 = std::move(f2); }
    bench_case(sink, "Worst-case GCD (Fib 2000, 1999)", 500, BenchGcdBig{f1, f0});

    BigInt w20k_a(std::string(20000, '9')), w20k_b(std::string(20000, '8'));
    BigInt w40k_u = w20k_a * w20k_b;
    bench_case(sink, "Worst-case 20k x 20k digits mul", 50, BenchMulBig{w20k_a, w20k_b});
    bench_case(sink, "Worst-case 40k / 20k digits divmod", 50, BenchDivBig{w40k_u, w20k_a});
    bench_case(sink, "Worst-case 20k-digit toString(10)", 50, BenchToStrBig{w20k_a});

    std::cout << "\n--- Parse, BigDecimal & Transcendental Math Benchmarks ---\n";
    bench_case(sink, "Parse BigInt 19-digit (64-bit)", 500000, BenchParseInt{"1234567890123456789"});
    bench_case(sink, "Parse BigInt 38-digit (128-bit)", 500000, BenchParseInt{"12345678901234567890123456789012345678"});
    bench_case(sink, "Parse BigInt 20k-digit (D&C)", 50, BenchParseInt{std::string(20000, '9')});
    bench_case(sink, "Parse BigDecimal 30-digit + exp", 200000, BenchParseDec{"-1234567890.123456789012345e-12"});
    bench_case(sink, "Parse BigDecimal 2000-digit", 2000, BenchParseDec{"123." + std::string(1997, '4')});

    BigDecimal d1("123456789012345.6789012345"), d2("987654321098765.4321098765");
    bench_case(sink, "BigDecimal same-scale (+=)", 500000, BenchDecAdd{d1, d2});
    bench_case(sink, "BigDecimal mul (*)", 200000, BenchDecMul{d1, d2});
    bench_case(sink, "BigDecimal div (34-digit)", 20000, BenchDecDiv{d1, d2});

    BigDecimal huge_ang("1234567890123456789012345.6789");
    bench_case(sink, "BigDecimal sin(huge 29-digit) @34d", 200, BenchTrig{huge_ang, 0});
    bench_case(sink, "BigDecimal cos(huge 29-digit) @34d", 200, BenchTrig{huge_ang, 1});
    bench_case(sink, "BigDecimal tan(huge 29-digit) @34d", 100, BenchTrig{huge_ang, 2});
    bench_case(sink, "BigDecimal cot(huge 29-digit) @34d", 100, BenchTrig{huge_ang, 3});
    bench_case(sink, "BigDecimal ln(1e100) @34d", 200, BenchAdvMath{BigDecimal("1e100"), BigDecimal("2.5"), 0});
    bench_case(sink, "BigDecimal log10(1e500) @34d", 200, BenchAdvMath{BigDecimal("1e500"), BigDecimal("2.5"), 1});
    bench_case(sink, "BigDecimal exp(25.5) @34d", 200, BenchAdvMath{BigDecimal("10"), BigDecimal("25.5"), 2});
    bench_case(sink, "BigDecimal pow(3.5, 2.5) @34d", 100, BenchAdvMath{BigDecimal("3.5"), BigDecimal("2.5"), 3});
    bench_case(sink, "BigDecimal atan(123.45) @34d", 100, BenchAdvMath{BigDecimal("123.45"), BigDecimal("1"), 4});
    bench_case(sink, "BigDecimal sinh(12.5) @34d", 200, BenchAdvMath{BigDecimal("1"), BigDecimal("12.5"), 5});
    (void)sink;
}

} // namespace

int main() {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng(0xDEADBEEFCAFEBABEULL);

    run_parse_string_scenarios(rng);
    run_bigint_all_regimes_scenarios(rng);
    run_bigdecimal_scenarios(rng);
    run_math_scenarios(rng);
    run_number_theory_stl_io_scenarios(rng);

    std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    std::cout << "=================================================================\n";
    std::cout << "ALL BIGNUM TESTS PASSED! (C++ standard: " << __cplusplus << ")\n";
    std::cout << "Distinct scenarios executed: " << g_scenarios << "\n";
    std::cout << "Total verified assertions:   " << g_assertions << "\n";
    std::cout << "Total test suite time:       " << ms << " ms\n";
    std::cout << "=================================================================\n";

    run_benchmarks();
    return 0;
}
