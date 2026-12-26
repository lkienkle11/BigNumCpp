#include "bignum/bigint.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace bignum {

namespace {

uint64_t extract_shifted_u64(const BigInt& v, size_t shift_bits, size_t len, const uint64_t* p) noexcept {
    (void)v;
    size_t w = shift_bits / 64;
    int r = static_cast<int>(shift_bits % 64);
    uint64_t lo = (w < len) ? p[w] : 0ULL;
    if (r == 0) return lo;
    uint64_t hi = (w + 1 < len) ? p[w + 1] : 0ULL;
    return (lo >> r) | (hi << (64 - r));
}

uint64_t gcd64(uint64_t a, uint64_t b) noexcept {
    while (b != 0) {
        uint64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

uint64_t isqrt64(uint64_t n) noexcept {
    if (n < 2) return n;
    uint64_t x = static_cast<uint64_t>(std::sqrt(static_cast<double>(n)));
    if (x == 0) x = 1;
    // Correct any rare IEEE-754 double rounding at 53+ bits
    while (x > n / x) --x;
    while ((x + 1) <= n / (x + 1)) ++x;
    return x;
}

uint64_t icbrt64(uint64_t n) noexcept {
    if (n < 2) return n;
    uint64_t x = static_cast<uint64_t>(std::cbrt(static_cast<double>(n)));
    if (x == 0) x = 1;
    while (x > n / x || (x * x) > n / x) --x;
    while ((x + 1) <= n / (x + 1) && ((x + 1) * (x + 1)) <= n / (x + 1)) ++x;
    return x;
}

uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t mod) noexcept {
    uint64_t hi = 0;
    uint64_t lo = detail::mul_u64(a, b, hi);
    if (hi == 0) return lo % mod;
    if (hi < mod) {
        uint64_t rem = 0;
        detail::divmod_u128_u64(hi, lo, mod, rem);
        return rem;
    }
    // General fallback if a or b >= mod (reduce inputs first)
    a %= mod;
    b %= mod;
    lo = detail::mul_u64(a, b, hi);
    uint64_t rem = 0;
    detail::divmod_u128_u64(hi, lo, mod, rem);
    return rem;
}

uint64_t powmod64(uint64_t base, uint64_t exp, uint64_t mod) noexcept {
    if (mod == 1) return 0;
    base %= mod;
    uint64_t res = 1;
    while (exp > 0) {
        if (exp & 1ULL) res = mulmod64(res, base, mod);
        exp >>= 1;
        if (exp > 0) base = mulmod64(base, base, mod);
    }
    return res;
}

} // namespace

BigInt abs(const BigInt& v) { return v.abs(); }

// Hybrid 64-bit Hardware Euclid + Knuth/Lehmer 64-bit Register Co-factor GCD
BigInt gcd(BigInt a, BigInt b) {
    a = a.abs();
    b = b.abs();
    if (a.isZero()) return b;
    if (b.isZero()) return a;
    if (a < b) swap(a, b);

    while (a.limbCount() > 1 && !b.isZero()) {
        if (b.limbCount() <= 1) {
            uint64_t vb = b.toUInt64();
            uint64_t va = static_cast<uint64_t>((a % BigInt(vb)).toUInt64());
            return BigInt(gcd64(va, vb));
        }

        size_t bits = a.bitLength();
        size_t shift = bits - 62;
        uint64_t x = extract_shifted_u64(a, shift, a.abs_len(), a.limbs());
        uint64_t y = extract_shifted_u64(b, shift, b.abs_len(), b.limbs());

        if (y == 0) {
            a %= b;
            if (a < b) swap(a, b);
            continue;
        }

        uint64_t u00 = 1, u01 = 0, u10 = 0, u11 = 1;
        bool parity = false;
        uint64_t x_cur = x, y_cur = y;
        const uint64_t kMaxCoeff = 1ULL << 30;

        while (true) {
            uint64_t q_lo = 0, q_hi = 0;
            if (!parity) {
                if (y_cur <= u10) break;
                uint64_t num_lo = (x_cur >= u01) ? (x_cur - u01) : 0ULL;
                q_lo = num_lo / (y_cur + u11);
                q_hi = (x_cur + u00) / (y_cur - u10);
            } else {
                if (y_cur <= u11) break;
                uint64_t num_lo = (x_cur >= u00) ? (x_cur - u00) : 0ULL;
                q_lo = num_lo / (y_cur + u10);
                q_hi = (x_cur + u01) / (y_cur - u11);
            }
            if (q_lo == 0 || q_lo != q_hi) break;
            if (q_lo >= kMaxCoeff ||
                (u10 != 0 && q_lo > kMaxCoeff / u10) ||
                (u11 != 0 && q_lo > kMaxCoeff / u11)) {
                break;
            }
            uint64_t next_u10 = u00 + q_lo * u10;
            uint64_t next_u11 = u01 + q_lo * u11;
            u00 = u10;
            u01 = u11;
            u10 = next_u10;
            u11 = next_u11;
            uint64_t rem = x_cur - q_lo * y_cur;
            x_cur = y_cur;
            y_cur = rem;
            parity = !parity;
            if (u10 >= kMaxCoeff || u11 >= kMaxCoeff) break;
        }

        if (u01 == 0 && u10 == 0) {
            a %= b;
            if (a < b) swap(a, b);
        } else {
            BigInt na, nb;
            if (!parity) {
                na = a * u00 - b * u01;
                nb = b * u11 - a * u10;
            } else {
                na = b * u01 - a * u00;
                nb = a * u10 - b * u11;
            }
            a = std::move(na);
            b = std::move(nb);
            if (a < b) swap(a, b);
        }
    }

    if (b.isZero()) return a;
    return BigInt(gcd64(a.toUInt64(), b.toUInt64()));
}

BigInt lcm(const BigInt& a, const BigInt& b) {
    if (a.isZero() || b.isZero()) return BigInt();
    return (a.abs() / gcd(a, b)) * b.abs();
}

BigInt pow(BigInt base, BigInt exp) {
    if (exp.isNegative()) {
        throw std::invalid_argument("Negative exponent in BigInt pow");
    }
    if (exp.isZero()) return BigInt(1);
    if (base.isZero()) return BigInt(0);
    if (base == 1) return BigInt(1);
    if (base == -1) return exp.isEven() ? BigInt(1) : BigInt(-1);

    BigInt res(1);
    while (!exp.isZero()) {
        if (exp.isOdd()) {
            res *= base;
        }
        exp >>= 1;
        if (!exp.isZero()) {
            base *= base;
        }
    }
    return res;
}

BigInt powMod(BigInt base, BigInt exp, const BigInt& mod) {
    if (mod <= 0) {
        throw std::invalid_argument("Modulus must be positive in powMod");
    }
    if (exp.isNegative()) {
        throw std::invalid_argument("Negative exponent in powMod");
    }
    if (mod == 1) return BigInt(0);
    if (mod.limbCount() == 1 && exp.limbCount() == 1) {
        uint64_t m64 = mod.toUInt64();
        uint64_t b64 = (base % mod).toUInt64();
        if (base.isNegative() && b64 > 0) b64 = m64 - b64;
        return BigInt(powmod64(b64, exp.toUInt64(), m64));
    }
    base %= mod;
    if (base.isNegative()) base += mod;

    BigInt res(1);
    while (!exp.isZero()) {
        if (exp.isOdd()) {
            res = (res * base) % mod;
        }
        exp >>= 1;
        if (!exp.isZero()) {
            base = (base * base) % mod;
        }
    }
    return res;
}

BigInt sqrt(const BigInt& n) {
    if (n.isNegative()) {
        throw std::domain_error("sqrt of negative BigInt");
    }
    if (n.isZero()) return BigInt(0);
    if (n < 4) return BigInt(1);
    if (n.limbCount() == 1) {
        return BigInt(isqrt64(n.toUInt64()));
    }

    // 52-bit IEEE-754 seed cuts ~5-6 Newton divisions on multi-limb inputs
    size_t bits = n.bitLength();
    size_t even_shift = ((bits - 52) + 1) & ~size_t(1); // even bit count so shift/2 is exact
    uint64_t top = extract_shifted_u64(n, even_shift, n.abs_len(), n.limbs());
    BigInt x = BigInt(isqrt64(top) + 1) << static_cast<int64_t>(even_shift / 2);
    BigInt y = (x + n / x) >> 1;
    while (y < x) {
        x = std::move(y);
        y = (x + n / x) >> 1;
    }
    return x;
}

BigInt cbrt(const BigInt& n) {
    if (n.isZero()) return BigInt(0);
    if (n.isNegative()) return -cbrt(-n);
    if (n < 8) return BigInt(1);
    if (n.limbCount() == 1) {
        return BigInt(icbrt64(n.toUInt64()));
    }
    size_t bits = n.bitLength();
    size_t trip_shift = (bits > 54) ? (((bits - 54) / 3) * 3) : 0;
    uint64_t top = extract_shifted_u64(n, trip_shift, n.abs_len(), n.limbs());
    BigInt x = BigInt(icbrt64(top) + 1) << static_cast<int64_t>(trip_shift / 3);
    while (true) {
        BigInt y = (x * 2 + n / (x * x)) / 3;
        if (y >= x) break;
        x = std::move(y);
    }
    return x;
}

int64_t log2(const BigInt& n) {
    if (n <= 0) {
        throw std::domain_error("log2 of non-positive BigInt");
    }
    return static_cast<int64_t>(n.bitLength() - 1);
}

int64_t log10(const BigInt& n) {
    if (n <= 0) {
        throw std::domain_error("log10 of non-positive BigInt");
    }
    if (n.limbCount() == 1) {
        uint64_t v = n.toUInt64();
        int64_t d = 0;
        while (v >= 10000ULL) { v /= 10000ULL; d += 4; }
        while (v >= 10ULL) { v /= 10ULL; ++d; }
        return d;
    }
#if BIGNUM_HAS_INT128
    if (n.limbCount() == 2) {
        uint128_t v = n.toUInt128();
        int64_t d = 0;
        while (v >= 10000000000000000000ULL) { v /= 10000000000000000000ULL; d += 19; }
        uint64_t lo = static_cast<uint64_t>(v);
        while (lo >= 10000ULL) { lo /= 10000ULL; d += 4; }
        while (lo >= 10ULL) { lo /= 10ULL; ++d; }
        return d;
    }
#endif
    return static_cast<int64_t>(n.toString(10).size() - 1);
}

BigInt logwithbase(const BigInt& val, const BigInt& base) {
    if (val <= 0 || base <= 1) {
        throw std::domain_error("Invalid arguments to logwithbase");
    }
    if (base == 2) return BigInt(log2(val));
    int64_t k = 0;
    BigInt cur(1);
    while (cur * base <= val) {
        cur *= base;
        ++k;
    }
    return BigInt(k);
}

BigInt antilog2(const BigInt& exp) {
    if (exp.isNegative()) {
        throw std::invalid_argument("Negative exponent in antilog2");
    }
    return BigInt(1) << exp.toInt64();
}

BigInt antilog10(const BigInt& exp) {
    return pow(BigInt(10), exp);
}

BigInt fact(int64_t n) {
    if (n < 0) {
        throw std::domain_error("Factorial of negative integer");
    }
    BigInt res(1);
    for (int64_t i = 2; i <= n; ++i) {
        res *= i;
    }
    return res;
}

BigInt fact(const BigInt& n) {
    if (n.isNegative()) {
        throw std::domain_error("Factorial of negative BigInt");
    }
    if (n <= 1000000) {
        return fact(n.toInt64());
    }
    throw std::overflow_error("Factorial argument too large");
}

BigInt reverse(const BigInt& n) {
    std::string s = n.abs().toString();
    std::reverse(s.begin(), s.end());
    BigInt res(s);
    return n.isNegative() ? -res : res;
}

bool isPalindrome(const BigInt& n) {
    std::string s = n.abs().toString();
    return std::equal(s.begin(), s.begin() + static_cast<std::ptrdiff_t>(s.size() / 2), s.rbegin());
}

bool isPrime(const BigInt& n) {
    if (n < 2) return false;
    static const int small_primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n.limbCount() == 1) {
        uint64_t nv = n.toUInt64();
        for (int p : small_primes) {
            if (nv == static_cast<uint64_t>(p)) return true;
            if (nv % static_cast<uint64_t>(p) == 0) return false;
        }
        uint64_t d = nv - 1;
        int s = detail::ctz64(d);
        d >>= s;
        for (int a : small_primes) {
            if (static_cast<uint64_t>(a) >= nv) break;
            uint64_t x = powmod64(static_cast<uint64_t>(a), d, nv);
            if (x == 1 || x == nv - 1) continue;
            bool composite = true;
            for (int r = 1; r < s; ++r) {
                x = mulmod64(x, x, nv);
                if (x == nv - 1) {
                    composite = false;
                    break;
                }
            }
            if (composite) return false;
        }
        return true;
    }
    for (int p : small_primes) {
        if ((n % p).isZero()) return false;
    }
    BigInt d = n - 1;
    size_t s = d.trailingZeros();
    d >>= static_cast<int64_t>(s);

    for (int a : small_primes) {
        BigInt x = powMod(BigInt(a), d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (size_t r = 1; r < s; ++r) {
            x = (x * x) % n;
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

} // namespace bignum
