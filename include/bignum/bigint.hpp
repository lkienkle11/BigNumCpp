#pragma once

#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace bignum {

class BigDecimal;

template <typename T>
struct is_ext_integral : std::is_integral<T> {};

#if defined(__SIZEOF_INT128__)
template <>
struct is_ext_integral<__int128> : std::true_type {};
template <>
struct is_ext_integral<unsigned __int128> : std::true_type {};
#endif

template <typename T>
inline constexpr bool is_ext_integral_v = is_ext_integral<std::remove_cv_t<T>>::value;

template <typename T>
concept BigIntIntegral =
    is_ext_integral_v<T> && !std::same_as<std::remove_cv_t<T>, bool>;

template <typename T>
concept BigIntFloating = std::floating_point<std::remove_cv_t<T>>;

// Primitive-like arbitrary-precision signed integer:
// - 24-byte layout (matches std::vector size, zero heap allocations up to 128-bit)
// - Native base-2^64 limb arithmetic with __uint128_t hardware acceleration
// - 128-bit & 256-bit fast paths, Karatsuba multiplication, Knuth Algorithm D division
// - Infinite two's complement bitwise semantics
// - All internal representation fields are private
class BigInt {
private:
    static constexpr size_t kInlineLimbs = 2;

    // signed_len_ == 0 -> value is 0
    // signed_len_ >  0 -> positive, length = signed_len_
    // signed_len_ <  0 -> negative, length = -signed_len_
    int64_t signed_len_;

    union Storage {
        uint64_t sso[kInlineLimbs];
        struct {
            uint64_t* ptr;
            uint64_t cap;
        } heap;

        constexpr Storage() noexcept : sso{0, 0} {}
    } storage_;

    [[nodiscard]] constexpr size_t abs_len() const noexcept {
        return static_cast<size_t>(signed_len_ < 0 ? -signed_len_ : signed_len_);
    }

    [[nodiscard]] constexpr bool is_inline() const noexcept {
        return abs_len() <= kInlineLimbs;
    }

    [[nodiscard]] constexpr const uint64_t* limbs() const noexcept {
        return is_inline() ? storage_.sso : storage_.heap.ptr;
    }

    [[nodiscard]] constexpr uint64_t* limbs_mut() noexcept {
        return is_inline() ? storage_.sso : storage_.heap.ptr;
    }

    void ensure_capacity(size_t needed);
    void assign_limbs(int sign, const uint64_t* data, size_t len);
    void assign_owned_heap(int sign, uint64_t* ptr, size_t cap, size_t len) noexcept;
    void normalize_len(int sign, size_t len) noexcept;
    void copy_from(const BigInt& other);
    void parse_decimal(std::string_view sv);
    void parse_radix(std::string_view sv, int base);

    static int cmp_magnitude(const uint64_t* a, size_t alen,
                             const uint64_t* b, size_t blen) noexcept;
    static void add_magnitude(const uint64_t* a, size_t alen,
                              const uint64_t* b, size_t blen,
                              uint64_t* out, size_t& out_len) noexcept;
    static void sub_magnitude(const uint64_t* a, size_t alen,
                              const uint64_t* b, size_t blen,
                              uint64_t* out, size_t& out_len) noexcept;

    static BigInt add_slow(const BigInt& lhs, const BigInt& rhs);
    static BigInt sub_slow(const BigInt& lhs, const BigInt& rhs);
    static BigInt mul_slow(const BigInt& lhs, const BigInt& rhs);
    static std::pair<BigInt, BigInt> divmod_slow(const BigInt& lhs, const BigInt& rhs);

    friend class BigDecimal;
    friend struct BigNumIO;

public:
    // Constructors & Destructor
    constexpr BigInt() noexcept : signed_len_(0), storage_() {}

    template <BigIntIntegral T>
    constexpr BigInt(T value) noexcept : signed_len_(0), storage_() {
        using U = std::make_unsigned_t<std::remove_cv_t<T>>;
        if (value == 0) {
            return;
        }
        bool neg = false;
        U mag{};
        if constexpr (std::is_signed_v<std::remove_cv_t<T>>) {
            if (value < 0) {
                neg = true;
                mag = static_cast<U>(0) - static_cast<U>(value);
            } else {
                mag = static_cast<U>(value);
            }
        } else {
            mag = static_cast<U>(value);
        }

        if constexpr (sizeof(U) <= 8) {
            storage_.sso[0] = static_cast<uint64_t>(mag);
            signed_len_ = neg ? -1 : 1;
        } else {
            uint64_t lo = static_cast<uint64_t>(mag);
            uint64_t hi = static_cast<uint64_t>(mag >> 64);
            storage_.sso[0] = lo;
            if (hi == 0) {
                signed_len_ = neg ? -1 : 1;
            } else {
                storage_.sso[1] = hi;
                signed_len_ = neg ? -2 : 2;
            }
        }
    }

    explicit constexpr BigInt(bool value) noexcept : signed_len_(value ? 1 : 0), storage_() {
        storage_.sso[0] = value ? 1ULL : 0ULL;
    }

    BigInt(const char* s);
    BigInt(std::string_view sv);
    BigInt(const std::string& s);
    BigInt(std::string_view sv, int base);

    constexpr BigInt(const BigInt& other) : signed_len_(0), storage_() {
        if (std::is_constant_evaluated() || other.is_inline()) {
            signed_len_ = other.signed_len_;
            storage_.sso[0] = other.storage_.sso[0];
            storage_.sso[1] = other.storage_.sso[1];
        } else {
            copy_from(other);
        }
    }

    constexpr BigInt(BigInt&& other) noexcept : signed_len_(0), storage_() {
        if (other.is_inline()) {
            signed_len_ = other.signed_len_;
            storage_.sso[0] = other.storage_.sso[0];
            storage_.sso[1] = other.storage_.sso[1];
        } else {
            signed_len_ = other.signed_len_;
            storage_.heap.ptr = other.storage_.heap.ptr;
            storage_.heap.cap = other.storage_.heap.cap;
        }
        other.signed_len_ = 0;
        other.storage_.sso[0] = 0;
        other.storage_.sso[1] = 0;
    }

    constexpr ~BigInt() noexcept {
        if (!std::is_constant_evaluated()) {
            if (!is_inline()) {
                delete[] storage_.heap.ptr;
            }
        }
    }

    // Assignment
    BigInt& operator=(const BigInt& other);
    BigInt& operator=(BigInt&& other) noexcept;

    template <BigIntIntegral T>
    BigInt& operator=(T value) noexcept {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        signed_len_ = 0;
        storage_.sso[0] = 0;
        storage_.sso[1] = 0;
        if (value == 0) {
            return *this;
        }
        using U = std::make_unsigned_t<std::remove_cv_t<T>>;
        bool neg = false;
        U mag{};
        if constexpr (std::is_signed_v<std::remove_cv_t<T>>) {
            if (value < 0) {
                neg = true;
                mag = static_cast<U>(0) - static_cast<U>(value);
            } else {
                mag = static_cast<U>(value);
            }
        } else {
            mag = static_cast<U>(value);
        }
        if constexpr (sizeof(U) <= 8) {
            storage_.sso[0] = static_cast<uint64_t>(mag);
            signed_len_ = neg ? -1 : 1;
        } else {
            uint64_t lo = static_cast<uint64_t>(mag);
            uint64_t hi = static_cast<uint64_t>(mag >> 64);
            storage_.sso[0] = lo;
            if (hi == 0) {
                signed_len_ = neg ? -1 : 1;
            } else {
                storage_.sso[1] = hi;
                signed_len_ = neg ? -2 : 2;
            }
        }
        return *this;
    }

    BigInt& operator=(const char* s);
    BigInt& operator=(std::string_view sv);
    BigInt& operator=(const std::string& s);

    // State & inspection
    [[nodiscard]] constexpr bool isZero() const noexcept { return signed_len_ == 0; }
    [[nodiscard]] constexpr bool isNegative() const noexcept { return signed_len_ < 0; }
    [[nodiscard]] constexpr bool isPositive() const noexcept { return signed_len_ > 0; }
    [[nodiscard]] constexpr int sign() const noexcept {
        return signed_len_ > 0 ? 1 : (signed_len_ < 0 ? -1 : 0);
    }
    [[nodiscard]] constexpr bool isEven() const noexcept {
        return signed_len_ == 0 || (limbs()[0] & 1ULL) == 0ULL;
    }
    [[nodiscard]] constexpr bool isOdd() const noexcept {
        return signed_len_ != 0 && (limbs()[0] & 1ULL) == 1ULL;
    }
    [[nodiscard]] constexpr size_t limbCount() const noexcept { return abs_len(); }
    [[nodiscard]] size_t bitLength() const noexcept;
    [[nodiscard]] size_t popcount() const noexcept;
    [[nodiscard]] size_t trailingZeros() const noexcept;

    // Conversions
    [[nodiscard]] constexpr explicit operator bool() const noexcept { return signed_len_ != 0; }
    [[nodiscard]] int64_t toInt64() const noexcept;
    [[nodiscard]] uint64_t toUInt64() const noexcept;
#if defined(__SIZEOF_INT128__)
    [[nodiscard]] __int128 toInt128() const noexcept;
    [[nodiscard]] unsigned __int128 toUInt128() const noexcept;
#endif
    [[nodiscard]] double toDouble() const noexcept;
    [[nodiscard]] long double toLongDouble() const noexcept;
    [[nodiscard]] std::string toString(int base = 10) const;
    [[nodiscard]] std::string toHex() const { return toString(16); }
    [[nodiscard]] std::string toBinary() const { return toString(2); }
    [[nodiscard]] size_t hashCode() const noexcept;

    [[nodiscard]] explicit operator long long() const noexcept { return toInt64(); }
    [[nodiscard]] explicit operator unsigned long long() const noexcept { return toUInt64(); }
    [[nodiscard]] explicit operator double() const noexcept { return toDouble(); }
    [[nodiscard]] explicit operator long double() const noexcept { return toLongDouble(); }
    [[nodiscard]] explicit operator std::string() const { return toString(); }

    // Legacy / code-1 compatible accessors
    [[nodiscard]] long long longValue() const noexcept { return toInt64(); }
    [[nodiscard]] double doubleValue() const noexcept { return toDouble(); }
    [[nodiscard]] BigInt abs() const;

    // Unary & increment/decrement
    [[nodiscard]] constexpr BigInt operator+() const { return *this; }
    [[nodiscard]] BigInt operator-() const;
    BigInt& operator++();
    BigInt operator++(int);
    BigInt& operator--();
    BigInt operator--(int);

    // Compound assignment (BigInt)
    BigInt& operator+=(const BigInt& rhs);
    BigInt& operator-=(const BigInt& rhs);
    BigInt& operator*=(const BigInt& rhs);
    BigInt& operator/=(const BigInt& rhs);
    BigInt& operator%=(const BigInt& rhs);

    // Compound assignment (native integral fast paths)
    template <BigIntIntegral T>
    BigInt& operator+=(T rhs) {
        return *this += BigInt(rhs);
    }
    template <BigIntIntegral T>
    BigInt& operator-=(T rhs) {
        return *this -= BigInt(rhs);
    }
    template <BigIntIntegral T>
    BigInt& operator*=(T rhs);
    template <BigIntIntegral T>
    BigInt& operator/=(T rhs);
    template <BigIntIntegral T>
    BigInt& operator%=(T rhs);

    // Bitwise compound assignment (infinite two's complement)
    BigInt& operator&=(const BigInt& rhs);
    BigInt& operator|=(const BigInt& rhs);
    BigInt& operator^=(const BigInt& rhs);
    BigInt& operator<<=(int64_t shift);
    BigInt& operator>>=(int64_t shift);

    // Bitwise unary & helpers
    [[nodiscard]] BigInt operator~() const;
    [[nodiscard]] bool testBit(size_t index) const noexcept;
    [[nodiscard]] BigInt setBit(size_t index) const;
    [[nodiscard]] BigInt clearBit(size_t index) const;
    [[nodiscard]] BigInt flipBit(size_t index) const;

    // Binary arithmetic (BigInt <-> BigInt) with 64/128-bit inline fast paths
    [[nodiscard]] friend inline BigInt operator+(const BigInt& lhs, const BigInt& rhs) {
        if (lhs.signed_len_ == 0) return rhs;
        if (rhs.signed_len_ == 0) return lhs;
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            unsigned __int128 a =
                (static_cast<unsigned __int128>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                lhs.storage_.sso[0];
            unsigned __int128 b =
                (static_cast<unsigned __int128>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            if (lhs.signed_len_ > 0 && rhs.signed_len_ > 0) {
                unsigned __int128 sum = a + b;
                if (sum >= a) return BigInt(sum);
            } else if (lhs.signed_len_ < 0 && rhs.signed_len_ < 0) {
                unsigned __int128 sum = a + b;
                if (sum >= a) return -BigInt(sum);
            } else if (lhs.signed_len_ > 0) {
                if (a >= b) return BigInt(a - b);
                return -BigInt(b - a);
            } else {
                if (b >= a) return BigInt(b - a);
                return -BigInt(a - b);
            }
        }
#endif
        return add_slow(lhs, rhs);
    }

    [[nodiscard]] friend inline BigInt operator-(const BigInt& lhs, const BigInt& rhs) {
        if (rhs.signed_len_ == 0) return lhs;
        if (lhs.signed_len_ == 0) return -rhs;
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            unsigned __int128 a =
                (static_cast<unsigned __int128>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                lhs.storage_.sso[0];
            unsigned __int128 b =
                (static_cast<unsigned __int128>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            if (lhs.signed_len_ > 0 && rhs.signed_len_ < 0) {
                unsigned __int128 sum = a + b;
                if (sum >= a) return BigInt(sum);
            } else if (lhs.signed_len_ < 0 && rhs.signed_len_ > 0) {
                unsigned __int128 sum = a + b;
                if (sum >= a) return -BigInt(sum);
            } else if (lhs.signed_len_ > 0) {
                if (a >= b) return BigInt(a - b);
                return -BigInt(b - a);
            } else {
                if (b >= a) return BigInt(b - a);
                return -BigInt(a - b);
            }
        }
#endif
        return sub_slow(lhs, rhs);
    }

    [[nodiscard]] friend inline BigInt operator*(const BigInt& lhs, const BigInt& rhs) {
        if (lhs.signed_len_ == 0 || rhs.signed_len_ == 0) return BigInt();
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() == 1 && rhs.abs_len() == 1) {
            unsigned __int128 prod =
                static_cast<unsigned __int128>(lhs.storage_.sso[0]) *
                static_cast<unsigned __int128>(rhs.storage_.sso[0]);
            BigInt res(prod);
            if ((lhs.signed_len_ < 0) != (rhs.signed_len_ < 0))
                res.signed_len_ = -res.signed_len_;
            return res;
        }
#endif
        return mul_slow(lhs, rhs);
    }

    [[nodiscard]] friend inline std::pair<BigInt, BigInt> divmod(const BigInt& lhs, const BigInt& rhs) {
#if defined(__SIZEOF_INT128__)
        if (rhs.signed_len_ != 0 && lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            unsigned __int128 a =
                lhs.signed_len_ == 0
                    ? 0
                    : ((static_cast<unsigned __int128>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                       lhs.storage_.sso[0]);
            unsigned __int128 b =
                (static_cast<unsigned __int128>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            BigInt q(a / b);
            BigInt r(a % b);
            if ((lhs.signed_len_ < 0) != (rhs.signed_len_ < 0) && !q.isZero())
                q.signed_len_ = -q.signed_len_;
            if (lhs.signed_len_ < 0 && !r.isZero())
                r.signed_len_ = -r.signed_len_;
            return {std::move(q), std::move(r)};
        }
#endif
        return divmod_slow(lhs, rhs);
    }

    [[nodiscard]] friend inline BigInt operator/(const BigInt& lhs, const BigInt& rhs) {
        return divmod(lhs, rhs).first;
    }

    [[nodiscard]] friend inline BigInt operator%(const BigInt& lhs, const BigInt& rhs) {
        return divmod(lhs, rhs).second;
    }

    // Symmetric integral operators (avoid narrowing and ambiguity)
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator+(const BigInt& lhs, T rhs) { return lhs + BigInt(rhs); }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator+(T lhs, const BigInt& rhs) { return BigInt(lhs) + rhs; }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator-(const BigInt& lhs, T rhs) { return lhs - BigInt(rhs); }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator-(T lhs, const BigInt& rhs) { return BigInt(lhs) - rhs; }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator*(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res *= rhs;
        return res;
    }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator*(T lhs, const BigInt& rhs) {
        BigInt res = rhs;
        res *= lhs;
        return res;
    }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator/(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res /= rhs;
        return res;
    }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator/(T lhs, const BigInt& rhs) { return BigInt(lhs) / rhs; }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator%(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res %= rhs;
        return res;
    }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator%(T lhs, const BigInt& rhs) { return BigInt(lhs) % rhs; }

    // Bitwise binary operators
    friend BigInt operator&(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator|(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator^(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator<<(const BigInt& lhs, int64_t shift);
    friend BigInt operator>>(const BigInt& lhs, int64_t shift);

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator&(const BigInt& lhs, T rhs) { return lhs & BigInt(rhs); }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator&(T lhs, const BigInt& rhs) { return BigInt(lhs) & rhs; }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator|(const BigInt& lhs, T rhs) { return lhs | BigInt(rhs); }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator|(T lhs, const BigInt& rhs) { return BigInt(lhs) | rhs; }

    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator^(const BigInt& lhs, T rhs) { return lhs ^ BigInt(rhs); }
    template <BigIntIntegral T>
    [[nodiscard]] friend BigInt operator^(T lhs, const BigInt& rhs) { return BigInt(lhs) ^ rhs; }

    // Comparisons (BigInt <-> BigInt and BigInt <-> Integral)
    friend std::strong_ordering operator<=>(const BigInt& lhs, const BigInt& rhs) noexcept;
    friend bool operator==(const BigInt& lhs, const BigInt& rhs) noexcept;

    template <BigIntIntegral T>
    [[nodiscard]] friend std::strong_ordering operator<=>(const BigInt& lhs, T rhs) noexcept {
        return lhs <=> BigInt(rhs);
    }
    template <BigIntIntegral T>
    [[nodiscard]] friend bool operator==(const BigInt& lhs, T rhs) noexcept {
        return lhs == BigInt(rhs);
    }

    // Stream I/O
    friend std::ostream& operator<<(std::ostream& os, const BigInt& v);
    friend std::istream& operator>>(std::istream& is, BigInt& v);

    // Swap
    friend void swap(BigInt& a, BigInt& b) noexcept {
        BigInt tmp = std::move(a);
        a = std::move(b);
        b = std::move(tmp);
    }
};

// Free mathematical functions (available via ADL and bignum::)
[[nodiscard]] BigInt abs(const BigInt& v);
[[nodiscard]] BigInt gcd(BigInt a, BigInt b);
[[nodiscard]] BigInt lcm(const BigInt& a, const BigInt& b);
[[nodiscard]] BigInt pow(BigInt base, BigInt exp);
[[nodiscard]] BigInt powMod(BigInt base, BigInt exp, const BigInt& mod);
[[nodiscard]] BigInt sqrt(const BigInt& n);
[[nodiscard]] int64_t log2(const BigInt& n);
[[nodiscard]] int64_t log10(const BigInt& n);
[[nodiscard]] BigInt logwithbase(const BigInt& val, const BigInt& base);
[[nodiscard]] BigInt antilog2(const BigInt& exp);
[[nodiscard]] BigInt antilog10(const BigInt& exp);
[[nodiscard]] BigInt fact(int64_t n);
[[nodiscard]] BigInt fact(const BigInt& n);
[[nodiscard]] BigInt reverse(const BigInt& n);
[[nodiscard]] bool isPalindrome(const BigInt& n);
[[nodiscard]] bool isPrime(const BigInt& n);
[[nodiscard]] inline const BigInt& big_max(const BigInt& a, const BigInt& b) noexcept {
    return (a < b) ? b : a;
}
[[nodiscard]] inline const BigInt& big_min(const BigInt& a, const BigInt& b) noexcept {
    return (b < a) ? b : a;
}

template <BigIntIntegral T>
BigInt& BigInt::operator*=(T rhs) {
    using U = std::make_unsigned_t<std::remove_cv_t<T>>;
    if (rhs == 0 || signed_len_ == 0) {
        *this = BigInt();
        return *this;
    }
    if constexpr (sizeof(U) > 8) {
        *this = *this * BigInt(rhs);
        return *this;
    } else {
        bool neg = false;
        U mag{};
        if constexpr (std::is_signed_v<std::remove_cv_t<T>>) {
            if (rhs < 0) {
                neg = true;
                mag = static_cast<U>(0) - static_cast<U>(rhs);
            } else {
                mag = static_cast<U>(rhs);
            }
        } else {
            mag = static_cast<U>(rhs);
        }
        uint64_t scalar = static_cast<uint64_t>(mag);
        size_t len = abs_len();
#if defined(__SIZEOF_INT128__)
        if (len == 1) {
            unsigned __int128 prod = static_cast<unsigned __int128>(storage_.sso[0]) * scalar;
            int out_sign = (signed_len_ < 0) ^ neg ? -1 : 1;
            storage_.sso[0] = static_cast<uint64_t>(prod);
            uint64_t hi = static_cast<uint64_t>(prod >> 64);
            if (hi == 0) {
                signed_len_ = out_sign;
            } else {
                storage_.sso[1] = hi;
                signed_len_ = out_sign * 2;
            }
            return *this;
        }
#endif
        *this = *this * BigInt(rhs);
        return *this;
    }
}

template <BigIntIntegral T>
BigInt& BigInt::operator/=(T rhs) {
    *this = *this / BigInt(rhs);
    return *this;
}

template <BigIntIntegral T>
BigInt& BigInt::operator%=(T rhs) {
    *this = *this % BigInt(rhs);
    return *this;
}

} // namespace bignum
