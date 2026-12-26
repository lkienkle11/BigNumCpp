#pragma once

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <type_traits>
#include <utility>

#if __cplusplus >= 201703L
#include <string_view>
#define BIGNUM_NODISCARD [[nodiscard]]
#else
#define BIGNUM_NODISCARD
#endif

#if __cplusplus >= 202002L
#define BIGNUM_CONSTEXPR_DTOR constexpr
#else
#define BIGNUM_CONSTEXPR_DTOR
#endif

namespace bignum {

class BigDecimal;

#if defined(__SIZEOF_INT128__)
__extension__ typedef __int128 int128_t;
__extension__ typedef unsigned __int128 uint128_t;
#endif

template <typename T>
struct is_ext_integral : std::is_integral<T> {};

template <typename T>
struct is_ext_signed : std::is_signed<T> {};

template <typename T>
struct make_ext_unsigned {
    typedef typename std::make_unsigned<T>::type type;
};

#if defined(__SIZEOF_INT128__)
template <>
struct is_ext_integral<int128_t> : std::true_type {};
template <>
struct is_ext_integral<uint128_t> : std::true_type {};

template <>
struct is_ext_signed<int128_t> : std::true_type {};
template <>
struct is_ext_signed<uint128_t> : std::false_type {};

template <>
struct make_ext_unsigned<int128_t> {
    typedef uint128_t type;
};
template <>
struct make_ext_unsigned<uint128_t> {
    typedef uint128_t type;
};
#endif

template <typename T>
struct is_bigint_integral {
    typedef typename std::remove_cv<T>::type Raw;
    static const bool value =
        is_ext_integral<Raw>::value && !std::is_same<Raw, bool>::value;
};

template <typename T>
struct is_bigint_floating {
    typedef typename std::remove_cv<T>::type Raw;
    static const bool value = std::is_floating_point<Raw>::value;
};

template <typename T>
using EnableIfIntegral = typename std::enable_if<is_bigint_integral<T>::value, int>::type;

template <typename T>
using EnableIfFloating = typename std::enable_if<is_bigint_floating<T>::value, int>::type;

template <typename T>
using EnableIfArithmetic = typename std::enable_if<
    is_bigint_integral<T>::value || is_bigint_floating<T>::value, int>::type;

// Primitive-like arbitrary-precision signed integer (C++11+ compatible):
// - 24-byte layout (matches std::vector size, zero heap allocations up to 128-bit)
// - Native base-2^64 limb arithmetic with 128-bit hardware acceleration
// - 128-bit & 256-bit fast paths, Karatsuba multiplication, Knuth Algorithm D division
// - Infinite two's complement bitwise semantics
// - All internal representation fields are private
class BigInt {
private:
    static const size_t kInlineLimbs = 2;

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
        constexpr Storage(uint64_t lo) noexcept : sso{lo, 0} {}
    } storage_;

    constexpr size_t abs_len() const noexcept {
        return static_cast<size_t>(signed_len_ < 0 ? -signed_len_ : signed_len_);
    }

    constexpr bool is_inline() const noexcept {
        return abs_len() <= kInlineLimbs;
    }

    const uint64_t* limbs() const noexcept {
        return is_inline() ? storage_.sso : storage_.heap.ptr;
    }

    uint64_t* limbs_mut() noexcept {
        return is_inline() ? storage_.sso : storage_.heap.ptr;
    }

    void ensure_capacity(size_t needed);
    void assign_limbs(int sign, const uint64_t* data, size_t len);
    void assign_owned_heap(int sign, uint64_t* ptr, size_t cap, size_t len) noexcept;
    void normalize_len(int sign, size_t len) noexcept;
    void copy_from(const BigInt& other);
    void parse_decimal(const char* data, size_t len);
    void parse_radix(const char* data, size_t len, int base);

    template <typename T>
    void assign_integral_value(T value) noexcept {
        typedef typename std::remove_cv<T>::type Raw;
        typedef typename make_ext_unsigned<Raw>::type U;
        if (value == 0) {
            return;
        }
        bool neg = false;
        U mag = 0;
        if (is_ext_signed<Raw>::value) {
            if (value < 0) {
                neg = true;
                mag = static_cast<U>(0) - static_cast<U>(value);
            } else {
                mag = static_cast<U>(value);
            }
        } else {
            mag = static_cast<U>(value);
        }

        if (sizeof(U) <= 8) {
            storage_.sso[0] = static_cast<uint64_t>(mag);
            signed_len_ = neg ? -1 : 1;
        } else {
#if defined(__SIZEOF_INT128__)
            uint128_t mag128 = static_cast<uint128_t>(mag);
            uint64_t lo = static_cast<uint64_t>(mag128);
            uint64_t hi = static_cast<uint64_t>(mag128 >> 64);
#else
            uint64_t lo = static_cast<uint64_t>(mag);
            uint64_t hi = 0;
#endif
            storage_.sso[0] = lo;
            if (hi == 0) {
                signed_len_ = neg ? -1 : 1;
            } else {
                storage_.sso[1] = hi;
                signed_len_ = neg ? -2 : 2;
            }
        }
    }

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

    template <typename T, EnableIfIntegral<T> = 0>
    BigInt(T value) noexcept : signed_len_(0), storage_() {
        assign_integral_value(value);
    }

    explicit constexpr BigInt(bool value) noexcept
        : signed_len_(value ? 1 : 0), storage_(value ? 1ULL : 0ULL) {}

    BigInt(const char* s);
    BigInt(const std::string& s);
    BigInt(const std::string& s, int base);
    BigInt(const char* s, int base);
#if __cplusplus >= 201703L
    BigInt(std::string_view sv);
    BigInt(std::string_view sv, int base);
#endif

    BigInt(const BigInt& other) : signed_len_(0), storage_() {
        if (other.is_inline()) {
            signed_len_ = other.signed_len_;
            storage_.sso[0] = other.storage_.sso[0];
            storage_.sso[1] = other.storage_.sso[1];
        } else {
            copy_from(other);
        }
    }

    BigInt(BigInt&& other) noexcept : signed_len_(0), storage_() {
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

    BIGNUM_CONSTEXPR_DTOR ~BigInt() noexcept {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
    }

    // Assignment
    BigInt& operator=(const BigInt& other);
    BigInt& operator=(BigInt&& other) noexcept;

    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator=(T value) noexcept {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        signed_len_ = 0;
        storage_.sso[0] = 0;
        storage_.sso[1] = 0;
        assign_integral_value(value);
        return *this;
    }

    BigInt& operator=(const char* s);
    BigInt& operator=(const std::string& s);
#if __cplusplus >= 201703L
    BigInt& operator=(std::string_view sv);
#endif

    // State & inspection
    BIGNUM_NODISCARD constexpr bool isZero() const noexcept { return signed_len_ == 0; }
    BIGNUM_NODISCARD constexpr bool isNegative() const noexcept { return signed_len_ < 0; }
    BIGNUM_NODISCARD constexpr bool isPositive() const noexcept { return signed_len_ > 0; }
    BIGNUM_NODISCARD constexpr int sign() const noexcept {
        return signed_len_ > 0 ? 1 : (signed_len_ < 0 ? -1 : 0);
    }
    BIGNUM_NODISCARD bool isEven() const noexcept {
        return signed_len_ == 0 || (limbs()[0] & 1ULL) == 0ULL;
    }
    BIGNUM_NODISCARD bool isOdd() const noexcept {
        return signed_len_ != 0 && (limbs()[0] & 1ULL) == 1ULL;
    }
    BIGNUM_NODISCARD size_t limbCount() const noexcept { return abs_len(); }
    BIGNUM_NODISCARD size_t bitLength() const noexcept;
    BIGNUM_NODISCARD size_t popcount() const noexcept;
    BIGNUM_NODISCARD size_t trailingZeros() const noexcept;

    // Conversions
    BIGNUM_NODISCARD constexpr explicit operator bool() const noexcept { return signed_len_ != 0; }
    BIGNUM_NODISCARD int64_t toInt64() const noexcept;
    BIGNUM_NODISCARD uint64_t toUInt64() const noexcept;
#if defined(__SIZEOF_INT128__)
    BIGNUM_NODISCARD int128_t toInt128() const noexcept;
    BIGNUM_NODISCARD uint128_t toUInt128() const noexcept;
#endif
    BIGNUM_NODISCARD double toDouble() const noexcept;
    BIGNUM_NODISCARD long double toLongDouble() const noexcept;
    BIGNUM_NODISCARD std::string toString(int base = 10) const;
    BIGNUM_NODISCARD std::string toHex() const { return toString(16); }
    BIGNUM_NODISCARD std::string toBinary() const { return toString(2); }
    BIGNUM_NODISCARD size_t hashCode() const noexcept;

    BIGNUM_NODISCARD explicit operator long long() const noexcept { return toInt64(); }
    BIGNUM_NODISCARD explicit operator unsigned long long() const noexcept { return toUInt64(); }
    BIGNUM_NODISCARD explicit operator double() const noexcept { return toDouble(); }
    BIGNUM_NODISCARD explicit operator long double() const noexcept { return toLongDouble(); }
    BIGNUM_NODISCARD explicit operator std::string() const { return toString(); }

    // Legacy / code-1 compatible accessors
    BIGNUM_NODISCARD long long longValue() const noexcept { return toInt64(); }
    BIGNUM_NODISCARD double doubleValue() const noexcept { return toDouble(); }
    BIGNUM_NODISCARD BigInt abs() const;
    BIGNUM_NODISCARD int compare(const BigInt& rhs) const noexcept;

    // Unary & increment/decrement
    BIGNUM_NODISCARD BigInt operator+() const { return *this; }
    BIGNUM_NODISCARD BigInt operator-() const;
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
    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator+=(T rhs) {
        return *this += BigInt(rhs);
    }
    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator-=(T rhs) {
        return *this -= BigInt(rhs);
    }
    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator*=(T rhs);
    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator/=(T rhs);
    template <typename T, EnableIfIntegral<T> = 0>
    BigInt& operator%=(T rhs);

    // Bitwise compound assignment (infinite two's complement)
    BigInt& operator&=(const BigInt& rhs);
    BigInt& operator|=(const BigInt& rhs);
    BigInt& operator^=(const BigInt& rhs);
    BigInt& operator<<=(int64_t shift);
    BigInt& operator>>=(int64_t shift);

    // Bitwise unary & helpers
    BIGNUM_NODISCARD BigInt operator~() const;
    BIGNUM_NODISCARD bool testBit(size_t index) const noexcept;
    BIGNUM_NODISCARD BigInt setBit(size_t index) const;
    BIGNUM_NODISCARD BigInt clearBit(size_t index) const;
    BIGNUM_NODISCARD BigInt flipBit(size_t index) const;

    // Binary arithmetic (BigInt <-> BigInt) with 64/128-bit inline fast paths
    friend inline BigInt operator+(const BigInt& lhs, const BigInt& rhs) {
        if (lhs.signed_len_ == 0) return rhs;
        if (rhs.signed_len_ == 0) return lhs;
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            uint128_t a =
                (static_cast<uint128_t>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                lhs.storage_.sso[0];
            uint128_t b =
                (static_cast<uint128_t>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            if (lhs.signed_len_ > 0 && rhs.signed_len_ > 0) {
                uint128_t sum = a + b;
                if (sum >= a) return BigInt(sum);
            } else if (lhs.signed_len_ < 0 && rhs.signed_len_ < 0) {
                uint128_t sum = a + b;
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

    friend inline BigInt operator-(const BigInt& lhs, const BigInt& rhs) {
        if (rhs.signed_len_ == 0) return lhs;
        if (lhs.signed_len_ == 0) return -rhs;
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            uint128_t a =
                (static_cast<uint128_t>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                lhs.storage_.sso[0];
            uint128_t b =
                (static_cast<uint128_t>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            if (lhs.signed_len_ > 0 && rhs.signed_len_ < 0) {
                uint128_t sum = a + b;
                if (sum >= a) return BigInt(sum);
            } else if (lhs.signed_len_ < 0 && rhs.signed_len_ > 0) {
                uint128_t sum = a + b;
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

    friend inline BigInt operator*(const BigInt& lhs, const BigInt& rhs) {
        if (lhs.signed_len_ == 0 || rhs.signed_len_ == 0) return BigInt();
#if defined(__SIZEOF_INT128__)
        if (lhs.abs_len() == 1 && rhs.abs_len() == 1) {
            uint128_t prod =
                static_cast<uint128_t>(lhs.storage_.sso[0]) *
                static_cast<uint128_t>(rhs.storage_.sso[0]);
            BigInt res(prod);
            if ((lhs.signed_len_ < 0) != (rhs.signed_len_ < 0))
                res.signed_len_ = -res.signed_len_;
            return res;
        }
#endif
        return mul_slow(lhs, rhs);
    }

    friend inline std::pair<BigInt, BigInt> divmod(const BigInt& lhs, const BigInt& rhs) {
#if defined(__SIZEOF_INT128__)
        if (rhs.signed_len_ != 0 && lhs.abs_len() <= 2 && rhs.abs_len() <= 2) {
            uint128_t a =
                lhs.signed_len_ == 0
                    ? 0
                    : ((static_cast<uint128_t>(lhs.abs_len() == 2 ? lhs.storage_.sso[1] : 0ULL) << 64) |
                       lhs.storage_.sso[0]);
            uint128_t b =
                (static_cast<uint128_t>(rhs.abs_len() == 2 ? rhs.storage_.sso[1] : 0ULL) << 64) |
                rhs.storage_.sso[0];
            BigInt q(a / b);
            BigInt r(a % b);
            if ((lhs.signed_len_ < 0) != (rhs.signed_len_ < 0) && !q.isZero())
                q.signed_len_ = -q.signed_len_;
            if (lhs.signed_len_ < 0 && !r.isZero())
                r.signed_len_ = -r.signed_len_;
            return std::make_pair(std::move(q), std::move(r));
        }
#endif
        return divmod_slow(lhs, rhs);
    }

    friend inline BigInt operator/(const BigInt& lhs, const BigInt& rhs) {
        return divmod(lhs, rhs).first;
    }

    friend inline BigInt operator%(const BigInt& lhs, const BigInt& rhs) {
        return divmod(lhs, rhs).second;
    }

    // Symmetric integral operators (C++11 SFINAE, avoid narrowing and ambiguity)
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator+(const BigInt& lhs, T rhs) { return lhs + BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator+(T lhs, const BigInt& rhs) { return BigInt(lhs) + rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator-(const BigInt& lhs, T rhs) { return lhs - BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator-(T lhs, const BigInt& rhs) { return BigInt(lhs) - rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator*(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res *= rhs;
        return res;
    }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator*(T lhs, const BigInt& rhs) {
        BigInt res = rhs;
        res *= lhs;
        return res;
    }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator/(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res /= rhs;
        return res;
    }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator/(T lhs, const BigInt& rhs) { return BigInt(lhs) / rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator%(const BigInt& lhs, T rhs) {
        BigInt res = lhs;
        res %= rhs;
        return res;
    }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator%(T lhs, const BigInt& rhs) { return BigInt(lhs) % rhs; }

    // Bitwise binary operators
    friend BigInt operator&(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator|(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator^(const BigInt& lhs, const BigInt& rhs);
    friend BigInt operator<<(const BigInt& lhs, int64_t shift);
    friend BigInt operator>>(const BigInt& lhs, int64_t shift);

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator&(const BigInt& lhs, T rhs) { return lhs & BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator&(T lhs, const BigInt& rhs) { return BigInt(lhs) & rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator|(const BigInt& lhs, T rhs) { return lhs | BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator|(T lhs, const BigInt& rhs) { return BigInt(lhs) | rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator^(const BigInt& lhs, T rhs) { return lhs ^ BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend BigInt operator^(T lhs, const BigInt& rhs) { return BigInt(lhs) ^ rhs; }

    // Relational operators (BigInt <-> BigInt, C++11 compatible)
    friend bool operator==(const BigInt& lhs, const BigInt& rhs) noexcept;
    friend bool operator!=(const BigInt& lhs, const BigInt& rhs) noexcept { return !(lhs == rhs); }
    friend bool operator<(const BigInt& lhs, const BigInt& rhs) noexcept { return lhs.compare(rhs) < 0; }
    friend bool operator<=(const BigInt& lhs, const BigInt& rhs) noexcept { return lhs.compare(rhs) <= 0; }
    friend bool operator>(const BigInt& lhs, const BigInt& rhs) noexcept { return lhs.compare(rhs) > 0; }
    friend bool operator>=(const BigInt& lhs, const BigInt& rhs) noexcept { return lhs.compare(rhs) >= 0; }

    // Relational operators (BigInt <-> Integral, both sides)
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator==(const BigInt& lhs, T rhs) noexcept { return lhs == BigInt(rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator==(T lhs, const BigInt& rhs) noexcept { return BigInt(lhs) == rhs; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator!=(const BigInt& lhs, T rhs) noexcept { return !(lhs == rhs); }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator!=(T lhs, const BigInt& rhs) noexcept { return !(lhs == rhs); }

    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator<(const BigInt& lhs, T rhs) noexcept { return lhs.compare(BigInt(rhs)) < 0; }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator<(T lhs, const BigInt& rhs) noexcept { return BigInt(lhs).compare(rhs) < 0; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator<=(const BigInt& lhs, T rhs) noexcept { return lhs.compare(BigInt(rhs)) <= 0; }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator<=(T lhs, const BigInt& rhs) noexcept { return BigInt(lhs).compare(rhs) <= 0; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator>(const BigInt& lhs, T rhs) noexcept { return lhs.compare(BigInt(rhs)) > 0; }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator>(T lhs, const BigInt& rhs) noexcept { return BigInt(lhs).compare(rhs) > 0; }

    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator>=(const BigInt& lhs, T rhs) noexcept { return lhs.compare(BigInt(rhs)) >= 0; }
    template <typename T, EnableIfIntegral<T> = 0>
    friend bool operator>=(T lhs, const BigInt& rhs) noexcept { return BigInt(lhs).compare(rhs) >= 0; }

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
BIGNUM_NODISCARD BigInt abs(const BigInt& v);
BIGNUM_NODISCARD BigInt gcd(BigInt a, BigInt b);
BIGNUM_NODISCARD BigInt lcm(const BigInt& a, const BigInt& b);
BIGNUM_NODISCARD BigInt pow(BigInt base, BigInt exp);
BIGNUM_NODISCARD BigInt powMod(BigInt base, BigInt exp, const BigInt& mod);
BIGNUM_NODISCARD BigInt sqrt(const BigInt& n);
BIGNUM_NODISCARD int64_t log2(const BigInt& n);
BIGNUM_NODISCARD int64_t log10(const BigInt& n);
BIGNUM_NODISCARD BigInt logwithbase(const BigInt& val, const BigInt& base);
BIGNUM_NODISCARD BigInt antilog2(const BigInt& exp);
BIGNUM_NODISCARD BigInt antilog10(const BigInt& exp);
BIGNUM_NODISCARD BigInt fact(int64_t n);
BIGNUM_NODISCARD BigInt fact(const BigInt& n);
BIGNUM_NODISCARD BigInt reverse(const BigInt& n);
BIGNUM_NODISCARD bool isPalindrome(const BigInt& n);
BIGNUM_NODISCARD bool isPrime(const BigInt& n);
BIGNUM_NODISCARD inline const BigInt& big_max(const BigInt& a, const BigInt& b) noexcept {
    return (a < b) ? b : a;
}
BIGNUM_NODISCARD inline const BigInt& big_min(const BigInt& a, const BigInt& b) noexcept {
    return (b < a) ? b : a;
}

template <typename T, EnableIfIntegral<T> >
BigInt& BigInt::operator*=(T rhs) {
    typedef typename std::remove_cv<T>::type Raw;
    typedef typename make_ext_unsigned<Raw>::type U;
    if (rhs == 0 || signed_len_ == 0) {
        *this = BigInt();
        return *this;
    }
    if (sizeof(U) > 8) {
        *this = *this * BigInt(rhs);
        return *this;
    } else {
        bool neg = false;
        U mag = 0;
        if (is_ext_signed<Raw>::value) {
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
            uint128_t prod = static_cast<uint128_t>(storage_.sso[0]) * scalar;
            int out_sign = ((signed_len_ < 0) != neg) ? -1 : 1;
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
        (void)len;
        *this = *this * BigInt(rhs);
        return *this;
    }
}

template <typename T, EnableIfIntegral<T> >
BigInt& BigInt::operator/=(T rhs) {
    *this = *this / BigInt(rhs);
    return *this;
}

template <typename T, EnableIfIntegral<T> >
BigInt& BigInt::operator%=(T rhs) {
    *this = *this % BigInt(rhs);
    return *this;
}

} // namespace bignum
