#pragma once

#include "bignum/bigint.hpp"

#include <compare>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <string_view>

namespace bignum {

enum class RoundingMode : uint8_t {
    UP = 0,
    DOWN = 1,
    CEILING = 2,
    FLOOR = 3,
    HALF_UP = 4,
    HALF_DOWN = 5,
    HALF_EVEN = 6,
    UNNECESSARY = 7
};

// Arbitrary-precision exact decimal number: value = unscaled_ * 10^(-scale_)
// - 32-byte layout (24B BigInt + 8B scale_), all properties private
// - Exact decimal arithmetic (+, -, *, exact division) and configurable rounding
// - Seamless interoperability with BigInt, float/double/long double, and all C++ integrals
class BigDecimal {
private:
    BigInt unscaled_;
    int64_t scale_;

    static inline int64_t default_div_scale_ = 34;
    static inline RoundingMode default_rounding_ = RoundingMode::HALF_EVEN;

    static const BigInt& pow10_cached(int64_t n);
    static BigInt round_div(const BigInt& num, const BigInt& den, RoundingMode mode);
    void parse_decimal_string(std::string_view sv);
    void normalize_zero() noexcept;

    friend struct BigNumIO;

public:
    // Global default precision/rounding configuration for operator/
    static void setDefaultScale(int64_t scale);
    static int64_t defaultScale() noexcept { return default_div_scale_; }
    static void setDefaultRounding(RoundingMode mode) noexcept { default_rounding_ = mode; }
    static RoundingMode defaultRounding() noexcept { return default_rounding_; }

    // Constructors
    BigDecimal() noexcept : unscaled_(), scale_(0) {}
    BigDecimal(const BigInt& v) : unscaled_(v), scale_(0) {}
    BigDecimal(BigInt&& v) noexcept : unscaled_(std::move(v)), scale_(0) {}
    BigDecimal(const BigInt& unscaled, int64_t scale) : unscaled_(unscaled), scale_(scale) {
        normalize_zero();
    }

    template <BigIntIntegral T>
    BigDecimal(T v) : unscaled_(v), scale_(0) {}

    BigDecimal(float v);
    BigDecimal(double v);
    BigDecimal(long double v);

    BigDecimal(const char* s);
    BigDecimal(std::string_view sv);
    BigDecimal(const std::string& s);

    BigDecimal(const BigDecimal&) = default;
    BigDecimal(BigDecimal&&) noexcept = default;
    BigDecimal& operator=(const BigDecimal&) = default;
    BigDecimal& operator=(BigDecimal&&) noexcept = default;
    ~BigDecimal() = default;

    // Exact IEEE-754 binary floating-point conversion (e.g. 0.1 -> exact 2^-4 * mantissa)
    [[nodiscard]] static BigDecimal fromExactBinaryFloat(double v);
    [[nodiscard]] static BigDecimal fromExactBinaryFloat(long double v);

    // Inspection
    [[nodiscard]] bool isZero() const noexcept { return unscaled_.isZero(); }
    [[nodiscard]] bool isNegative() const noexcept { return unscaled_.isNegative(); }
    [[nodiscard]] bool isPositive() const noexcept { return unscaled_.isPositive(); }
    [[nodiscard]] int sign() const noexcept { return unscaled_.sign(); }
    [[nodiscard]] const BigInt& unscaledValue() const noexcept { return unscaled_; }
    [[nodiscard]] int64_t scale() const noexcept { return scale_; }
    [[nodiscard]] bool isInteger() const;

    // Transformations & Rounding
    [[nodiscard]] BigDecimal abs() const;
    [[nodiscard]] BigDecimal stripTrailingZeros() const;
    [[nodiscard]] BigDecimal setScale(int64_t new_scale,
                                      RoundingMode mode = RoundingMode::HALF_EVEN) const;
    [[nodiscard]] BigDecimal round(int64_t decimal_places,
                                   RoundingMode mode = RoundingMode::HALF_EVEN) const {
        return setScale(decimal_places, mode);
    }
    [[nodiscard]] BigDecimal floor() const;
    [[nodiscard]] BigDecimal ceil() const;
    [[nodiscard]] BigDecimal trunc() const;
    [[nodiscard]] BigDecimal movePointLeft(int64_t n) const;
    [[nodiscard]] BigDecimal movePointRight(int64_t n) const;

    // Conversions
    [[nodiscard]] BigInt toBigInt() const; // truncates toward zero
    [[nodiscard]] BigInt toBigIntExact() const; // throws if fractional part != 0
    [[nodiscard]] double toDouble() const;
    [[nodiscard]] long double toLongDouble() const;
    [[nodiscard]] std::string toString() const;
    [[nodiscard]] std::string toPlainString() const;
    [[nodiscard]] std::string toScientificString() const;
    [[nodiscard]] size_t hashCode() const noexcept;

    [[nodiscard]] explicit operator bool() const noexcept { return !isZero(); }
    [[nodiscard]] explicit operator BigInt() const { return toBigInt(); }
    [[nodiscard]] explicit operator double() const { return toDouble(); }
    [[nodiscard]] explicit operator long double() const { return toLongDouble(); }
    [[nodiscard]] explicit operator std::string() const { return toString(); }

    // Unary & increment/decrement
    [[nodiscard]] BigDecimal operator+() const { return *this; }
    [[nodiscard]] BigDecimal operator-() const;
    BigDecimal& operator++();
    BigDecimal operator++(int);
    BigDecimal& operator--();
    BigDecimal operator--(int);

    // Compound assignment
    BigDecimal& operator+=(const BigDecimal& rhs);
    BigDecimal& operator-=(const BigDecimal& rhs);
    BigDecimal& operator*=(const BigDecimal& rhs);
    BigDecimal& operator/=(const BigDecimal& rhs);
    BigDecimal& operator%=(const BigDecimal& rhs);

    // Exact / controlled division
    [[nodiscard]] BigDecimal divide(const BigDecimal& divisor, int64_t target_scale,
                                    RoundingMode mode = RoundingMode::HALF_EVEN) const;
    [[nodiscard]] BigDecimal divideExact(const BigDecimal& divisor) const;
    [[nodiscard]] BigDecimal divideToIntegralValue(const BigDecimal& divisor) const;

    // Arithmetic (BigDecimal <-> BigDecimal)
    friend BigDecimal operator+(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator-(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator*(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator/(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator%(const BigDecimal& lhs, const BigDecimal& rhs);

    // Cross-type: BigDecimal <-> BigInt
    [[nodiscard]] friend BigDecimal operator+(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs + BigDecimal(rhs);
    }
    [[nodiscard]] friend BigDecimal operator+(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) + rhs;
    }
    [[nodiscard]] friend BigDecimal operator-(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs - BigDecimal(rhs);
    }
    [[nodiscard]] friend BigDecimal operator-(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) - rhs;
    }
    [[nodiscard]] friend BigDecimal operator*(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs * BigDecimal(rhs);
    }
    [[nodiscard]] friend BigDecimal operator*(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) * rhs;
    }
    [[nodiscard]] friend BigDecimal operator/(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs / BigDecimal(rhs);
    }
    [[nodiscard]] friend BigDecimal operator/(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) / rhs;
    }
    [[nodiscard]] friend BigDecimal operator%(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs % BigDecimal(rhs);
    }
    [[nodiscard]] friend BigDecimal operator%(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) % rhs;
    }

    // Cross-type: BigDecimal <-> Integral / Floating
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator+(const BigDecimal& lhs, T rhs) {
        return lhs + BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator+(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) + rhs;
    }

    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator-(const BigDecimal& lhs, T rhs) {
        return lhs - BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator-(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) - rhs;
    }

    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator*(const BigDecimal& lhs, T rhs) {
        return lhs * BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator*(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) * rhs;
    }

    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator/(const BigDecimal& lhs, T rhs) {
        return lhs / BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator/(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) / rhs;
    }

    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator%(const BigDecimal& lhs, T rhs) {
        return lhs % BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend BigDecimal operator%(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) % rhs;
    }

    // Comparisons (mathematical value equality: 2.0 == 2.00 == BigInt(2))
    friend std::strong_ordering operator<=>(const BigDecimal& lhs,
                                            const BigDecimal& rhs);
    friend bool operator==(const BigDecimal& lhs, const BigDecimal& rhs);

    [[nodiscard]] friend std::strong_ordering operator<=>(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs <=> BigDecimal(rhs);
    }
    [[nodiscard]] friend bool operator==(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs == BigDecimal(rhs);
    }

    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend std::strong_ordering operator<=>(const BigDecimal& lhs, T rhs) {
        return lhs <=> BigDecimal(rhs);
    }
    template <typename T>
        requires(BigIntIntegral<T> || BigIntFloating<T>)
    [[nodiscard]] friend bool operator==(const BigDecimal& lhs, T rhs) {
        return lhs == BigDecimal(rhs);
    }

    [[nodiscard]] bool equalsExact(const BigDecimal& other) const noexcept {
        return scale_ == other.scale_ && unscaled_ == other.unscaled_;
    }

    // Stream I/O
    friend std::ostream& operator<<(std::ostream& os, const BigDecimal& v);
    friend std::istream& operator>>(std::istream& is, BigDecimal& v);

    friend void swap(BigDecimal& a, BigDecimal& b) noexcept {
        using std::swap;
        swap(a.unscaled_, b.unscaled_);
        swap(a.scale_, b.scale_);
    }
};

// Namespace-scope promotion operators: BigInt <-> Floating (found via ADL from BigInt)
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator+(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) + BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator+(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) + BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator-(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) - BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator-(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) - BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator*(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) * BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator*(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) * BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator/(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) / BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline BigDecimal operator/(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) / BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline std::strong_ordering operator<=>(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) <=> BigDecimal(rhs);
}
template <BigIntFloating F>
[[nodiscard]] inline bool operator==(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) == BigDecimal(rhs);
}

// Free BigDecimal math helpers
[[nodiscard]] BigDecimal abs(const BigDecimal& v);
[[nodiscard]] BigDecimal pow(const BigDecimal& base, int64_t exp);
[[nodiscard]] BigDecimal sqrt(const BigDecimal& v, int64_t scale = 34);
[[nodiscard]] BigDecimal floor(const BigDecimal& v);
[[nodiscard]] BigDecimal ceil(const BigDecimal& v);
[[nodiscard]] BigDecimal round(const BigDecimal& v, int64_t decimal_places = 0,
                               RoundingMode mode = RoundingMode::HALF_EVEN);
[[nodiscard]] inline const BigDecimal& big_max(const BigDecimal& a, const BigDecimal& b) {
    return (a < b) ? b : a;
}
[[nodiscard]] inline const BigDecimal& big_min(const BigDecimal& a, const BigDecimal& b) {
    return (b < a) ? b : a;
}

} // namespace bignum
