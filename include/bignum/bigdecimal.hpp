#pragma once

#include "bignum/bigint.hpp"

#include <cstdint>
#include <iosfwd>
#include <string>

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
// - 32-byte layout (24B BigInt + 8B scale_), all properties private, C++11+ compatible
// - Exact decimal arithmetic (+, -, *, exact division) and configurable rounding
// - Seamless interoperability with BigInt, float/double/long double, and all C++ integrals
class BigDecimal {
private:
    BigInt unscaled_;
    int64_t scale_;

    static int64_t default_div_scale_;
    static RoundingMode default_rounding_;

    static const BigInt& pow10_cached(int64_t n);
    static BigInt round_div(const BigInt& num, const BigInt& den, RoundingMode mode);
    void parse_decimal_string(const char* data, size_t len);
    void normalize_zero() noexcept;
    int compare_slow(const BigDecimal& rhs) const;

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

    template <typename T, EnableIfIntegral<T> = 0>
    BigDecimal(T v) : unscaled_(v), scale_(0) {}

    BigDecimal(float v);
    BigDecimal(double v);
    BigDecimal(long double v);

    BigDecimal(const char* s);
    BigDecimal(const std::string& s);
#if __cplusplus >= 201703L
    BigDecimal(std::string_view sv);
#endif

    BigDecimal(const BigDecimal&) = default;
    BigDecimal(BigDecimal&&) noexcept = default;
    BigDecimal& operator=(const BigDecimal&) = default;
    BigDecimal& operator=(BigDecimal&&) noexcept = default;
    ~BigDecimal() = default;

    // Exact IEEE-754 binary floating-point conversion
    BIGNUM_NODISCARD static BigDecimal fromExactBinaryFloat(double v);
    BIGNUM_NODISCARD static BigDecimal fromExactBinaryFloat(long double v);

    // Inspection
    BIGNUM_NODISCARD bool isZero() const noexcept { return unscaled_.isZero(); }
    BIGNUM_NODISCARD bool isNegative() const noexcept { return unscaled_.isNegative(); }
    BIGNUM_NODISCARD bool isPositive() const noexcept { return unscaled_.isPositive(); }
    BIGNUM_NODISCARD int sign() const noexcept { return unscaled_.sign(); }
    BIGNUM_NODISCARD const BigInt& unscaledValue() const noexcept { return unscaled_; }
    BIGNUM_NODISCARD int64_t scale() const noexcept { return scale_; }
    BIGNUM_NODISCARD bool isInteger() const;
    BIGNUM_NODISCARD inline int compare(const BigDecimal& rhs) const {
        if (BIGNUM_LIKELY(scale_ == rhs.scale_)) {
            return unscaled_.compare(rhs.unscaled_);
        }
        return compare_slow(rhs);
    }

    // Transformations & Rounding
    BIGNUM_NODISCARD BigDecimal abs() const;
    BIGNUM_NODISCARD BigDecimal stripTrailingZeros() const;
    BIGNUM_NODISCARD BigDecimal setScale(int64_t new_scale,
                                         RoundingMode mode = RoundingMode::HALF_EVEN) const;
    BIGNUM_NODISCARD BigDecimal round(int64_t decimal_places,
                                      RoundingMode mode = RoundingMode::HALF_EVEN) const {
        return setScale(decimal_places, mode);
    }
    BIGNUM_NODISCARD BigDecimal floor() const;
    BIGNUM_NODISCARD BigDecimal ceil() const;
    BIGNUM_NODISCARD BigDecimal trunc() const;
    BIGNUM_NODISCARD BigDecimal movePointLeft(int64_t n) const;
    BIGNUM_NODISCARD BigDecimal movePointRight(int64_t n) const;

    // Conversions
    BIGNUM_NODISCARD BigInt toBigInt() const;
    BIGNUM_NODISCARD BigInt toBigIntExact() const;
    BIGNUM_NODISCARD double toDouble() const;
    BIGNUM_NODISCARD long double toLongDouble() const;
    BIGNUM_NODISCARD std::string toString() const;
    BIGNUM_NODISCARD std::string toPlainString() const;
    BIGNUM_NODISCARD std::string toScientificString() const;
    BIGNUM_NODISCARD size_t hashCode() const noexcept;

    BIGNUM_NODISCARD explicit operator bool() const noexcept { return !isZero(); }
    BIGNUM_NODISCARD explicit operator BigInt() const { return toBigInt(); }
    BIGNUM_NODISCARD explicit operator double() const { return toDouble(); }
    BIGNUM_NODISCARD explicit operator long double() const { return toLongDouble(); }
    BIGNUM_NODISCARD explicit operator std::string() const { return toString(); }

    // Unary & increment/decrement
    BIGNUM_NODISCARD BigDecimal operator+() const { return *this; }
    BIGNUM_NODISCARD BigDecimal operator-() const;
    BigDecimal& operator++();
    BigDecimal operator++(int);
    BigDecimal& operator--();
    BigDecimal operator--(int);

    // Compound assignment (in-place fast-paths when scales match)
    inline BigDecimal& operator+=(const BigDecimal& rhs) {
        if (BIGNUM_LIKELY(scale_ == rhs.scale_)) {
            unscaled_ += rhs.unscaled_;
            if (unscaled_.isZero()) scale_ = 0;
            return *this;
        }
        *this = *this + rhs;
        return *this;
    }

    inline BigDecimal& operator-=(const BigDecimal& rhs) {
        if (BIGNUM_LIKELY(scale_ == rhs.scale_)) {
            unscaled_ -= rhs.unscaled_;
            if (unscaled_.isZero()) scale_ = 0;
            return *this;
        }
        *this = *this - rhs;
        return *this;
    }

    inline BigDecimal& operator*=(const BigDecimal& rhs) {
        if (unscaled_.isZero() || rhs.unscaled_.isZero()) {
            unscaled_ = BigInt();
            scale_ = 0;
            return *this;
        }
        unscaled_ *= rhs.unscaled_;
        scale_ += rhs.scale_;
        normalize_zero();
        return *this;
    }

    BigDecimal& operator/=(const BigDecimal& rhs);
    BigDecimal& operator%=(const BigDecimal& rhs);

    // Exact / controlled division
    BIGNUM_NODISCARD BigDecimal divide(const BigDecimal& divisor, int64_t target_scale,
                                       RoundingMode mode = RoundingMode::HALF_EVEN) const;
    BIGNUM_NODISCARD BigDecimal divideExact(const BigDecimal& divisor) const;
    BIGNUM_NODISCARD BigDecimal divideToIntegralValue(const BigDecimal& divisor) const;

    // Arithmetic (BigDecimal <-> BigDecimal)
    friend BigDecimal operator+(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator-(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator*(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator/(const BigDecimal& lhs, const BigDecimal& rhs);
    friend BigDecimal operator%(const BigDecimal& lhs, const BigDecimal& rhs);

    // Cross-type: BigDecimal <-> BigInt
    friend BigDecimal operator+(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs + BigDecimal(rhs);
    }
    friend BigDecimal operator+(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) + rhs;
    }
    friend BigDecimal operator-(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs - BigDecimal(rhs);
    }
    friend BigDecimal operator-(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) - rhs;
    }
    friend BigDecimal operator*(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs * BigDecimal(rhs);
    }
    friend BigDecimal operator*(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) * rhs;
    }
    friend BigDecimal operator/(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs / BigDecimal(rhs);
    }
    friend BigDecimal operator/(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) / rhs;
    }
    friend BigDecimal operator%(const BigDecimal& lhs, const BigInt& rhs) {
        return lhs % BigDecimal(rhs);
    }
    friend BigDecimal operator%(const BigInt& lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) % rhs;
    }

    // Cross-type: BigDecimal <-> Integral / Floating
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator+(const BigDecimal& lhs, T rhs) {
        return lhs + BigDecimal(rhs);
    }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator+(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) + rhs;
    }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator-(const BigDecimal& lhs, T rhs) {
        return lhs - BigDecimal(rhs);
    }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator-(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) - rhs;
    }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator*(const BigDecimal& lhs, T rhs) {
        return lhs * BigDecimal(rhs);
    }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator*(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) * rhs;
    }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator/(const BigDecimal& lhs, T rhs) {
        return lhs / BigDecimal(rhs);
    }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator/(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) / rhs;
    }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator%(const BigDecimal& lhs, T rhs) {
        return lhs % BigDecimal(rhs);
    }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend BigDecimal operator%(T lhs, const BigDecimal& rhs) {
        return BigDecimal(lhs) % rhs;
    }

    // Comparisons (BigDecimal <-> BigDecimal)
    friend bool operator==(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) == 0; }
    friend bool operator!=(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) != 0; }
    friend bool operator<(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) < 0; }
    friend bool operator<=(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) <= 0; }
    friend bool operator>(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) > 0; }
    friend bool operator>=(const BigDecimal& lhs, const BigDecimal& rhs) { return lhs.compare(rhs) >= 0; }

    // Comparisons (BigDecimal <-> BigInt, both sides)
    friend bool operator==(const BigDecimal& lhs, const BigInt& rhs) { return lhs.compare(BigDecimal(rhs)) == 0; }
    friend bool operator==(const BigInt& lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) == 0; }
    friend bool operator!=(const BigDecimal& lhs, const BigInt& rhs) { return !(lhs == rhs); }
    friend bool operator!=(const BigInt& lhs, const BigDecimal& rhs) { return !(lhs == rhs); }
    friend bool operator<(const BigDecimal& lhs, const BigInt& rhs) { return lhs.compare(BigDecimal(rhs)) < 0; }
    friend bool operator<(const BigInt& lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) < 0; }
    friend bool operator<=(const BigDecimal& lhs, const BigInt& rhs) { return lhs.compare(BigDecimal(rhs)) <= 0; }
    friend bool operator<=(const BigInt& lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) <= 0; }
    friend bool operator>(const BigDecimal& lhs, const BigInt& rhs) { return lhs.compare(BigDecimal(rhs)) > 0; }
    friend bool operator>(const BigInt& lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) > 0; }
    friend bool operator>=(const BigDecimal& lhs, const BigInt& rhs) { return lhs.compare(BigDecimal(rhs)) >= 0; }
    friend bool operator>=(const BigInt& lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) >= 0; }

    // Comparisons (BigDecimal <-> Integral/Floating, both sides)
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator==(const BigDecimal& lhs, T rhs) { return lhs.compare(BigDecimal(rhs)) == 0; }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator==(T lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) == 0; }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator!=(const BigDecimal& lhs, T rhs) { return !(lhs == rhs); }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator!=(T lhs, const BigDecimal& rhs) { return !(lhs == rhs); }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator<(const BigDecimal& lhs, T rhs) { return lhs.compare(BigDecimal(rhs)) < 0; }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator<(T lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) < 0; }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator<=(const BigDecimal& lhs, T rhs) { return lhs.compare(BigDecimal(rhs)) <= 0; }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator<=(T lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) <= 0; }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator>(const BigDecimal& lhs, T rhs) { return lhs.compare(BigDecimal(rhs)) > 0; }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator>(T lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) > 0; }

    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator>=(const BigDecimal& lhs, T rhs) { return lhs.compare(BigDecimal(rhs)) >= 0; }
    template <typename T, EnableIfArithmetic<T> = 0>
    friend bool operator>=(T lhs, const BigDecimal& rhs) { return BigDecimal(lhs).compare(rhs) >= 0; }

    BIGNUM_NODISCARD bool equalsExact(const BigDecimal& other) const noexcept {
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
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator+(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) + BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator+(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) + BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator-(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) - BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator-(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) - BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator*(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) * BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator*(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) * BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator/(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) / BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline BigDecimal operator/(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) / BigDecimal(rhs);
}

template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator==(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) == BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator==(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) == BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator!=(const BigInt& lhs, F rhs) {
    return !(lhs == rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator!=(F lhs, const BigInt& rhs) {
    return !(lhs == rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator<(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) < BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator<(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) < BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator<=(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) <= BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator<=(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) <= BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator>(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) > BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator>(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) > BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator>=(const BigInt& lhs, F rhs) {
    return BigDecimal(lhs) >= BigDecimal(rhs);
}
template <typename F, EnableIfFloating<F> = 0>
BIGNUM_NODISCARD inline bool operator>=(F lhs, const BigInt& rhs) {
    return BigDecimal(lhs) >= BigDecimal(rhs);
}

// Free BigDecimal math helpers
BIGNUM_NODISCARD BigDecimal abs(const BigDecimal& v);
BIGNUM_NODISCARD BigDecimal pow(const BigDecimal& base, int64_t exp);
BIGNUM_NODISCARD BigDecimal pow(const BigDecimal& base, const BigDecimal& exp, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal sqrt(const BigDecimal& v, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal pi(int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal exp(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal ln(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log2(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log10(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal sin(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal cos(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal tan(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal floor(const BigDecimal& v);
BIGNUM_NODISCARD BigDecimal ceil(const BigDecimal& v);
BIGNUM_NODISCARD BigDecimal round(const BigDecimal& v, int64_t decimal_places = 0,
                                  RoundingMode mode = RoundingMode::HALF_EVEN);
BIGNUM_NODISCARD inline const BigDecimal& big_max(const BigDecimal& a, const BigDecimal& b) {
    return (a < b) ? b : a;
}
BIGNUM_NODISCARD inline const BigDecimal& big_min(const BigDecimal& a, const BigDecimal& b) {
    return (b < a) ? b : a;
}

} // namespace bignum
