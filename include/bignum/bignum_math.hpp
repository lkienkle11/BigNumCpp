#pragma once

#include "bignum/bigdecimal.hpp"
#include "bignum/bigint.hpp"

#include <algorithm>
#include <stdexcept>

namespace bignum {

// =========================================================================
// Constants (arbitrary precision)
// =========================================================================
BIGNUM_NODISCARD BigDecimal pi(int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal tau(int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal e_const(int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal phi(int64_t scale = 34);

// =========================================================================
// Trigonometric & Inverse Trigonometric (BigDecimal + BigInt overloads)
// =========================================================================
BIGNUM_NODISCARD BigDecimal sin(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal cos(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal tan(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal cot(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD inline BigDecimal cotan(const BigDecimal& x, int64_t scale = 34) {
    return cot(x, scale);
}
BIGNUM_NODISCARD BigDecimal sec(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal csc(const BigDecimal& x, int64_t scale = 34);

BIGNUM_NODISCARD BigDecimal asin(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal acos(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal atan(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal atan2(const BigDecimal& y, const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal acot(const BigDecimal& x, int64_t scale = 34);

// Direct BigInt trigonometric overloads
BIGNUM_NODISCARD inline BigDecimal sin(const BigInt& x, int64_t scale = 34) { return sin(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal cos(const BigInt& x, int64_t scale = 34) { return cos(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal tan(const BigInt& x, int64_t scale = 34) { return tan(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal cot(const BigInt& x, int64_t scale = 34) { return cot(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal cotan(const BigInt& x, int64_t scale = 34) { return cot(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal sec(const BigInt& x, int64_t scale = 34) { return sec(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal csc(const BigInt& x, int64_t scale = 34) { return csc(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal asin(const BigInt& x, int64_t scale = 34) { return asin(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal acos(const BigInt& x, int64_t scale = 34) { return acos(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal atan(const BigInt& x, int64_t scale = 34) { return atan(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal atan2(const BigInt& y, const BigInt& x, int64_t scale = 34) {
    return atan2(BigDecimal(y), BigDecimal(x), scale);
}
BIGNUM_NODISCARD inline BigDecimal acot(const BigInt& x, int64_t scale = 34) { return acot(BigDecimal(x), scale); }

// =========================================================================
// Hyperbolic & Inverse Hyperbolic (BigDecimal + BigInt overloads)
// =========================================================================
BIGNUM_NODISCARD BigDecimal sinh(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal cosh(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal tanh(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal coth(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal asinh(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal acosh(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal atanh(const BigDecimal& x, int64_t scale = 34);

BIGNUM_NODISCARD inline BigDecimal sinh(const BigInt& x, int64_t scale = 34) { return sinh(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal cosh(const BigInt& x, int64_t scale = 34) { return cosh(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal tanh(const BigInt& x, int64_t scale = 34) { return tanh(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal coth(const BigInt& x, int64_t scale = 34) { return coth(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal asinh(const BigInt& x, int64_t scale = 34) { return asinh(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal acosh(const BigInt& x, int64_t scale = 34) { return acosh(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal atanh(const BigInt& x, int64_t scale = 34) { return atanh(BigDecimal(x), scale); }

// =========================================================================
// Exponential, Logarithmic, Roots, Powers
// =========================================================================
BIGNUM_NODISCARD BigDecimal exp(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal exp2(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal expm1(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal ln(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log1p(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log2(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal log10(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal logwithbase(const BigDecimal& val, const BigDecimal& base, int64_t scale = 34);

BIGNUM_NODISCARD inline BigDecimal exp(const BigInt& x, int64_t scale = 34) { return exp(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal exp2(const BigInt& x, int64_t scale = 34) { return exp2(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal expm1(const BigInt& x, int64_t scale = 34) { return expm1(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal ln(const BigInt& x, int64_t scale = 34) { return ln(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal log(const BigInt& x, int64_t scale = 34) { return ln(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal log1p(const BigInt& x, int64_t scale = 34) { return log1p(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal log2_dec(const BigInt& x, int64_t scale = 34) { return log2(BigDecimal(x), scale); }
BIGNUM_NODISCARD inline BigDecimal log10_dec(const BigInt& x, int64_t scale = 34) { return log10(BigDecimal(x), scale); }

BIGNUM_NODISCARD BigInt cbrt(const BigInt& n);
BIGNUM_NODISCARD BigDecimal cbrt(const BigDecimal& x, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal nthRoot(const BigDecimal& x, int64_t n, int64_t scale = 34);
BIGNUM_NODISCARD BigDecimal hypot(const BigDecimal& x, const BigDecimal& y, int64_t scale = 34);
BIGNUM_NODISCARD inline BigDecimal hypot(const BigInt& x, const BigInt& y, int64_t scale = 34) {
    return hypot(BigDecimal(x), BigDecimal(y), scale);
}

BIGNUM_NODISCARD BigDecimal pow(const BigDecimal& base, const BigDecimal& exp, int64_t scale = 34);
BIGNUM_NODISCARD inline BigDecimal pow(const BigInt& base, const BigDecimal& exp, int64_t scale = 34) {
    return pow(BigDecimal(base), exp, scale);
}
BIGNUM_NODISCARD inline BigDecimal pow(const BigDecimal& base, const BigInt& exp, int64_t scale = 34) {
    return pow(base, BigDecimal(exp), scale);
}

// =========================================================================
// Rounding, Remainder, Min/Max/Clamp, cmath-style Helpers (BigInt + BigDecimal)
// =========================================================================
BIGNUM_NODISCARD inline BigInt ceil(const BigInt& v) { return v; }
BIGNUM_NODISCARD inline BigInt floor(const BigInt& v) { return v; }
BIGNUM_NODISCARD inline BigInt trunc(const BigInt& v) { return v; }
BIGNUM_NODISCARD inline BigInt round(const BigInt& v) { return v; }
BIGNUM_NODISCARD inline BigInt fabs(const BigInt& v) { return v.abs(); }
BIGNUM_NODISCARD inline BigDecimal fabs(const BigDecimal& v) { return v.abs(); }
BIGNUM_NODISCARD inline BigDecimal trunc(const BigDecimal& v) { return v.trunc(); }
BIGNUM_NODISCARD inline BigDecimal rint(const BigDecimal& v) { return v.setScale(0, RoundingMode::HALF_EVEN); }

BIGNUM_NODISCARD inline BigInt fmod(const BigInt& x, const BigInt& y) { return x % y; }
BIGNUM_NODISCARD inline BigDecimal fmod(const BigDecimal& x, const BigDecimal& y) { return x % y; }
BIGNUM_NODISCARD BigDecimal remainder(const BigDecimal& x, const BigDecimal& y);
BIGNUM_NODISCARD BigDecimal modf(const BigDecimal& x, BigDecimal* intpart);

BIGNUM_NODISCARD inline BigInt copysign(const BigInt& mag, const BigInt& sgn) {
    return sgn.isNegative() ? -mag.abs() : mag.abs();
}
BIGNUM_NODISCARD inline BigDecimal copysign(const BigDecimal& mag, const BigDecimal& sgn) {
    return sgn.isNegative() ? -mag.abs() : mag.abs();
}
BIGNUM_NODISCARD inline bool signbit(const BigInt& v) noexcept { return v.isNegative(); }
BIGNUM_NODISCARD inline bool signbit(const BigDecimal& v) noexcept { return v.isNegative(); }

BIGNUM_NODISCARD inline BigInt fdim(const BigInt& x, const BigInt& y) {
    return (x > y) ? (x - y) : BigInt(0);
}
BIGNUM_NODISCARD inline BigDecimal fdim(const BigDecimal& x, const BigDecimal& y) {
    return (x > y) ? (x - y) : BigDecimal(0);
}

BIGNUM_NODISCARD inline BigInt fma(const BigInt& a, const BigInt& b, const BigInt& c) {
    return a * b + c;
}
BIGNUM_NODISCARD inline BigDecimal fma(const BigDecimal& a, const BigDecimal& b, const BigDecimal& c) {
    return a * b + c;
}

BIGNUM_NODISCARD inline const BigInt& min(const BigInt& a, const BigInt& b) noexcept {
    return (b < a) ? b : a;
}
BIGNUM_NODISCARD inline const BigInt& max(const BigInt& a, const BigInt& b) noexcept {
    return (a < b) ? b : a;
}
BIGNUM_NODISCARD inline const BigDecimal& min(const BigDecimal& a, const BigDecimal& b) {
    return (b < a) ? b : a;
}
BIGNUM_NODISCARD inline const BigDecimal& max(const BigDecimal& a, const BigDecimal& b) {
    return (a < b) ? b : a;
}
BIGNUM_NODISCARD inline BigDecimal min(const BigInt& a, const BigDecimal& b) {
    BigDecimal da(a);
    return (b < da) ? b : da;
}
BIGNUM_NODISCARD inline BigDecimal min(const BigDecimal& a, const BigInt& b) {
    BigDecimal db(b);
    return (db < a) ? db : a;
}
BIGNUM_NODISCARD inline BigDecimal max(const BigInt& a, const BigDecimal& b) {
    BigDecimal da(a);
    return (da < b) ? b : da;
}
BIGNUM_NODISCARD inline BigDecimal max(const BigDecimal& a, const BigInt& b) {
    BigDecimal db(b);
    return (a < db) ? db : a;
}

BIGNUM_NODISCARD inline const BigInt& clamp(const BigInt& v, const BigInt& lo, const BigInt& hi) {
    if (hi < lo) throw std::invalid_argument("clamp: hi < lo");
    return (v < lo) ? lo : ((hi < v) ? hi : v);
}
BIGNUM_NODISCARD inline const BigDecimal& clamp(const BigDecimal& v, const BigDecimal& lo, const BigDecimal& hi) {
    if (hi < lo) throw std::invalid_argument("clamp: hi < lo");
    return (v < lo) ? lo : ((hi < v) ? hi : v);
}

} // namespace bignum
