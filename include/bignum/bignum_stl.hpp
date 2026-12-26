#pragma once

#include "bignum/bigdecimal.hpp"
#include "bignum/bigint.hpp"

#include <functional>
#include <limits>
#include <string>

#if __cplusplus >= 202002L && __has_include(<format>)
#include <format>
#endif

namespace bignum {

inline std::string to_string(const BigInt& v) { return v.toString(); }
inline std::string to_string(const BigDecimal& v) { return v.toString(); }

namespace literals {
inline BigInt operator""_bi(const char* s, size_t len) {
    return BigInt(std::string(s, len));
}
inline BigDecimal operator""_bd(const char* s, size_t len) {
    return BigDecimal(std::string(s, len));
}
} // namespace literals

} // namespace bignum

namespace std {

inline string to_string(const bignum::BigInt& v) { return v.toString(); }
inline string to_string(const bignum::BigDecimal& v) { return v.toString(); }

template <>
struct hash<bignum::BigInt> {
    size_t operator()(const bignum::BigInt& v) const noexcept { return v.hashCode(); }
};

template <>
struct hash<bignum::BigDecimal> {
    size_t operator()(const bignum::BigDecimal& v) const noexcept { return v.hashCode(); }
};

template <>
class numeric_limits<bignum::BigInt> {
public:
    static constexpr bool is_specialized = true;
    static constexpr bool is_signed = true;
    static constexpr bool is_integer = true;
    static constexpr bool is_exact = true;
    static constexpr bool has_infinity = false;
    static constexpr bool has_quiet_NaN = false;
    static constexpr bool has_signaling_NaN = false;
    static constexpr bool is_bounded = false;
    static constexpr bool is_modulo = false;
    static constexpr int digits = 0;
    static constexpr int digits10 = 0;
    static constexpr int max_digits10 = 0;
    static constexpr int radix = 2;
    static bignum::BigInt min() noexcept { return bignum::BigInt(0); }
    static bignum::BigInt max() noexcept { return bignum::BigInt(0); }
    static bignum::BigInt lowest() noexcept { return bignum::BigInt(0); }
};

template <>
class numeric_limits<bignum::BigDecimal> {
public:
    static constexpr bool is_specialized = true;
    static constexpr bool is_signed = true;
    static constexpr bool is_integer = false;
    static constexpr bool is_exact = true;
    static constexpr bool has_infinity = false;
    static constexpr bool has_quiet_NaN = false;
    static constexpr bool has_signaling_NaN = false;
    static constexpr bool is_bounded = false;
    static constexpr bool is_modulo = false;
    static constexpr int digits = 0;
    static constexpr int digits10 = 0;
    static constexpr int radix = 10;
    static bignum::BigDecimal min() noexcept { return bignum::BigDecimal(0); }
    static bignum::BigDecimal max() noexcept { return bignum::BigDecimal(0); }
    static bignum::BigDecimal lowest() noexcept { return bignum::BigDecimal(0); }
};

#if __cplusplus >= 202002L && defined(__cpp_lib_format) && __cpp_lib_format >= 202110L
template <>
struct formatter<bignum::BigInt> : formatter<std::string> {
    auto format(const bignum::BigInt& v, format_context& ctx) const {
        return formatter<std::string>::format(v.toString(), ctx);
    }
};

template <>
struct formatter<bignum::BigDecimal> : formatter<std::string> {
    auto format(const bignum::BigDecimal& v, format_context& ctx) const {
        return formatter<std::string>::format(v.toString(), ctx);
    }
};
#endif

} // namespace std
