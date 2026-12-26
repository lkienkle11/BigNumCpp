#include "bignum/bigdecimal.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <istream>
#include <ostream>
#include <stdexcept>

#if __cplusplus >= 201703L && __has_include(<charconv>)
#include <charconv>
#endif

namespace bignum {

static_assert(sizeof(BigDecimal) == 32, "BigDecimal must remain 32 bytes");

int64_t BigDecimal::default_div_scale_ = 34;
RoundingMode BigDecimal::default_rounding_ = RoundingMode::HALF_EVEN;

void BigDecimal::setDefaultScale(int64_t scale) {
    if (scale < 0) {
        throw std::invalid_argument("Default scale must be non-negative");
    }
    default_div_scale_ = scale;
}

namespace {
const int64_t kPow10CacheMax = 256;

std::array<BigInt, kPow10CacheMax + 1> make_pow10_table() {
    std::array<BigInt, kPow10CacheMax + 1> arr;
    arr[0] = BigInt(1);
    for (int64_t i = 1; i <= kPow10CacheMax; ++i) {
        arr[static_cast<size_t>(i)] = arr[static_cast<size_t>(i - 1)] * 10;
    }
    return arr;
}
} // namespace

const BigInt& BigDecimal::pow10_cached(int64_t n) {
    static const std::array<BigInt, kPow10CacheMax + 1> kTable = make_pow10_table();
    if (n >= 0 && n <= kPow10CacheMax) {
        return kTable[static_cast<size_t>(n)];
    }
    thread_local BigInt dynamic_pow;
    dynamic_pow = pow(BigInt(10), BigInt(n));
    return dynamic_pow;
}

void BigDecimal::normalize_zero() noexcept {
    if (unscaled_.isZero()) {
        scale_ = 0;
    } else if (scale_ < 0) {
        unscaled_ *= pow10_cached(-scale_);
        scale_ = 0;
    }
}

BigInt BigDecimal::round_div(const BigInt& num, const BigInt& den, RoundingMode mode) {
    if (den <= 0) {
        throw std::invalid_argument("round_div denominator must be positive");
    }
    std::pair<BigInt, BigInt> qr = divmod(num.abs(), den);
    BigInt& q = qr.first;
    const BigInt& r = qr.second;
    if (r.isZero()) {
        return num.isNegative() ? -q : q;
    }
    if (mode == RoundingMode::UNNECESSARY) {
        throw std::domain_error("Rounding necessary for exact BigDecimal operation");
    }
    bool neg = num.isNegative();
    bool inc = false;
    switch (mode) {
        case RoundingMode::UP:
            inc = true;
            break;
        case RoundingMode::DOWN:
            inc = false;
            break;
        case RoundingMode::CEILING:
            inc = !neg;
            break;
        case RoundingMode::FLOOR:
            inc = neg;
            break;
        case RoundingMode::HALF_UP: {
            BigInt twice_r = r << 1;
            inc = (twice_r >= den);
            break;
        }
        case RoundingMode::HALF_DOWN: {
            BigInt twice_r = r << 1;
            inc = (twice_r > den);
            break;
        }
        case RoundingMode::HALF_EVEN: {
            BigInt twice_r = r << 1;
            if (twice_r > den) inc = true;
            else if (twice_r == den) inc = q.isOdd();
            break;
        }
        case RoundingMode::UNNECESSARY:
            break;
    }
    if (inc) {
        ++q;
    }
    return neg ? -q : q;
}

void BigDecimal::parse_decimal_string(const char* data, size_t len) {
    if (!data || len == 0) {
        throw std::invalid_argument("Empty string passed to BigDecimal");
    }
    size_t pos = 0;
    bool neg = false;
    if (data[pos] == '-' || data[pos] == '+') {
        neg = (data[pos] == '-');
        ++pos;
    }
    if (pos >= len) {
        throw std::invalid_argument("Invalid BigDecimal string");
    }

    std::string digits;
    digits.reserve(len);
    bool seen_dot = false;
    bool seen_digit = false;
    int64_t frac_digits = 0;

    while (pos < len && data[pos] != 'e' && data[pos] != 'E') {
        char ch = data[pos++];
        if (ch == '.') {
            if (seen_dot) {
                throw std::invalid_argument("Multiple decimal points in BigDecimal");
            }
            seen_dot = true;
        } else if (ch >= '0' && ch <= '9') {
            seen_digit = true;
            digits.push_back(ch);
            if (seen_dot) {
                ++frac_digits;
            }
        } else {
            throw std::invalid_argument("Invalid character in BigDecimal");
        }
    }

    if (!seen_digit) {
        throw std::invalid_argument("No digits in BigDecimal string");
    }

    int64_t exp_val = 0;
    if (pos < len && (data[pos] == 'e' || data[pos] == 'E')) {
        ++pos;
        if (pos >= len) {
            throw std::invalid_argument("Invalid exponent in BigDecimal");
        }
        size_t exp_digits_pos = pos;
        if (data[exp_digits_pos] == '+' || data[exp_digits_pos] == '-') {
            ++exp_digits_pos;
        }
        if (exp_digits_pos >= len) {
            throw std::invalid_argument("Invalid exponent digits in BigDecimal");
        }
        for (size_t i = exp_digits_pos; i < len; ++i) {
            if (data[i] < '0' || data[i] > '9') {
                throw std::invalid_argument("Invalid character in BigDecimal exponent");
            }
        }
        std::string exp_str(data + pos, len - pos);
        char* endptr = nullptr;
        errno = 0;
        long long parsed = std::strtoll(exp_str.c_str(), &endptr, 10);
        if (errno == ERANGE || endptr != exp_str.c_str() + exp_str.size()) {
            throw std::out_of_range("Exponent overflow in BigDecimal");
        }
        exp_val = static_cast<int64_t>(parsed);
    }

    unscaled_ = BigInt(digits);
    if (neg && !unscaled_.isZero()) {
        unscaled_ = -unscaled_;
    }
    scale_ = frac_digits - exp_val;
    normalize_zero();
}

BigDecimal::BigDecimal(float v) : unscaled_(), scale_(0) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument("Non-finite float passed to BigDecimal");
    }
    char buf[64];
#if __cplusplus >= 201703L && __has_include(<charconv>)
    auto r = std::to_chars(buf, buf + sizeof(buf), v);
    parse_decimal_string(buf, static_cast<size_t>(r.ptr - buf));
#else
    int n = std::snprintf(buf, sizeof(buf), "%.7g", static_cast<double>(v));
    if (n <= 0) throw std::runtime_error("Failed to format float");
    parse_decimal_string(buf, static_cast<size_t>(n));
#endif
}

BigDecimal::BigDecimal(double v) : unscaled_(), scale_(0) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument("Non-finite double passed to BigDecimal");
    }
    char buf[64];
#if __cplusplus >= 201703L && __has_include(<charconv>)
    auto r = std::to_chars(buf, buf + sizeof(buf), v);
    parse_decimal_string(buf, static_cast<size_t>(r.ptr - buf));
#else
    int n = std::snprintf(buf, sizeof(buf), "%.15g", v);
    if (n <= 0) throw std::runtime_error("Failed to format double");
    parse_decimal_string(buf, static_cast<size_t>(n));
#endif
}

BigDecimal::BigDecimal(long double v) : unscaled_(), scale_(0) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument("Non-finite long double passed to BigDecimal");
    }
    char buf[128];
#if __cplusplus >= 201703L && __has_include(<charconv>)
    auto r = std::to_chars(buf, buf + sizeof(buf), v);
    parse_decimal_string(buf, static_cast<size_t>(r.ptr - buf));
#else
    int n = std::snprintf(buf, sizeof(buf), "%.18Lg", v);
    if (n <= 0) throw std::runtime_error("Failed to format long double");
    parse_decimal_string(buf, static_cast<size_t>(n));
#endif
}

BigDecimal::BigDecimal(const char* s) : unscaled_(), scale_(0) {
    if (!s) {
        throw std::invalid_argument("Null pointer passed to BigDecimal");
    }
    parse_decimal_string(s, std::strlen(s));
}

BigDecimal::BigDecimal(const std::string& s) : unscaled_(), scale_(0) {
    parse_decimal_string(s.data(), s.size());
}

#if __cplusplus >= 201703L
BigDecimal::BigDecimal(std::string_view sv) : unscaled_(), scale_(0) {
    parse_decimal_string(sv.data(), sv.size());
}
#endif

BigDecimal BigDecimal::fromExactBinaryFloat(double v) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument("Non-finite double passed to fromExactBinaryFloat");
    }
    if (v == 0.0) return BigDecimal();
    int exp = 0;
    double frac = std::frexp(v, &exp);
    int64_t mant = static_cast<int64_t>(std::ldexp(frac, 53));
    int e = exp - 53;
    while (mant != 0 && (mant & 1) == 0) {
        mant >>= 1;
        ++e;
    }
    if (e >= 0) {
        return BigDecimal(BigInt(mant) << e, 0);
    }
    int64_t neg_e = -e;
    BigInt u = BigInt(mant) * pow(BigInt(5), BigInt(neg_e));
    return BigDecimal(u, neg_e);
}

BigDecimal BigDecimal::fromExactBinaryFloat(long double v) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument("Non-finite long double passed to fromExactBinaryFloat");
    }
    if (v == 0.0L) return BigDecimal();
    int exp = 0;
    long double frac = std::frexp(v, &exp);
#if defined(__SIZEOF_INT128__)
    int128_t mant = static_cast<int128_t>(std::ldexp(frac, 64));
    int e = exp - 64;
#else
    int64_t mant = static_cast<int64_t>(std::ldexp(frac, 53));
    int e = exp - 53;
#endif
    while (mant != 0 && (mant & 1) == 0) {
        mant >>= 1;
        ++e;
    }
    if (e >= 0) {
        return BigDecimal(BigInt(mant) << e, 0);
    }
    int64_t neg_e = -e;
    BigInt u = BigInt(mant) * pow(BigInt(5), BigInt(neg_e));
    return BigDecimal(u, neg_e);
}

bool BigDecimal::isInteger() const {
    if (unscaled_.isZero() || scale_ == 0) return true;
    return stripTrailingZeros().scale_ == 0;
}

BigDecimal BigDecimal::abs() const {
    return BigDecimal(unscaled_.abs(), scale_);
}

BigDecimal BigDecimal::stripTrailingZeros() const {
    if (unscaled_.isZero()) return BigDecimal();
    if (scale_ == 0) return *this;
    BigInt u = unscaled_;
    int64_t s = scale_;
    const uint64_t k10e18 = 1000000000000000000ULL; // 10^18 < 2^60
    const uint64_t k10e9 = 1000000000ULL;
    const uint64_t k10e4 = 10000ULL;
    while (s >= 18) {
        std::pair<BigInt, BigInt> qr = divmod(u, BigInt(k10e18));
        if (!qr.second.isZero()) break;
        u = std::move(qr.first);
        s -= 18;
    }
    while (s >= 9) {
        std::pair<BigInt, BigInt> qr = divmod(u, BigInt(k10e9));
        if (!qr.second.isZero()) break;
        u = std::move(qr.first);
        s -= 9;
    }
    while (s >= 4) {
        std::pair<BigInt, BigInt> qr = divmod(u, BigInt(k10e4));
        if (!qr.second.isZero()) break;
        u = std::move(qr.first);
        s -= 4;
    }
    while (s > 0 && (u % 10).isZero()) {
        u /= 10;
        --s;
    }
    return BigDecimal(std::move(u), s);
}

BigDecimal BigDecimal::setScale(int64_t new_scale, RoundingMode mode) const {
    if (new_scale < 0) {
        BigInt factor = pow(BigInt(10), BigInt(scale_ - new_scale));
        BigInt q = round_div(unscaled_, factor, mode);
        return BigDecimal(q * pow(BigInt(10), BigInt(-new_scale)), 0);
    }
    if (new_scale == scale_) return *this;
    if (unscaled_.isZero()) return BigDecimal();
    if (new_scale > scale_) {
        return BigDecimal(unscaled_ * pow10_cached(new_scale - scale_), new_scale);
    }
    const BigInt& factor = pow10_cached(scale_ - new_scale);
    return BigDecimal(round_div(unscaled_, factor, mode), new_scale);
}

BigDecimal BigDecimal::floor() const { return setScale(0, RoundingMode::FLOOR); }
BigDecimal BigDecimal::ceil() const { return setScale(0, RoundingMode::CEILING); }
BigDecimal BigDecimal::trunc() const { return setScale(0, RoundingMode::DOWN); }

BigDecimal BigDecimal::movePointLeft(int64_t n) const {
    return BigDecimal(unscaled_, scale_ + n);
}

BigDecimal BigDecimal::movePointRight(int64_t n) const {
    return BigDecimal(unscaled_, scale_ - n);
}

BigInt BigDecimal::toBigInt() const {
    if (unscaled_.isZero()) return BigInt(0);
    if (scale_ == 0) return unscaled_;
    return unscaled_ / pow10_cached(scale_);
}

BigInt BigDecimal::toBigIntExact() const {
    if (unscaled_.isZero()) return BigInt(0);
    if (scale_ == 0) return unscaled_;
    std::pair<BigInt, BigInt> qr = divmod(unscaled_, pow10_cached(scale_));
    if (!qr.second.isZero()) {
        throw std::domain_error("Rounding necessary in toBigIntExact");
    }
    return qr.first;
}

double BigDecimal::toDouble() const {
    if (unscaled_.isZero()) return 0.0;
    std::string s = toString();
    return std::strtod(s.c_str(), nullptr);
}

long double BigDecimal::toLongDouble() const {
    if (unscaled_.isZero()) return 0.0L;
    std::string s = toString();
    return std::strtold(s.c_str(), nullptr);
}

std::string BigDecimal::toPlainString() const {
    if (unscaled_.isZero()) return "0";
    bool neg = unscaled_.isNegative();
    std::string digits = unscaled_.abs().toString();
    if (scale_ == 0) {
        return neg ? ("-" + digits) : digits;
    }
    std::string out;
    size_t s = static_cast<size_t>(scale_);
    if (digits.size() <= s) {
        out.reserve(s + 3);
        if (neg) out.push_back('-');
        out.append("0.");
        out.append(s - digits.size(), '0');
        out.append(digits);
    } else {
        size_t int_len = digits.size() - s;
        out.reserve(digits.size() + 2);
        if (neg) out.push_back('-');
        out.append(digits, 0, int_len);
        out.push_back('.');
        out.append(digits, int_len, s);
    }
    return out;
}

std::string BigDecimal::toString() const {
    return toPlainString();
}

std::string BigDecimal::toScientificString() const {
    if (unscaled_.isZero()) return "0";
    bool neg = unscaled_.isNegative();
    std::string digits = unscaled_.abs().toString();
    int64_t adj_exp = static_cast<int64_t>(digits.size()) - 1 - scale_;
    std::string out;
    if (neg) out.push_back('-');
    out.push_back(digits[0]);
    if (digits.size() > 1) {
        out.push_back('.');
        out.append(digits, 1, digits.size() - 1);
    }
    if (adj_exp != 0) {
        out.push_back('E');
        if (adj_exp > 0) out.push_back('+');
        out.append(std::to_string(adj_exp));
    }
    return out;
}

size_t BigDecimal::hashCode() const noexcept {
    BigDecimal canonical = stripTrailingZeros();
    size_t h1 = canonical.unscaled_.hashCode();
    size_t h2 = std::hash<int64_t>{}(canonical.scale_);
    return h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2));
}

BigDecimal BigDecimal::operator-() const {
    return BigDecimal(-unscaled_, scale_);
}

BigDecimal& BigDecimal::operator++() {
    *this += BigDecimal(BigInt(1));
    return *this;
}

BigDecimal BigDecimal::operator++(int) {
    BigDecimal old = *this;
    ++(*this);
    return old;
}

BigDecimal& BigDecimal::operator--() {
    *this -= BigDecimal(BigInt(1));
    return *this;
}

BigDecimal BigDecimal::operator--(int) {
    BigDecimal old = *this;
    --(*this);
    return old;
}

BigDecimal operator+(const BigDecimal& lhs, const BigDecimal& rhs) {
    if (lhs.isZero()) return rhs;
    if (rhs.isZero()) return lhs;
    if (lhs.scale_ == rhs.scale_) {
        return BigDecimal(lhs.unscaled_ + rhs.unscaled_, lhs.scale_);
    }
    if (lhs.scale_ < rhs.scale_) {
        BigInt scaled = lhs.unscaled_ * BigDecimal::pow10_cached(rhs.scale_ - lhs.scale_);
        return BigDecimal(scaled + rhs.unscaled_, rhs.scale_);
    }
    BigInt scaled = rhs.unscaled_ * BigDecimal::pow10_cached(lhs.scale_ - rhs.scale_);
    return BigDecimal(lhs.unscaled_ + scaled, lhs.scale_);
}

BigDecimal operator-(const BigDecimal& lhs, const BigDecimal& rhs) {
    if (rhs.isZero()) return lhs;
    if (lhs.isZero()) return -rhs;
    if (lhs.scale_ == rhs.scale_) {
        return BigDecimal(lhs.unscaled_ - rhs.unscaled_, lhs.scale_);
    }
    if (lhs.scale_ < rhs.scale_) {
        BigInt scaled = lhs.unscaled_ * BigDecimal::pow10_cached(rhs.scale_ - lhs.scale_);
        return BigDecimal(scaled - rhs.unscaled_, rhs.scale_);
    }
    BigInt scaled = rhs.unscaled_ * BigDecimal::pow10_cached(lhs.scale_ - rhs.scale_);
    return BigDecimal(lhs.unscaled_ - scaled, lhs.scale_);
}

BigDecimal operator*(const BigDecimal& lhs, const BigDecimal& rhs) {
    if (lhs.isZero() || rhs.isZero()) return BigDecimal();
    return BigDecimal(lhs.unscaled_ * rhs.unscaled_, lhs.scale_ + rhs.scale_);
}

BigDecimal BigDecimal::divide(const BigDecimal& divisor, int64_t target_scale,
                              RoundingMode mode) const {
    if (divisor.isZero()) {
        throw std::domain_error("BigDecimal division by zero");
    }
    if (isZero()) return BigDecimal();

    int64_t shift = target_scale + divisor.scale_ - scale_;
    BigInt num = (shift >= 0) ? (unscaled_ * pow10_cached(shift)) : unscaled_;
    BigInt den = (shift < 0) ? (divisor.unscaled_ * pow10_cached(-shift)) : divisor.unscaled_;
    if (den.isNegative()) {
        num = -num;
        den = -den;
    }
    BigInt q = round_div(num, den, mode);
    return BigDecimal(std::move(q), target_scale);
}

BigDecimal BigDecimal::divideExact(const BigDecimal& divisor) const {
    if (divisor.isZero()) {
        throw std::domain_error("BigDecimal division by zero");
    }
    if (isZero()) return BigDecimal();
    BigInt num = unscaled_;
    BigInt den = divisor.unscaled_;
    if (den.isNegative()) {
        num = -num;
        den = -den;
    }
    BigInt g = gcd(num.abs(), den);
    num /= g;
    den /= g;

    int64_t c2 = 0;
    while (den.isEven()) {
        den >>= 1;
        ++c2;
    }
    int64_t c5 = 0;
    while ((den % 5).isZero()) {
        den /= 5;
        ++c5;
    }
    if (den != 1) {
        throw std::domain_error("Non-terminating decimal expansion in divideExact");
    }
    int64_t extra = std::max(c2, c5);
    if (c2 < extra) num *= pow(BigInt(2), BigInt(extra - c2));
    if (c5 < extra) num *= pow(BigInt(5), BigInt(extra - c5));
    return BigDecimal(std::move(num), scale_ - divisor.scale_ + extra).stripTrailingZeros();
}

BigDecimal BigDecimal::divideToIntegralValue(const BigDecimal& divisor) const {
    if (divisor.isZero()) {
        throw std::domain_error("BigDecimal division by zero");
    }
    if (isZero()) return BigDecimal();
    int64_t max_s = std::max(scale_, divisor.scale_);
    BigInt a = (scale_ < max_s) ? (unscaled_ * pow10_cached(max_s - scale_)) : unscaled_;
    BigInt b = (divisor.scale_ < max_s)
                   ? (divisor.unscaled_ * pow10_cached(max_s - divisor.scale_))
                   : divisor.unscaled_;
    return BigDecimal(a / b, 0);
}

BigDecimal operator/(const BigDecimal& lhs, const BigDecimal& rhs) {
    if (rhs.isZero()) {
        throw std::domain_error("BigDecimal division by zero");
    }
    if (lhs.isZero()) return BigDecimal();

    // Fast O(1) upper-bound decimal digit difference via bitLength (no toString conversion!)
    uint64_t rhs_bits = static_cast<uint64_t>(rhs.unscaled_.bitLength());
    uint64_t lhs_bits = static_cast<uint64_t>(lhs.unscaled_.bitLength());
    int64_t extra_sig = 0;
    if (rhs_bits > lhs_bits) {
        extra_sig = static_cast<int64_t>(((rhs_bits - lhs_bits) * 30103ULL) / 100000ULL + 1ULL);
    }
    int64_t target_scale =
        std::max<int64_t>({lhs.scale_ - rhs.scale_,
                           BigDecimal::default_div_scale_ + extra_sig,
                           0});
    return lhs.divide(rhs, target_scale, BigDecimal::default_rounding_).stripTrailingZeros();
}

BigDecimal operator%(const BigDecimal& lhs, const BigDecimal& rhs) {
    BigDecimal q = lhs.divideToIntegralValue(rhs);
    return lhs - q * rhs;
}

BigDecimal& BigDecimal::operator/=(const BigDecimal& rhs) {
    *this = *this / rhs;
    return *this;
}
BigDecimal& BigDecimal::operator%=(const BigDecimal& rhs) {
    *this = *this % rhs;
    return *this;
}

int BigDecimal::compare_slow(const BigDecimal& rhs) const {
    int ls = sign();
    int rs = rhs.sign();
    if (ls != rs) return ls < rs ? -1 : 1;
    if (ls == 0) return 0;
    if (scale_ < rhs.scale_) {
        BigInt scaled = unscaled_ * BigDecimal::pow10_cached(rhs.scale_ - scale_);
        return scaled.compare(rhs.unscaled_);
    }
    BigInt scaled = rhs.unscaled_ * BigDecimal::pow10_cached(scale_ - rhs.scale_);
    return unscaled_.compare(scaled);
}

std::ostream& operator<<(std::ostream& os, const BigDecimal& v) {
    return os << v.toString();
}

std::istream& operator>>(std::istream& is, BigDecimal& v) {
    std::string s;
    if (is >> s) {
        try {
            v = BigDecimal(s);
        } catch (...) {
            is.setstate(std::ios_base::failbit);
        }
    }
    return is;
}

BigDecimal abs(const BigDecimal& v) { return v.abs(); }
BigDecimal floor(const BigDecimal& v) { return v.floor(); }
BigDecimal ceil(const BigDecimal& v) { return v.ceil(); }
BigDecimal round(const BigDecimal& v, int64_t decimal_places, RoundingMode mode) {
    return v.round(decimal_places, mode);
}

BigDecimal pow(const BigDecimal& base, int64_t exp) {
    if (exp == 0) return BigDecimal(1);
    if (exp < 0) {
        BigDecimal pos_pow = pow(base, -exp);
        return BigDecimal(1) / pos_pow;
    }
    BigDecimal res(1);
    BigDecimal b = base;
    uint64_t e = static_cast<uint64_t>(exp);
    while (e > 0) {
        if (e & 1ULL) res *= b;
        e >>= 1;
        if (e > 0) b *= b;
    }
    return res;
}

BigDecimal sqrt(const BigDecimal& v, int64_t scale) {
    if (v.isNegative()) {
        throw std::domain_error("sqrt of negative BigDecimal");
    }
    if (scale < 0) {
        throw std::invalid_argument("scale must be non-negative in BigDecimal sqrt");
    }
    if (v.isZero()) return BigDecimal();

    int64_t work_scale = scale + 4;
    int64_t shift = 2 * work_scale - v.scale();
    BigInt scaled = (shift >= 0) ? (v.unscaledValue() * pow(BigInt(10), BigInt(shift)))
                                 : (v.unscaledValue() / pow(BigInt(10), BigInt(-shift)));
    BigInt root = sqrt(scaled);
    return BigDecimal(std::move(root), work_scale).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

} // namespace bignum
