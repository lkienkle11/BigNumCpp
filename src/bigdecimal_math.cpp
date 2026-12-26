#include "bignum/bigdecimal.hpp"

#include <algorithm>
#include <stdexcept>

namespace bignum {

namespace {

BigInt pow10_big(int64_t n) {
    if (n <= 0) return BigInt(1);
    return pow(BigInt(10), BigInt(n));
}

// Computes arctan(1/q) * 10^work_scale as a BigInt
BigInt arctan_inv_scaled(int64_t q, const BigInt& one) {
    BigInt q2(q * q);
    BigInt term = one / q;
    BigInt sum = term;
    int64_t k = 1;
    bool sub = true;
    while (!term.isZero()) {
        term /= q2;
        if (term.isZero()) break;
        BigInt addend = term / (2 * k + 1);
        if (addend.isZero()) break;
        if (sub) sum -= addend;
        else sum += addend;
        sub = !sub;
        ++k;
    }
    return sum;
}

// Computes 2 * atanh(1/q) * 10^work_scale = ln((q+1)/(q-1)) * 10^work_scale
BigInt two_atanh_inv_scaled(int64_t q, const BigInt& one) {
    BigInt q2(q * q);
    BigInt term = (one * 2) / q;
    BigInt sum = term;
    int64_t k = 1;
    while (!term.isZero()) {
        term /= q2;
        if (term.isZero()) break;
        BigInt addend = term / (2 * k + 1);
        if (addend.isZero()) break;
        sum += addend;
        ++k;
    }
    return sum;
}

BigDecimal ln2_cached(int64_t scale) {
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal cached_ln2;
    if (scale <= cached_scale) {
        return cached_ln2.setScale(scale, RoundingMode::HALF_EVEN);
    }
    int64_t work = scale + 16;
    BigInt one = pow10_big(work);
    // ln(2) = 14*atanh(1/31) + 10*atanh(1/49) + 6*atanh(1/161)
    // Equivalently verified identity:
    // 2*atanh(1/3) = ln(2), or faster: 2*atanh(1/7) + 2*atanh(1/5) = ln(4/3 * 3/2) = ln(2)!
    // Check: (8/6)*(6/4) = 8/4 = 2! Exact!
    BigInt val = two_atanh_inv_scaled(5, one) + two_atanh_inv_scaled(7, one);
    cached_ln2 = BigDecimal(val, work);
    cached_scale = work;
    return cached_ln2.setScale(scale, RoundingMode::HALF_EVEN);
}

BigDecimal ln10_cached(int64_t scale) {
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal cached_ln10;
    if (scale <= cached_scale) {
        return cached_ln10.setScale(scale, RoundingMode::HALF_EVEN);
    }
    int64_t work = scale + 16;
    BigInt one = pow10_big(work);
    // ln(10) = 3*ln(2) + ln(5/4) = 3*ln(2) + 2*atanh(1/9)
    BigInt ln2_w = ln2_cached(work).unscaledValue();
    BigInt val = ln2_w * 3 + two_atanh_inv_scaled(9, one);
    cached_ln10 = BigDecimal(val, work);
    cached_scale = work;
    return cached_ln10.setScale(scale, RoundingMode::HALF_EVEN);
}

void sincos_reduced(const BigDecimal& r2, int64_t work_scale,
                    BigDecimal& out_sin, BigDecimal& out_cos) {
    BigInt one = pow10_big(work_scale);
    BigInt u = r2.setScale(work_scale, RoundingMode::HALF_EVEN).unscaledValue();
    BigInt u2 = (u * u) / one;

    // sin(u) = u - u^3/3! + u^5/5! - ...
    BigInt s_term = u;
    BigInt s_sum = s_term;
    int64_t k = 1;
    while (!s_term.isZero()) {
        s_term = -((s_term * u2) / one) / ((2 * k) * (2 * k + 1));
        if (s_term.isZero()) break;
        s_sum += s_term;
        ++k;
    }

    // cos(u) = 1 - u^2/2! + u^4/4! - ...
    BigInt c_term = one;
    BigInt c_sum = c_term;
    k = 1;
    while (!c_term.isZero()) {
        c_term = -((c_term * u2) / one) / ((2 * k - 1) * (2 * k));
        if (c_term.isZero()) break;
        c_sum += c_term;
        ++k;
    }

    out_sin = BigDecimal(s_sum, work_scale);
    out_cos = BigDecimal(c_sum, work_scale);
}

void sincos_impl(const BigDecimal& x, int64_t work_scale,
                 BigDecimal& out_sin, BigDecimal& out_cos) {
    if (x.isZero()) {
        out_sin = BigDecimal(0);
        out_cos = BigDecimal(1);
        return;
    }

    // Estimate integer digits of |x| to preserve full precision during 2*pi reduction
    int64_t int_digits = 0;
    if (!x.isZero()) {
        int64_t mag_digits = log10(x.unscaledValue().abs()) + 1 - x.scale();
        if (mag_digits > 0) int_digits = mag_digits;
    }

    BigDecimal r = x;
    if (x.abs() > BigDecimal("0.8")) {
        int64_t red_scale = work_scale + int_digits + 16;
        BigDecimal p = pi(red_scale);
        BigDecimal two_pi = p * 2;
        BigDecimal k = x.divide(two_pi, 0, RoundingMode::HALF_EVEN);
        r = x - k * two_pi;
    }

    BigDecimal half_pi = pi(work_scale + 16).divide(BigDecimal(2), work_scale + 16, RoundingMode::HALF_EVEN);
    BigDecimal q_dec = r.divide(half_pi, 0, RoundingMode::HALF_EVEN);
    int q_int = static_cast<int>(q_dec.toBigInt().toInt64());
    BigDecimal r2 = r - q_dec * half_pi;

    BigDecimal s_r2, c_r2;
    sincos_reduced(r2, work_scale + 8, s_r2, c_r2);

    int quad = ((q_int % 4) + 4) % 4;
    switch (quad) {
        case 0:
            out_sin = s_r2;
            out_cos = c_r2;
            break;
        case 1:
            out_sin = c_r2;
            out_cos = -s_r2;
            break;
        case 2:
            out_sin = -s_r2;
            out_cos = -c_r2;
            break;
        default:
            out_sin = -c_r2;
            out_cos = s_r2;
            break;
    }
}

} // namespace

BigDecimal pi(int64_t scale) {
    if (scale < 0) {
        throw std::invalid_argument("pi scale must be non-negative");
    }
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal cached_pi;
    if (scale <= cached_scale) {
        return cached_pi.setScale(scale, RoundingMode::HALF_EVEN);
    }
    int64_t work = scale + 16;
    BigInt one = pow10_big(work);
    // Machin formula: pi = 16 * arctan(1/5) - 4 * arctan(1/239)
    BigInt p = arctan_inv_scaled(5, one) * 16 - arctan_inv_scaled(239, one) * 4;
    cached_pi = BigDecimal(p, work);
    cached_scale = work;
    return cached_pi.setScale(scale, RoundingMode::HALF_EVEN);
}

BigDecimal sin(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("sin scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    BigDecimal s, c;
    sincos_impl(x, scale + 16, s, c);
    return s.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal cos(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cos scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    BigDecimal s, c;
    sincos_impl(x, scale + 16, s, c);
    return c.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal tan(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("tan scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    BigDecimal s, c;
    sincos_impl(x, scale + 20, s, c);
    if (c.setScale(scale + 12, RoundingMode::HALF_EVEN).isZero()) {
        throw std::domain_error("tan undefined near odd multiple of pi/2");
    }
    return s.divide(c, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal exp(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("exp scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    if (x.isNegative()) {
        BigDecimal neg_x = -x;
        // If e^(-|x|) < 0.5 * 10^(-scale), rounded result is 0
        if (neg_x > BigDecimal(scale + 10) * BigDecimal("2.303")) {
            return BigDecimal(0);
        }
        BigDecimal e_pos = exp(neg_x, scale + 20);
        return BigDecimal(1).divide(e_pos, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }

    if (x > BigDecimal(100000)) {
        throw std::overflow_error("exp argument too large for decimal expansion");
    }

    // Halving argument reduction: u = x / 2^m < 0.05
    int m = 0;
    BigDecimal u = x;
    BigDecimal thresh("0.05");
    while (u > thresh) {
        u = u * BigDecimal("0.5");
        ++m;
    }

    int64_t work = scale + 24 + m;
    BigInt one = pow10_big(work);
    BigInt u_scaled = u.setScale(work, RoundingMode::HALF_EVEN).unscaledValue();

    BigInt term = one;
    BigInt sum = one;
    int64_t k = 1;
    while (!term.isZero()) {
        term = (term * u_scaled) / (one * k);
        if (term.isZero()) break;
        sum += term;
        ++k;
    }

    for (int i = 0; i < m; ++i) {
        sum = (sum * sum) / one;
    }
    return BigDecimal(sum, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal ln(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("ln scale must be non-negative");
    if (x <= 0) throw std::domain_error("ln of non-positive BigDecimal");
    if (x == 1) return BigDecimal(0);

    // Normalize x = y * 2^k * 10^p with y in [0.75, 1.5)
    int64_t digits = log10(x.unscaledValue()) + 1;
    int64_t p = digits - 1 - x.scale();
    BigDecimal y = x.movePointLeft(p); // y in [1, 10)

    int64_t k = 0;
    BigDecimal low("0.75");
    BigDecimal high("1.5");
    while (y >= high) {
        y *= BigDecimal("0.5");
        ++k;
    }
    while (y < low) {
        y *= 2;
        --k;
    }

    int64_t work = scale + 24;
    BigInt one = pow10_big(work);

    // ln(y) = 2 * sum_{j=0..inf} z^(2j+1) / (2j+1), where z = (y - 1) / (y + 1), |z| <= 1/7
    BigDecimal z_dec = (y - 1).divide(y + 1, work, RoundingMode::HALF_EVEN);
    BigInt z = z_dec.unscaledValue();
    BigInt z2 = (z * z) / one;

    BigInt term = z * 2;
    BigInt sum = term;
    int64_t j = 1;
    while (!term.isZero()) {
        term = (term * z2) / one;
        if (term.isZero()) break;
        BigInt addend = term / (2 * j + 1);
        if (addend.isZero()) break;
        sum += addend;
        ++j;
    }

    BigDecimal res(sum, work);
    if (k != 0) res += BigDecimal(k) * ln2_cached(work);
    if (p != 0) res += BigDecimal(p) * ln10_cached(work);
    return res.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal log(const BigDecimal& x, int64_t scale) {
    return ln(x, scale);
}

BigDecimal log2(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("log2 scale must be non-negative");
    int64_t work = scale + 20;
    BigDecimal num = ln(x, work);
    BigDecimal den = ln2_cached(work);
    return num.divide(den, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal log10(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("log10 scale must be non-negative");
    int64_t work = scale + 20;
    BigDecimal num = ln(x, work);
    BigDecimal den = ln10_cached(work);
    return num.divide(den, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal pow(const BigDecimal& base, const BigDecimal& exp_val, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("pow scale must be non-negative");
    if (exp_val.isZero()) return BigDecimal(1);
    if (base.isZero()) {
        if (exp_val.isNegative()) throw std::domain_error("0 raised to negative exponent");
        return BigDecimal(0);
    }
    if (exp_val.isInteger() && exp_val.abs() <= BigDecimal(1000000)) {
        int64_t e = exp_val.toBigInt().toInt64();
        if (e >= 0) {
            return pow(base, e);
        }
        BigDecimal pos_p = pow(base, -e);
        return BigDecimal(1).divide(pos_p, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    if (base.isNegative()) {
        throw std::domain_error("Negative base with non-integer exponent in BigDecimal pow");
    }
    int64_t work = scale + 24;
    BigDecimal l = ln(base, work);
    return exp(exp_val * l, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

} // namespace bignum
