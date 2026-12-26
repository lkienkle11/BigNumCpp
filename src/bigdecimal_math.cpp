#include "bignum/bignum_math.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>

namespace bignum {

namespace {

const BigInt& pow10_big(int64_t n) {
    static const int64_t kCacheMax = 256;
    struct TableHolder {
        std::array<BigInt, 257> arr;
        TableHolder() {
            arr[0] = BigInt(1);
            for (int64_t i = 1; i <= kCacheMax; ++i) {
                arr[static_cast<size_t>(i)] = arr[static_cast<size_t>(i - 1)] * 10;
            }
        }
    };
    static const TableHolder kTable;
    if (n <= 0) return kTable.arr[0];
    if (n <= kCacheMax) return kTable.arr[static_cast<size_t>(n)];
    thread_local BigInt dyn;
    dyn = pow(BigInt(10), BigInt(n));
    return dyn;
}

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
    BigInt ln2_w = ln2_cached(work).unscaledValue();
    BigInt val = ln2_w * 3 + two_atanh_inv_scaled(9, one);
    cached_ln10 = BigDecimal(val, work);
    cached_scale = work;
    return cached_ln10.setScale(scale, RoundingMode::HALF_EVEN);
}

void sincos_reduced(const BigDecimal& r2, int64_t work_scale,
                    BigDecimal& out_sin, BigDecimal& out_cos) {
    // 3 argument halvings: u = r2 / 8 => |u| < pi/32 < 0.1, so Taylor converges in ~7-8 terms
    int64_t calc_scale = work_scale + 10;
    BigInt one = pow10_big(calc_scale);
    BigInt r2_scaled = r2.setScale(calc_scale, RoundingMode::HALF_EVEN).unscaledValue();
    BigInt u = r2_scaled / 8;
    BigInt u2 = (u * u) / one;

    BigInt s_term = u;
    BigInt s_sum = s_term;
    int64_t k = 1;
    while (!s_term.isZero()) {
        s_term = -((s_term * u2) / one) / ((2 * k) * (2 * k + 1));
        if (s_term.isZero()) break;
        s_sum += s_term;
        ++k;
    }

    BigInt c_term = one;
    BigInt c_sum = c_term;
    k = 1;
    while (!c_term.isZero()) {
        c_term = -((c_term * u2) / one) / ((2 * k - 1) * (2 * k));
        if (c_term.isZero()) break;
        c_sum += c_term;
        ++k;
    }

    // 3 angle doublings: sin(2t) = 2*s*c, cos(2t) = c^2 - s^2
    for (int step = 0; step < 3; ++step) {
        BigInt s_next = ((s_sum * c_sum) * 2) / one;
        BigInt c_next = (c_sum * c_sum - s_sum * s_sum) / one;
        s_sum = std::move(s_next);
        c_sum = std::move(c_next);
    }

    out_sin = BigDecimal(s_sum, calc_scale).setScale(work_scale, RoundingMode::HALF_EVEN);
    out_cos = BigDecimal(c_sum, calc_scale).setScale(work_scale, RoundingMode::HALF_EVEN);
}

void sincos_impl(const BigDecimal& x, int64_t work_scale,
                 BigDecimal& out_sin, BigDecimal& out_cos) {
    if (x.isZero()) {
        out_sin = BigDecimal(0);
        out_cos = BigDecimal(1);
        return;
    }

    if (x.abs() <= BigDecimal("0.4")) {
        sincos_reduced(x, work_scale, out_sin, out_cos);
        return;
    }

    int64_t int_digits = 0;
    int64_t mag_digits = log10(x.unscaledValue().abs()) + 1 - x.scale();
    if (mag_digits > 0) int_digits = mag_digits;

    BigDecimal r = x;
    if (x.abs() > BigDecimal("0.8")) {
        int64_t red_scale = work_scale + int_digits + 16;
        BigDecimal p = pi(red_scale);
        BigDecimal two_pi = p * 2;
        BigDecimal k = x.divide(two_pi, 0, RoundingMode::HALF_EVEN);
        r = x - k * two_pi;
    }

    BigDecimal half_pi = (pi(work_scale + 16) * BigDecimal("0.5")).setScale(work_scale + 16, RoundingMode::HALF_EVEN);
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

BigDecimal atan_unit_interval(const BigDecimal& x, int64_t work_scale) {
    // x in [0, 1]. Reduce using atan(x) = 2 * atan(x / (1 + sqrt(1 + x^2))) until x <= 0.04
    BigDecimal u = x;
    int reductions = 0;
    BigDecimal thresh("0.04");
    while (u > thresh) {
        BigDecimal root = sqrt(BigDecimal(1) + u * u, work_scale + 8);
        u = u.divide(BigDecimal(1) + root, work_scale + 8, RoundingMode::HALF_EVEN);
        ++reductions;
    }

    BigInt one = pow10_big(work_scale);
    BigInt u_s = u.setScale(work_scale, RoundingMode::HALF_EVEN).unscaledValue();
    BigInt u2 = (u_s * u_s) / one;
    BigInt term = u_s;
    BigInt sum = term;
    int64_t k = 1;
    bool sub = true;
    while (!term.isZero()) {
        term = (term * u2) / one;
        if (term.isZero()) break;
        BigInt addend = term / (2 * k + 1);
        if (addend.isZero()) break;
        if (sub) sum -= addend;
        else sum += addend;
        sub = !sub;
        ++k;
    }
    if (reductions > 0) {
        sum <<= reductions;
    }
    return BigDecimal(sum, work_scale);
}

} // namespace

BigDecimal pi(int64_t scale) {
    if (scale < 0) throw std::invalid_argument("pi scale must be non-negative");
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal cached_pi;
    if (scale <= cached_scale) {
        return cached_pi.setScale(scale, RoundingMode::HALF_EVEN);
    }
    int64_t work = scale + 16;
    BigInt one = pow10_big(work);
    BigInt p = arctan_inv_scaled(5, one) * 16 - arctan_inv_scaled(239, one) * 4;
    cached_pi = BigDecimal(p, work);
    cached_scale = work;
    return cached_pi.setScale(scale, RoundingMode::HALF_EVEN);
}

BigDecimal tau(int64_t scale) {
    return (pi(scale + 2) * 2).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal e_const(int64_t scale) {
    return exp(BigDecimal(1), scale);
}

BigDecimal phi(int64_t scale) {
    if (scale < 0) throw std::invalid_argument("phi scale must be non-negative");
    return ((BigDecimal(1) + sqrt(BigDecimal(5), scale + 6)) / 2)
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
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

BigDecimal cot(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cot scale must be non-negative");
    if (x.isZero()) throw std::domain_error("cot(0) is undefined");
    BigDecimal s, c;
    sincos_impl(x, scale + 20, s, c);
    if (s.setScale(scale + 12, RoundingMode::HALF_EVEN).isZero()) {
        throw std::domain_error("cot undefined near multiple of pi");
    }
    return c.divide(s, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal sec(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("sec scale must be non-negative");
    BigDecimal c = cos(x, scale + 16);
    if (c.setScale(scale + 12, RoundingMode::HALF_EVEN).isZero()) {
        throw std::domain_error("sec undefined near odd multiple of pi/2");
    }
    return BigDecimal(1).divide(c, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal csc(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("csc scale must be non-negative");
    if (x.isZero()) throw std::domain_error("csc(0) is undefined");
    BigDecimal s = sin(x, scale + 16);
    if (s.setScale(scale + 12, RoundingMode::HALF_EVEN).isZero()) {
        throw std::domain_error("csc undefined near multiple of pi");
    }
    return BigDecimal(1).divide(s, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal atan(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("atan scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) return -atan(-x, scale);

    int64_t work = scale + 20;
    if (x > 1) {
        BigDecimal inv = BigDecimal(1).divide(x, work + 8, RoundingMode::HALF_EVEN);
        BigDecimal half_pi = pi(work).divide(BigDecimal(2), work, RoundingMode::HALF_EVEN);
        return (half_pi - atan_unit_interval(inv, work))
            .setScale(scale, RoundingMode::HALF_EVEN)
            .stripTrailingZeros();
    }
    return atan_unit_interval(x, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal acot(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("acot scale must be non-negative");
    int64_t work = scale + 16;
    BigDecimal half_pi = pi(work).divide(BigDecimal(2), work, RoundingMode::HALF_EVEN);
    return (half_pi - atan(x, work)).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal atan2(const BigDecimal& y, const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("atan2 scale must be non-negative");
    if (x.isZero() && y.isZero()) {
        throw std::domain_error("atan2(0, 0) is undefined");
    }
    int64_t work = scale + 20;
    if (x.isZero()) {
        BigDecimal half_pi = pi(scale + 8).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN);
        return y.isPositive() ? half_pi.stripTrailingZeros() : (-half_pi).stripTrailingZeros();
    }
    if (y.isZero()) {
        return x.isPositive() ? BigDecimal(0) : pi(scale).stripTrailingZeros();
    }
    BigDecimal ratio = y.divide(x, work, RoundingMode::HALF_EVEN);
    BigDecimal a = atan(ratio, work);
    if (x.isPositive()) {
        return a.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    BigDecimal p = pi(work);
    BigDecimal res = y.isNegative() ? (a - p) : (a + p);
    return res.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal asin(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("asin scale must be non-negative");
    if (x.abs() > 1) throw std::domain_error("asin domain error: |x| > 1");
    if (x.isZero()) return BigDecimal(0);
    int64_t work = scale + 20;
    if (x == 1) return pi(work).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    if (x == -1) return (-pi(work)).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    BigDecimal root = sqrt(BigDecimal(1) - x * x, work + 8);
    return atan2(x, root, scale);
}

BigDecimal acos(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("acos scale must be non-negative");
    if (x.abs() > 1) throw std::domain_error("acos domain error: |x| > 1");
    int64_t work = scale + 20;
    if (x == 1) return BigDecimal(0);
    if (x == -1) return pi(scale).stripTrailingZeros();
    if (x.isZero()) return pi(work).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    BigDecimal root = sqrt(BigDecimal(1) - x * x, work + 8);
    return atan2(root, x, scale);
}

BigDecimal exp(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("exp scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    if (x.isNegative()) {
        BigDecimal neg_x = -x;
        if (neg_x > BigDecimal(scale + 10) * BigDecimal("2.303")) {
            return BigDecimal(0);
        }
        BigDecimal e_pos = exp(neg_x, scale + 20);
        return BigDecimal(1).divide(e_pos, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    if (x > BigDecimal(100000)) {
        throw std::overflow_error("exp argument too large for decimal expansion");
    }

    int m = 0;
    BigDecimal u = x;
    BigDecimal thresh("0.002");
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
        term = ((term * u_scaled) / one) / k;
        if (term.isZero()) break;
        sum += term;
        ++k;
    }

    for (int i = 0; i < m; ++i) {
        sum = (sum * sum) / one;
    }
    return BigDecimal(sum, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal exp2(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("exp2 scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    if (x.isInteger() && x.isPositive() && x <= 1000000) {
        return BigDecimal(BigInt(1) << x.toBigInt().toInt64());
    }
    int64_t work = scale + 20;
    return exp(x * ln2_cached(work), scale);
}

BigDecimal expm1(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("expm1 scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.abs() < BigDecimal("0.05")) {
        int64_t mag = log10(x.unscaledValue().abs()) + 1;
        int64_t lead_zeros = std::max<int64_t>(0, x.scale() - mag);
        int64_t work = std::max<int64_t>(scale + 24, scale + lead_zeros + 20);
        BigInt one = pow10_big(work);
        BigInt u = x.setScale(work, RoundingMode::HALF_EVEN).unscaledValue();
        BigInt term = u;
        BigInt sum = term;
        int64_t k = 2;
        while (!term.isZero()) {
            term = (term * u) / (one * k);
            if (term.isZero()) break;
            sum += term;
            ++k;
        }
        return BigDecimal(sum, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    return (exp(x, scale + 12) - BigDecimal(1))
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
}

BigDecimal ln(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("ln scale must be non-negative");
    if (x <= 0) throw std::domain_error("ln of non-positive BigDecimal");
    if (x == 1) return BigDecimal(0);

    int64_t digits = log10(x.unscaledValue()) + 1;
    int64_t p = digits - 1 - x.scale();
    BigDecimal y = x.movePointLeft(p);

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

    int64_t work = scale + 28;
    BigInt one = pow10_big(work);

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

BigDecimal log1p(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("log1p scale must be non-negative");
    if (x <= -1) throw std::domain_error("log1p domain error: x <= -1");
    if (x.isZero()) return BigDecimal(0);
    if (x.abs() < BigDecimal("0.05")) {
        int64_t mag = log10(x.unscaledValue().abs()) + 1;
        int64_t lead_zeros = std::max<int64_t>(0, x.scale() - mag);
        int64_t work = std::max<int64_t>(scale + 24, scale + lead_zeros + 20);
        BigInt one = pow10_big(work);
        BigDecimal z_dec = x.divide(BigDecimal(2) + x, work, RoundingMode::HALF_EVEN);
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
        return BigDecimal(sum, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    return ln(BigDecimal(1) + x, scale);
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

BigDecimal logwithbase(const BigDecimal& val, const BigDecimal& base, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("logwithbase scale must be non-negative");
    if (base <= 0 || base == 1) {
        throw std::domain_error("Invalid logarithm base");
    }
    int64_t work = scale + 20;
    return ln(val, work).divide(ln(base, work), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal sinh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("sinh scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.abs() < BigDecimal("0.05")) {
        int64_t work = scale + 24;
        BigInt one = pow10_big(work);
        BigInt u = x.setScale(work, RoundingMode::HALF_EVEN).unscaledValue();
        BigInt u2 = (u * u) / one;
        BigInt term = u;
        BigInt sum = term;
        int64_t k = 1;
        while (!term.isZero()) {
            term = ((term * u2) / one) / ((2 * k) * (2 * k + 1));
            if (term.isZero()) break;
            sum += term;
            ++k;
        }
        return BigDecimal(sum, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    int64_t work = scale + 16;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return (ep - em).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal cosh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cosh scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    int64_t work = scale + 16;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return (ep + em).divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal tanh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("tanh scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.abs() > BigDecimal(scale + 10) * BigDecimal("1.2")) {
        return x.isPositive() ? BigDecimal(1) : BigDecimal(-1);
    }
    int64_t work = scale + 20;
    return sinh(x, work).divide(cosh(x, work), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal coth(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("coth scale must be non-negative");
    if (x.isZero()) throw std::domain_error("coth(0) is undefined");
    if (x.abs() > BigDecimal(scale + 10) * BigDecimal("1.2")) {
        return x.isPositive() ? BigDecimal(1) : BigDecimal(-1);
    }
    int64_t work = scale + 20;
    return cosh(x, work).divide(sinh(x, work), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal asinh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("asinh scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) return -asinh(-x, scale);
    int64_t work = scale + 20;
    if (x < BigDecimal("0.05")) {
        BigDecimal x2 = x * x;
        // x + sqrt(1 + x^2) - 1 = x + x^2 / (1 + sqrt(1 + x^2))
        BigDecimal root = sqrt(BigDecimal(1) + x2, work + 8);
        BigDecimal delta = x + x2.divide(BigDecimal(1) + root, work + 8, RoundingMode::HALF_EVEN);
        return log1p(delta, scale);
    }
    return ln(x + sqrt(x * x + BigDecimal(1), work), scale);
}

BigDecimal acosh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("acosh scale must be non-negative");
    if (x < 1) throw std::domain_error("acosh domain error: x < 1");
    if (x == 1) return BigDecimal(0);
    int64_t work = scale + 20;
    return ln(x + sqrt(x * x - BigDecimal(1), work), scale);
}

BigDecimal atanh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("atanh scale must be non-negative");
    if (x.abs() >= 1) throw std::domain_error("atanh domain error: |x| >= 1");
    if (x.isZero()) return BigDecimal(0);
    int64_t work = scale + 20;
    return (log1p(x, work) - log1p(-x, work))
        .divide(BigDecimal(2), scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
}

BigDecimal cbrt(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cbrt scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) return -cbrt(-x, scale);

    int64_t work = scale + 6;
    int64_t shift = 3 * work - x.scale();
    BigInt scaled = (shift >= 0) ? (x.unscaledValue() * pow10_big(shift))
                                 : (x.unscaledValue() / pow10_big(-shift));
    BigInt root = cbrt(scaled);
    return BigDecimal(std::move(root), work)
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
}

BigDecimal nthRoot(const BigDecimal& x, int64_t n, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("nthRoot scale must be non-negative");
    if (n == 0) throw std::domain_error("0th root is undefined");
    if (n < 0) {
        return BigDecimal(1).divide(nthRoot(x, -n, scale + 12), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    if (n == 1) return x.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    if (n == 2) return sqrt(x, scale);
    if (n == 3) return cbrt(x, scale);
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) {
        if ((n & 1) == 0) throw std::domain_error("Even root of negative BigDecimal");
        return -nthRoot(-x, n, scale);
    }
    int64_t work = scale + 24;
    BigDecimal inv_n = BigDecimal(1).divide(BigDecimal(n), work, RoundingMode::HALF_EVEN);
    return exp(inv_n * ln(x, work), scale);
}

BigDecimal hypot(const BigDecimal& x, const BigDecimal& y, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("hypot scale must be non-negative");
    if (x.isZero()) return y.abs().setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    if (y.isZero()) return x.abs().setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    return sqrt(x * x + y * y, scale);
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

BigDecimal remainder(const BigDecimal& x, const BigDecimal& y) {
    if (y.isZero()) throw std::domain_error("remainder division by zero");
    BigDecimal q = x.divide(y, 0, RoundingMode::HALF_EVEN);
    return x - q * y;
}

BigDecimal modf(const BigDecimal& x, BigDecimal* intpart) {
    BigDecimal ip = x.trunc();
    if (intpart) *intpart = ip;
    return x - ip;
}

} // namespace bignum
