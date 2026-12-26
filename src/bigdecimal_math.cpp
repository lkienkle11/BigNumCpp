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

// Binary fixed-point helpers: scaling by 2^B turns every Taylor loop division into a zero-cost word shift (>> B)
int64_t binary_bits_for_scale(int64_t dec_scale) noexcept {
    int64_t raw = ((dec_scale + 6) * 332193LL) / 100000LL + 64;
    return (raw + 63) & ~63LL;
}

BigInt rshift_trunc(const BigInt& v, int64_t shift) {
    if (shift == 0) return v;
    if (shift < 0) return v << (-shift);
    if (v.isNegative()) return -((-v) >> shift);
    return v >> shift;
}

BigInt decimal_to_bin(const BigDecimal& x, int64_t bin_bits) {
    if (x.isZero()) return BigInt(0);
    int64_t s = x.scale();
    if (s == 0) return x.unscaledValue() << bin_bits;
    if (s < 0) return (x.unscaledValue() * pow10_big(-s)) << bin_bits;
    return (x.unscaledValue() << bin_bits) / pow10_big(s);
}

BigInt arctan_inv_bin(int64_t q, const BigInt& bin_one) {
    uint64_t q2 = static_cast<uint64_t>(q) * static_cast<uint64_t>(q);
    BigInt term = bin_one / static_cast<uint64_t>(q);
    BigInt sum = term;
    uint64_t k = 1;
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

BigInt two_atanh_inv_bin(int64_t q, const BigInt& bin_one) {
    uint64_t q2 = static_cast<uint64_t>(q) * static_cast<uint64_t>(q);
    BigInt term = (bin_one * 2) / static_cast<uint64_t>(q);
    BigInt sum = term;
    uint64_t k = 1;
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

void cached_pi_family(int64_t scale, BigDecimal& out_pi, BigDecimal& out_half_pi, BigDecimal& out_two_pi) {
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal c_pi, c_half, c_two;
    if (scale > cached_scale) {
        int64_t work = scale + 16;
        int64_t bin_bits = binary_bits_for_scale(work + 4);
        BigInt bin_one = BigInt(1) << bin_bits;
        BigInt p_bin = arctan_inv_bin(5, bin_one) * 16 - arctan_inv_bin(239, bin_one) * 4;
        BigInt p_dec = rshift_trunc(p_bin * pow10_big(work), bin_bits);
        c_pi = BigDecimal(p_dec, work);
        c_half = (c_pi * BigDecimal("0.5")).setScale(work, RoundingMode::HALF_EVEN);
        c_two = c_pi * 2;
        cached_scale = work;
    }
    out_pi = c_pi.setScale(scale, RoundingMode::HALF_EVEN);
    out_half_pi = c_half.setScale(scale, RoundingMode::HALF_EVEN);
    out_two_pi = c_two.setScale(scale, RoundingMode::HALF_EVEN);
}

BigDecimal ln2_cached(int64_t scale) {
    thread_local int64_t cached_scale = -1;
    thread_local BigDecimal cached_ln2;
    if (scale <= cached_scale) {
        return cached_ln2.setScale(scale, RoundingMode::HALF_EVEN);
    }
    int64_t work = scale + 16;
    int64_t bin_bits = binary_bits_for_scale(work + 4);
    BigInt bin_one = BigInt(1) << bin_bits;
    BigInt val_bin = two_atanh_inv_bin(5, bin_one) + two_atanh_inv_bin(7, bin_one);
    BigInt val_dec = rshift_trunc(val_bin * pow10_big(work), bin_bits);
    cached_ln2 = BigDecimal(val_dec, work);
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
    int64_t bin_bits = binary_bits_for_scale(work + 4);
    BigInt bin_one = BigInt(1) << bin_bits;
    BigInt ln2_bin = two_atanh_inv_bin(5, bin_one) + two_atanh_inv_bin(7, bin_one);
    BigInt val_bin = ln2_bin * 3 + two_atanh_inv_bin(9, bin_one);
    BigInt val_dec = rshift_trunc(val_bin * pow10_big(work), bin_bits);
    cached_ln10 = BigDecimal(val_dec, work);
    cached_scale = work;
    return cached_ln10.setScale(scale, RoundingMode::HALF_EVEN);
}

void sincos_reduced(const BigDecimal& r2, int64_t work_scale,
                    BigDecimal& out_sin, BigDecimal& out_cos) {
    // Binary fixed-point + 3 angle halvings (|u| < 0.1 => ~8 Taylor terms, 0 big divisions in loops)
    int64_t calc_scale = work_scale + 10;
    int64_t bin_bits = binary_bits_for_scale(calc_scale);
    BigInt bin_one = BigInt(1) << bin_bits;
    BigInt u = rshift_trunc(decimal_to_bin(r2, bin_bits), 3);
    BigInt u2 = rshift_trunc(u * u, bin_bits);

    BigInt s_term = u;
    BigInt s_sum = s_term;
    uint64_t k = 1;
    while (!s_term.isZero()) {
        s_term = -rshift_trunc(s_term * u2, bin_bits) / ((2 * k) * (2 * k + 1));
        if (s_term.isZero()) break;
        s_sum += s_term;
        ++k;
    }

    BigInt c_term = bin_one;
    BigInt c_sum = c_term;
    k = 1;
    while (!c_term.isZero()) {
        c_term = -rshift_trunc(c_term * u2, bin_bits) / ((2 * k - 1) * (2 * k));
        if (c_term.isZero()) break;
        c_sum += c_term;
        ++k;
    }

    for (int step = 0; step < 3; ++step) {
        BigInt s_next = rshift_trunc((s_sum * c_sum) * 2, bin_bits);
        BigInt c_next = rshift_trunc(c_sum * c_sum - s_sum * s_sum, bin_bits);
        s_sum = std::move(s_next);
        c_sum = std::move(c_next);
    }

    BigInt p10 = pow10_big(work_scale);
    out_sin = BigDecimal(rshift_trunc(s_sum * p10, bin_bits), work_scale);
    out_cos = BigDecimal(rshift_trunc(c_sum * p10, bin_bits), work_scale);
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

    BigDecimal p_unused, half_pi, two_pi;
    BigDecimal r = x;
    if (x.abs() > BigDecimal("0.8")) {
        int64_t red_scale = work_scale + int_digits + 16;
        cached_pi_family(red_scale, p_unused, half_pi, two_pi);
        BigDecimal k = x.divide(two_pi, 0, RoundingMode::HALF_EVEN);
        r = x - k * two_pi;
    }
    if (work_scale + 16 > half_pi.scale()) {
        cached_pi_family(work_scale + 16, p_unused, half_pi, two_pi);
    }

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

    int64_t bin_bits = binary_bits_for_scale(work_scale + 4);
    BigInt u_s = decimal_to_bin(u, bin_bits);
    BigInt u2 = rshift_trunc(u_s * u_s, bin_bits);
    BigInt term = u_s;
    BigInt sum = term;
    uint64_t k = 1;
    bool sub = true;
    while (!term.isZero()) {
        term = rshift_trunc(term * u2, bin_bits);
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
    return BigDecimal(rshift_trunc(sum * pow10_big(work_scale), bin_bits), work_scale);
}

// Compute ln(x) decomposed as: ln(y) + k * ln(2) + p * ln(10), useful for fast log10 / log2 too
BigDecimal ln_decomposed(const BigDecimal& x, int64_t work, int64_t& out_k, int64_t& out_p) {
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

    if (y == 1) {
        out_k = k;
        out_p = p;
        return BigDecimal(0);
    }

    int64_t bin_bits = binary_bits_for_scale(work + 12);
    BigInt bin_one = BigInt(1) << bin_bits;
    BigInt y_bin = decimal_to_bin(y, bin_bits);

    int factor = 2;
    if (work > 80) {
        // At very high precision (> 80 digits), one sqrt reduction cuts Taylor iterations in half
        y_bin = sqrt(y_bin << bin_bits);
        factor = 4;
    }

    BigInt z = ((y_bin - bin_one) << bin_bits) / (y_bin + bin_one);
    BigInt z2 = rshift_trunc(z * z, bin_bits);

    BigInt term = z * factor;
    BigInt sum = term;
    uint64_t j = 1;
    while (!term.isZero()) {
        term = rshift_trunc(term * z2, bin_bits);
        if (term.isZero()) break;
        BigInt addend = term / (2 * j + 1);
        if (addend.isZero()) break;
        sum += addend;
        ++j;
    }

    out_k = k;
    out_p = p;
    return BigDecimal(rshift_trunc(sum * pow10_big(work), bin_bits), work);
}

} // namespace

BigDecimal pi(int64_t scale) {
    if (scale < 0) throw std::invalid_argument("pi scale must be non-negative");
    BigDecimal p, hp, tp;
    cached_pi_family(scale, p, hp, tp);
    return p;
}

BigDecimal tau(int64_t scale) {
    if (scale < 0) throw std::invalid_argument("tau scale must be non-negative");
    BigDecimal p, hp, tp;
    cached_pi_family(scale, p, hp, tp);
    return tp.stripTrailingZeros();
}

BigDecimal e_const(int64_t scale) {
    return exp(BigDecimal(1), scale);
}

BigDecimal phi(int64_t scale) {
    if (scale < 0) throw std::invalid_argument("phi scale must be non-negative");
    return ((BigDecimal(1) + sqrt(BigDecimal(5), scale + 6)) * BigDecimal("0.5"))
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
    sincos_impl(x, scale + 16, s, c);
    if (c.setScale(scale + 12, RoundingMode::HALF_EVEN).isZero()) {
        throw std::domain_error("tan undefined near odd multiple of pi/2");
    }
    return s.divide(c, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal cot(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cot scale must be non-negative");
    if (x.isZero()) throw std::domain_error("cot(0) is undefined");
    BigDecimal s, c;
    sincos_impl(x, scale + 16, s, c);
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

    int64_t work = scale + 18;
    if (x > 1) {
        BigDecimal inv = BigDecimal(1).divide(x, work + 8, RoundingMode::HALF_EVEN);
        BigDecimal p, half_pi, tp;
        cached_pi_family(work, p, half_pi, tp);
        return (half_pi - atan_unit_interval(inv, work))
            .setScale(scale, RoundingMode::HALF_EVEN)
            .stripTrailingZeros();
    }
    return atan_unit_interval(x, work).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal acot(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("acot scale must be non-negative");
    int64_t work = scale + 16;
    BigDecimal p, half_pi, tp;
    cached_pi_family(work, p, half_pi, tp);
    return (half_pi - atan(x, work)).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal atan2(const BigDecimal& y, const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("atan2 scale must be non-negative");
    if (x.isZero() && y.isZero()) {
        throw std::domain_error("atan2(0, 0) is undefined");
    }
    int64_t work = scale + 18;
    BigDecimal p, half_pi, tp;
    cached_pi_family(work, p, half_pi, tp);
    if (x.isZero()) {
        BigDecimal h = half_pi.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
        return y.isPositive() ? h : -h;
    }
    if (y.isZero()) {
        return x.isPositive() ? BigDecimal(0) : p.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    BigDecimal ratio = y.divide(x, work, RoundingMode::HALF_EVEN);
    BigDecimal a = atan(ratio, work);
    if (x.isPositive()) {
        return a.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    BigDecimal res = y.isNegative() ? (a - p) : (a + p);
    return res.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal asin(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("asin scale must be non-negative");
    if (x.abs() > 1) throw std::domain_error("asin domain error: |x| > 1");
    if (x.isZero()) return BigDecimal(0);
    int64_t work = scale + 18;
    BigDecimal p, half_pi, tp;
    if (x == 1) {
        cached_pi_family(scale + 8, p, half_pi, tp);
        return half_pi.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    if (x == -1) {
        cached_pi_family(scale + 8, p, half_pi, tp);
        return (-half_pi).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    BigDecimal root = sqrt(BigDecimal(1) - x * x, work + 8);
    return atan2(x, root, scale);
}

BigDecimal acos(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("acos scale must be non-negative");
    if (x.abs() > 1) throw std::domain_error("acos domain error: |x| > 1");
    int64_t work = scale + 18;
    if (x == 1) return BigDecimal(0);
    if (x == -1) return pi(scale).stripTrailingZeros();
    if (x.isZero()) {
        BigDecimal p, half_pi, tp;
        cached_pi_family(scale + 8, p, half_pi, tp);
        return half_pi.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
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
        BigDecimal e_pos = exp(neg_x, scale + 16);
        return BigDecimal(1).divide(e_pos, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    if (x > BigDecimal(100000)) {
        throw std::overflow_error("exp argument too large for decimal expansion");
    }

    // Halve by 2^m in pure binary so u < 2^-9 (< 0.002) with zero intermediate decimal multiplications
    BigInt x_int = x.toBigInt();
    int64_t m = x_int.isZero() ? 9 : static_cast<int64_t>(x_int.bitLength() + 9);
    int64_t work = scale + 20;
    int64_t bin_bits = ((binary_bits_for_scale(work) + m + 63) & ~63LL);
    BigInt bin_one = BigInt(1) << bin_bits;
    BigInt u = decimal_to_bin(x, bin_bits) >> m;

    BigInt term = bin_one;
    BigInt sum = bin_one;
    uint64_t k = 1;
    while (!term.isZero()) {
        term = ((term * u) >> bin_bits) / k;
        if (term.isZero()) break;
        sum += term;
        ++k;
    }

    for (int64_t i = 0; i < m; ++i) {
        sum = (sum * sum) >> bin_bits;
    }
    return BigDecimal((sum * pow10_big(work)) >> bin_bits, work)
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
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
        int64_t work = std::max<int64_t>(scale + 22, scale + lead_zeros + 18);
        int64_t bin_bits = binary_bits_for_scale(work);
        BigInt u = decimal_to_bin(x, bin_bits);
        BigInt term = u;
        BigInt sum = term;
        uint64_t k = 2;
        while (!term.isZero()) {
            term = rshift_trunc(term * u, bin_bits) / k;
            if (term.isZero()) break;
            sum += term;
            ++k;
        }
        return BigDecimal(rshift_trunc(sum * pow10_big(work), bin_bits), work)
            .setScale(scale, RoundingMode::HALF_EVEN)
            .stripTrailingZeros();
    }
    return (exp(x, scale + 12) - BigDecimal(1))
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
}

BigDecimal ln(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("ln scale must be non-negative");
    if (x <= 0) throw std::domain_error("ln of non-positive BigDecimal");
    if (x == 1) return BigDecimal(0);

    int64_t work = scale + 22;
    int64_t k = 0, p = 0;
    BigDecimal res = ln_decomposed(x, work, k, p);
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
        int64_t work = std::max<int64_t>(scale + 22, scale + lead_zeros + 18);
        int64_t bin_bits = binary_bits_for_scale(work);
        BigInt x_bin = decimal_to_bin(x, bin_bits);
        BigInt bin_two = BigInt(2) << bin_bits;
        BigInt z = (x_bin << bin_bits) / (bin_two + x_bin);
        BigInt z2 = rshift_trunc(z * z, bin_bits);
        BigInt term = z * 2;
        BigInt sum = term;
        uint64_t j = 1;
        while (!term.isZero()) {
            term = rshift_trunc(term * z2, bin_bits);
            if (term.isZero()) break;
            BigInt addend = term / (2 * j + 1);
            if (addend.isZero()) break;
            sum += addend;
            ++j;
        }
        return BigDecimal(rshift_trunc(sum * pow10_big(work), bin_bits), work)
            .setScale(scale, RoundingMode::HALF_EVEN)
            .stripTrailingZeros();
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
    if (x <= 0) throw std::domain_error("log10 of non-positive BigDecimal");
    if (x == 1) return BigDecimal(0);
    int64_t work = scale + 20;
    int64_t k = 0, p = 0;
    BigDecimal ln_y = ln_decomposed(x, work, k, p);
    if (k != 0) ln_y += BigDecimal(k) * ln2_cached(work);
    BigDecimal res = ln_y.divide(ln10_cached(work), work, RoundingMode::HALF_EVEN);
    if (p != 0) res += BigDecimal(p);
    return res.setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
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
        int64_t work = scale + 20;
        int64_t bin_bits = binary_bits_for_scale(work);
        BigInt u = decimal_to_bin(x, bin_bits);
        BigInt u2 = rshift_trunc(u * u, bin_bits);
        BigInt term = u;
        BigInt sum = term;
        uint64_t k = 1;
        while (!term.isZero()) {
            term = rshift_trunc(term * u2, bin_bits) / ((2 * k) * (2 * k + 1));
            if (term.isZero()) break;
            sum += term;
            ++k;
        }
        return BigDecimal(rshift_trunc(sum * pow10_big(work), bin_bits), work)
            .setScale(scale, RoundingMode::HALF_EVEN)
            .stripTrailingZeros();
    }
    int64_t work = scale + 16;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return ((ep - em) * BigDecimal("0.5")).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal cosh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cosh scale must be non-negative");
    if (x.isZero()) return BigDecimal(1);
    int64_t work = scale + 16;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return ((ep + em) * BigDecimal("0.5")).setScale(scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal tanh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("tanh scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.abs() > BigDecimal(scale + 10) * BigDecimal("1.2")) {
        return x.isPositive() ? BigDecimal(1) : BigDecimal(-1);
    }
    if (x.abs() < BigDecimal("0.05")) {
        int64_t work = scale + 18;
        return sinh(x, work).divide(cosh(x, work), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    // Single exp evaluation: tanh(x) = (e^x - e^-x) / (e^x + e^-x)
    int64_t work = scale + 18;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return (ep - em).divide(ep + em, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal coth(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("coth scale must be non-negative");
    if (x.isZero()) throw std::domain_error("coth(0) is undefined");
    if (x.abs() > BigDecimal(scale + 10) * BigDecimal("1.2")) {
        return x.isPositive() ? BigDecimal(1) : BigDecimal(-1);
    }
    if (x.abs() < BigDecimal("0.05")) {
        int64_t work = scale + 18;
        return cosh(x, work).divide(sinh(x, work), scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
    }
    int64_t work = scale + 18;
    BigDecimal ep = exp(x, work);
    BigDecimal em = BigDecimal(1).divide(ep, work, RoundingMode::HALF_EVEN);
    return (ep + em).divide(ep - em, scale, RoundingMode::HALF_EVEN).stripTrailingZeros();
}

BigDecimal asinh(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("asinh scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) return -asinh(-x, scale);
    int64_t work = scale + 20;
    if (x < BigDecimal("0.05")) {
        BigDecimal x2 = x * x;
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
    return ((log1p(x, work) - log1p(-x, work)) * BigDecimal("0.5"))
        .setScale(scale, RoundingMode::HALF_EVEN)
        .stripTrailingZeros();
}

BigDecimal cbrt(const BigDecimal& x, int64_t scale) {
    if (scale < 0) throw std::invalid_argument("cbrt scale must be non-negative");
    if (x.isZero()) return BigDecimal(0);
    if (x.isNegative()) return -cbrt(-x, scale);

    int64_t work = scale + 6;
    BigInt scaled = x.setScale(3 * work, RoundingMode::DOWN).unscaledValue();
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
