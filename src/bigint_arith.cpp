#include "bignum/bigint.hpp"

#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace bignum {

void BigInt::add_magnitude(const uint64_t* a, size_t alen,
                           const uint64_t* b, size_t blen,
                           uint64_t* out, size_t& out_len) noexcept {
    if (alen < blen) {
        std::swap(a, b);
        std::swap(alen, blen);
    }
    uint64_t carry = 0;
    size_t i = 0;
    for (; i < blen; ++i) {
        uint128_t sum = static_cast<uint128_t>(a[i]) + b[i] + carry;
        out[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    for (; i < alen; ++i) {
        uint128_t sum = static_cast<uint128_t>(a[i]) + carry;
        out[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    if (carry != 0) {
        out[i++] = carry;
    }
    out_len = i;
}

// Requires a >= b
void BigInt::sub_magnitude(const uint64_t* a, size_t alen,
                           const uint64_t* b, size_t blen,
                           uint64_t* out, size_t& out_len) noexcept {
    uint64_t borrow = 0;
    size_t i = 0;
    for (; i < blen; ++i) {
        uint64_t ai = a[i];
        uint64_t bi = b[i];
        uint64_t diff = ai - bi;
        uint64_t b1 = (ai < bi) ? 1ULL : 0ULL;
        uint64_t diff2 = diff - borrow;
        uint64_t b2 = (diff < borrow) ? 1ULL : 0ULL;
        out[i] = diff2;
        borrow = b1 | b2;
    }
    for (; i < alen; ++i) {
        uint64_t ai = a[i];
        uint64_t diff = ai - borrow;
        borrow = (ai < borrow) ? 1ULL : 0ULL;
        out[i] = diff;
    }
    while (alen > 0 && out[alen - 1] == 0) {
        --alen;
    }
    out_len = alen;
}

BigInt BigInt::add_slow(const BigInt& lhs, const BigInt& rhs) {
    if (lhs.signed_len_ == 0) return rhs;
    if (rhs.signed_len_ == 0) return lhs;

    size_t alen = lhs.abs_len();
    size_t blen = rhs.abs_len();
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();

    int ls = lhs.sign();
    int rs = rhs.sign();
    size_t max_len = std::max(alen, blen) + 1;

    if (max_len <= 8) {
        uint64_t buf[8];
        size_t out_len = 0;
        int out_sign = 1;
        if (ls == rs) {
            add_magnitude(a, alen, b, blen, buf, out_len);
            out_sign = ls;
        } else {
            int c = cmp_magnitude(a, alen, b, blen);
            if (c == 0) return BigInt();
            if (c > 0) {
                sub_magnitude(a, alen, b, blen, buf, out_len);
                out_sign = ls;
            } else {
                sub_magnitude(b, blen, a, alen, buf, out_len);
                out_sign = rs;
            }
        }
        BigInt res;
        res.assign_limbs(out_sign, buf, out_len);
        return res;
    }

    uint64_t* ptr = new uint64_t[max_len];
    size_t out_len = 0;
    int out_sign = 1;
    if (ls == rs) {
        add_magnitude(a, alen, b, blen, ptr, out_len);
        out_sign = ls;
    } else {
        int c = cmp_magnitude(a, alen, b, blen);
        if (c == 0) {
            delete[] ptr;
            return BigInt();
        }
        if (c > 0) {
            sub_magnitude(a, alen, b, blen, ptr, out_len);
            out_sign = ls;
        } else {
            sub_magnitude(b, blen, a, alen, ptr, out_len);
            out_sign = rs;
        }
    }
    BigInt res;
    res.assign_owned_heap(out_sign, ptr, max_len, out_len);
    return res;
}

BigInt BigInt::sub_slow(const BigInt& lhs, const BigInt& rhs) {
    if (rhs.signed_len_ == 0) return lhs;
    if (lhs.signed_len_ == 0) return -rhs;

    size_t alen = lhs.abs_len();
    size_t blen = rhs.abs_len();
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();

    int ls = lhs.sign();
    int rs = -rhs.sign();
    size_t max_len = std::max(alen, blen) + 1;

    if (max_len <= 8) {
        uint64_t buf[8];
        size_t out_len = 0;
        int out_sign = 1;
        if (ls == rs) {
            add_magnitude(a, alen, b, blen, buf, out_len);
            out_sign = ls;
        } else {
            int c = cmp_magnitude(a, alen, b, blen);
            if (c == 0) return BigInt();
            if (c > 0) {
                sub_magnitude(a, alen, b, blen, buf, out_len);
                out_sign = ls;
            } else {
                sub_magnitude(b, blen, a, alen, buf, out_len);
                out_sign = rs;
            }
        }
        BigInt res;
        res.assign_limbs(out_sign, buf, out_len);
        return res;
    }

    uint64_t* ptr = new uint64_t[max_len];
    size_t out_len = 0;
    int out_sign = 1;
    if (ls == rs) {
        add_magnitude(a, alen, b, blen, ptr, out_len);
        out_sign = ls;
    } else {
        int c = cmp_magnitude(a, alen, b, blen);
        if (c == 0) {
            delete[] ptr;
            return BigInt();
        }
        if (c > 0) {
            sub_magnitude(a, alen, b, blen, ptr, out_len);
            out_sign = ls;
        } else {
            sub_magnitude(b, blen, a, alen, ptr, out_len);
            out_sign = rs;
        }
    }
    BigInt res;
    res.assign_owned_heap(out_sign, ptr, max_len, out_len);
    return res;
}

namespace {

const size_t kKaratsubaThreshold = 32;

void mul_schoolbook(const uint64_t* a, size_t alen,
                    const uint64_t* b, size_t blen,
                    uint64_t* out) noexcept {
    std::memset(out, 0, (alen + blen) * sizeof(uint64_t));
    for (size_t i = 0; i < alen; ++i) {
        uint64_t ai = a[i];
        uint128_t carry = 0;
        for (size_t j = 0; j < blen; ++j) {
            uint128_t cur = static_cast<uint128_t>(ai) * b[j] + out[i + j] + carry;
            out[i + j] = static_cast<uint64_t>(cur);
            carry = cur >> 64;
        }
        out[i + blen] += static_cast<uint64_t>(carry);
    }
}

void add_inplace_at(uint64_t* dst, size_t dst_len, size_t offset,
                    const uint64_t* src, size_t src_len) noexcept {
    while (src_len > 0 && src[src_len - 1] == 0) {
        --src_len;
    }
    if (src_len == 0 || offset >= dst_len) {
        return;
    }
    size_t limit = std::min(src_len, dst_len - offset);
    uint128_t carry = 0;
    size_t i = 0;
    for (; i < limit; ++i) {
        carry += static_cast<uint128_t>(dst[offset + i]) + src[i];
        dst[offset + i] = static_cast<uint64_t>(carry);
        carry >>= 64;
    }
    for (size_t idx = offset + i; carry != 0 && idx < dst_len; ++idx) {
        carry += dst[idx];
        dst[idx] = static_cast<uint64_t>(carry);
        carry >>= 64;
    }
}

void sub_inplace(uint64_t* dst, size_t dst_len,
                 const uint64_t* src, size_t src_len) noexcept {
    while (src_len > 0 && src[src_len - 1] == 0) {
        --src_len;
    }
    if (src_len == 0 || dst_len == 0) {
        return;
    }
    size_t limit = std::min(src_len, dst_len);
    uint64_t borrow = 0;
    size_t i = 0;
    for (; i < limit; ++i) {
        uint64_t di = dst[i];
        uint64_t si = src[i];
        uint64_t d1 = di - si;
        uint64_t b1 = (di < si) ? 1ULL : 0ULL;
        uint64_t d2 = d1 - borrow;
        uint64_t b2 = (d1 < borrow) ? 1ULL : 0ULL;
        dst[i] = d2;
        borrow = b1 | b2;
    }
    for (; borrow != 0 && i < dst_len; ++i) {
        uint64_t di = dst[i];
        dst[i] = di - borrow;
        borrow = (di < borrow) ? 1ULL : 0ULL;
    }
}

size_t add_arrays(const uint64_t* a, size_t alen,
                  const uint64_t* b, size_t blen,
                  uint64_t* out) noexcept {
    if (alen < blen) {
        std::swap(a, b);
        std::swap(alen, blen);
    }
    uint128_t carry = 0;
    size_t i = 0;
    for (; i < blen; ++i) {
        carry += static_cast<uint128_t>(a[i]) + b[i];
        out[i] = static_cast<uint64_t>(carry);
        carry >>= 64;
    }
    for (; i < alen; ++i) {
        carry += a[i];
        out[i] = static_cast<uint64_t>(carry);
        carry >>= 64;
    }
    if (carry != 0) {
        out[i++] = static_cast<uint64_t>(carry);
    }
    return i;
}

// Single-arena Karatsuba: zero dynamic allocations inside recursion!
void mul_karatsuba_arena(const uint64_t* a, size_t alen,
                         const uint64_t* b, size_t blen,
                         uint64_t* out, uint64_t* scratch) noexcept {
    size_t orig_out_len = alen + blen;
    if (orig_out_len > 0) {
        std::memset(out, 0, orig_out_len * sizeof(uint64_t));
    }
    while (alen > 0 && a[alen - 1] == 0) --alen;
    while (blen > 0 && b[blen - 1] == 0) --blen;
    if (alen == 0 || blen == 0) {
        return;
    }
    if (std::min(alen, blen) <= kKaratsubaThreshold) {
        mul_schoolbook(a, alen, b, blen, out);
        return;
    }
    if (alen < blen) {
        std::swap(a, b);
        std::swap(alen, blen);
    }

    if (alen >= 2 * blen) {
        uint64_t* tmp = scratch;
        uint64_t* next_scratch = scratch + 2 * blen;
        for (size_t offset = 0; offset < alen; offset += blen) {
            size_t chunk = std::min(blen, alen - offset);
            mul_karatsuba_arena(a + offset, chunk, b, blen, tmp, next_scratch);
            add_inplace_at(out, alen + blen, offset, tmp, chunk + blen);
        }
        return;
    }

    size_t half = (alen + 1) / 2;
    size_t a0_len = std::min(alen, half);
    size_t a1_len = alen - a0_len;
    size_t b0_len = std::min(blen, half);
    size_t b1_len = blen - b0_len;

    // Carve z0, z2, sa, sb, z1 from scratch arena
    size_t z0_cap = a0_len + b0_len;
    size_t z2_cap = a1_len + b1_len;
    size_t sum_cap = half + 1;

    uint64_t* z0 = scratch;
    uint64_t* z2 = z0 + z0_cap;
    uint64_t* sa = z2 + z2_cap;
    uint64_t* sb = sa + sum_cap;
    uint64_t* z1 = sb + sum_cap;

    size_t sa_len = add_arrays(a, a0_len, a + half, a1_len, sa);
    size_t sb_len = add_arrays(b, b0_len, b + half, b1_len, sb);
    size_t z1_cap = sa_len + sb_len;
    uint64_t* next_scratch = z1 + z1_cap;

    mul_karatsuba_arena(a, a0_len, b, b0_len, z0, next_scratch);
    if (a1_len > 0 && b1_len > 0) {
        mul_karatsuba_arena(a + half, a1_len, b + half, b1_len, z2, next_scratch);
    } else if (z2_cap > 0) {
        std::memset(z2, 0, z2_cap * sizeof(uint64_t));
    }

    mul_karatsuba_arena(sa, sa_len, sb, sb_len, z1, next_scratch);
    sub_inplace(z1, z1_cap, z0, z0_cap);
    if (z2_cap > 0) {
        sub_inplace(z1, z1_cap, z2, z2_cap);
    }

    add_inplace_at(out, alen + blen, 0, z0, z0_cap);
    add_inplace_at(out, alen + blen, half, z1, z1_cap);
    if (z2_cap > 0) {
        add_inplace_at(out, alen + blen, 2 * half, z2, z2_cap);
    }
}

void knuth_divmod_core(const uint64_t* a, size_t alen,
                       const uint64_t* b, size_t blen,
                       uint64_t* vn, uint64_t* un,
                       uint64_t* q, uint64_t* rem) noexcept {
    size_t n = blen;
    size_t m = alen - n;
    int shift = __builtin_clzll(b[n - 1]);

    if (shift == 0) {
        std::memcpy(vn, b, n * sizeof(uint64_t));
        std::memcpy(un, a, alen * sizeof(uint64_t));
        un[alen] = 0;
    } else {
        int rshift = 64 - shift;
        uint64_t carry = 0;
        for (size_t i = 0; i < n; ++i) {
            vn[i] = (b[i] << shift) | carry;
            carry = b[i] >> rshift;
        }
        carry = 0;
        for (size_t i = 0; i < alen; ++i) {
            un[i] = (a[i] << shift) | carry;
            carry = a[i] >> rshift;
        }
        un[alen] = carry;
    }

    uint64_t v1 = vn[n - 1];
    uint64_t v0 = vn[n - 2];

    for (size_t j = m + 1; j-- > 0;) {
        uint64_t u2 = un[j + n];
        uint64_t u1 = un[j + n - 1];
        uint64_t u0 = un[j + n - 2];

        uint128_t num = (static_cast<uint128_t>(u2) << 64) | u1;
        uint128_t qhat;
        uint128_t rhat;
        if (u2 >= v1) {
            qhat = UINT64_MAX;
            rhat = static_cast<uint128_t>(u1) + v1;
        } else {
            qhat = num / v1;
            rhat = num % v1;
        }

        while (rhat <= UINT64_MAX &&
               (qhat * v0) > ((rhat << 64) | static_cast<uint128_t>(u0))) {
            --qhat;
            rhat += v1;
        }

        uint128_t k = 0;
        for (size_t i = 0; i < n; ++i) {
            uint128_t p = qhat * vn[i] + k;
            uint64_t p_lo = static_cast<uint64_t>(p);
            k = p >> 64;
            uint64_t prev = un[j + i];
            un[j + i] = prev - p_lo;
            if (prev < p_lo) {
                ++k;
            }
        }
        bool neg_rem = (un[j + n] < k);
        un[j + n] -= static_cast<uint64_t>(k);

        if (neg_rem) {
            --qhat;
            uint128_t c_add = 0;
            for (size_t i = 0; i < n; ++i) {
                c_add += static_cast<uint128_t>(un[j + i]) + vn[i];
                un[j + i] = static_cast<uint64_t>(c_add);
                c_add >>= 64;
            }
            un[j + n] += static_cast<uint64_t>(c_add);
        }
        q[j] = static_cast<uint64_t>(qhat);
    }

    if (shift == 0) {
        std::memcpy(rem, un, n * sizeof(uint64_t));
    } else {
        int lshift = 64 - shift;
        uint64_t carry = 0;
        for (size_t i = n; i-- > 0;) {
            rem[i] = (un[i] >> shift) | carry;
            carry = un[i] << lshift;
        }
    }
}

} // namespace

BigInt BigInt::mul_slow(const BigInt& lhs, const BigInt& rhs) {
    if (lhs.signed_len_ == 0 || rhs.signed_len_ == 0) {
        return BigInt();
    }
    size_t alen = lhs.abs_len();
    size_t blen = rhs.abs_len();
    size_t out_len = alen + blen;
    int out_sign = (lhs.sign() == rhs.sign()) ? 1 : -1;

    if (out_len <= 8) {
        uint64_t buf[8];
        mul_schoolbook(lhs.limbs(), alen, rhs.limbs(), blen, buf);
        BigInt res;
        res.assign_limbs(out_sign, buf, out_len);
        return res;
    }

    uint64_t* ptr = new uint64_t[out_len];
    if (std::min(alen, blen) <= kKaratsubaThreshold) {
        mul_schoolbook(lhs.limbs(), alen, rhs.limbs(), blen, ptr);
    } else {
        size_t max_ab = std::max(alen, blen);
        size_t scratch_size = max_ab * 10 + 512;
        uint64_t* scratch = new uint64_t[scratch_size];
        mul_karatsuba_arena(lhs.limbs(), alen, rhs.limbs(), blen, ptr, scratch);
        delete[] scratch;
    }
    BigInt res;
    res.assign_owned_heap(out_sign, ptr, out_len, out_len);
    return res;
}

std::pair<BigInt, BigInt> BigInt::divmod_slow(const BigInt& lhs, const BigInt& rhs) {
    if (rhs.signed_len_ == 0) {
        throw std::domain_error("BigInt division by zero");
    }
    if (lhs.signed_len_ == 0) {
        return std::make_pair(BigInt(), BigInt());
    }

    size_t alen = lhs.abs_len();
    size_t blen = rhs.abs_len();
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();

    int c = cmp_magnitude(a, alen, b, blen);
    if (c < 0) {
        return std::make_pair(BigInt(), lhs);
    }

    int q_sign = (lhs.sign() == rhs.sign()) ? 1 : -1;
    int r_sign = lhs.sign();

    if (c == 0) {
        return std::make_pair(BigInt(q_sign), BigInt());
    }

    if (blen == 1) {
        uint64_t d = b[0];
        if (alen <= 8) {
            uint64_t qbuf[8];
            uint128_t rem = 0;
            for (size_t i = alen; i-- > 0;) {
                uint128_t cur = (rem << 64) | a[i];
                qbuf[i] = static_cast<uint64_t>(cur / d);
                rem = cur % d;
            }
            BigInt q_res, r_res;
            q_res.assign_limbs(q_sign, qbuf, alen);
            uint64_t r64 = static_cast<uint64_t>(rem);
            r_res.assign_limbs(r_sign, &r64, r64 ? 1 : 0);
            return std::make_pair(std::move(q_res), std::move(r_res));
        }
        uint64_t* q_ptr = new uint64_t[alen];
        uint128_t rem = 0;
        for (size_t i = alen; i-- > 0;) {
            uint128_t cur = (rem << 64) | a[i];
            q_ptr[i] = static_cast<uint64_t>(cur / d);
            rem = cur % d;
        }
        BigInt q_res, r_res;
        q_res.assign_owned_heap(q_sign, q_ptr, alen, alen);
        uint64_t r64 = static_cast<uint64_t>(rem);
        r_res.assign_limbs(r_sign, &r64, r64 ? 1 : 0);
        return std::make_pair(std::move(q_res), std::move(r_res));
    }

    size_t n = blen;
    size_t m = alen - n;
    size_t q_len = m + 1;

    // Stack fast-path up to 512-bit (8 limbs): zero heap allocations!
    if (alen <= 8) {
        uint64_t vn[8], un[9], q[8], rem[8];
        knuth_divmod_core(a, alen, b, blen, vn, un, q, rem);
        BigInt q_res, r_res;
        q_res.assign_limbs(q_sign, q, q_len);
        r_res.assign_limbs(r_sign, rem, n);
        return std::make_pair(std::move(q_res), std::move(r_res));
    }

    // Single heap scratch for vn + un + q + rem
    const size_t kBZThreshold = 48;
    if (blen >= kBZThreshold && q_len >= kBZThreshold) {
        // Burnikel-Ziegler Divide-and-Conquer division: O(n^1.585)
        auto trim_len = [](const uint64_t* p, size_t l) -> size_t {
            while (l > 0 && p[l - 1] == 0) --l;
            return l;
        };
        auto cmp_raw = [](const uint64_t* x, size_t xl, const uint64_t* y, size_t yl) -> int {
            while (xl > 0 && x[xl - 1] == 0) --xl;
            while (yl > 0 && y[yl - 1] == 0) --yl;
            if (xl != yl) return xl < yl ? -1 : 1;
            for (size_t k = xl; k-- > 0;) {
                if (x[k] != y[k]) return x[k] < y[k] ? -1 : 1;
            }
            return 0;
        };

        // Choose block size n = chunk * s >= blen with chunk <= kBZThreshold and s = 2^k
        size_t s_pow = 1;
        while ((blen + s_pow - 1) / s_pow > kBZThreshold) {
            s_pow <<= 1;
        }
        size_t chunk = (blen + s_pow - 1) / s_pow;
        size_t n_pad = chunk * s_pow; // >= blen, always even when s_pow >= 2

        int clz = __builtin_clzll(b[blen - 1]);
        size_t limb_pad = n_pad - blen; // prepend limb_pad zero limbs so B_norm has length n_pad with bit63(top)==1
        size_t b_bits_shift = limb_pad * 64 + static_cast<size_t>(clz);
        (void)b_bits_shift;

        std::vector<uint64_t> B_norm(n_pad, 0);
        if (clz == 0) {
            std::memcpy(B_norm.data() + limb_pad, b, blen * sizeof(uint64_t));
        } else {
            int rshift = 64 - clz;
            uint64_t carry = 0;
            for (size_t i = 0; i < blen; ++i) {
                B_norm[limb_pad + i] = (b[i] << clz) | carry;
                carry = b[i] >> rshift;
            }
        }

        size_t a_norm_len = alen + limb_pad + (clz > 0 ? 1 : 0);
        std::vector<uint64_t> A_norm(a_norm_len, 0);
        if (clz == 0) {
            std::memcpy(A_norm.data() + limb_pad, a, alen * sizeof(uint64_t));
        } else {
            int rshift = 64 - clz;
            uint64_t carry = 0;
            for (size_t i = 0; i < alen; ++i) {
                A_norm[limb_pad + i] = (a[i] << clz) | carry;
                carry = a[i] >> rshift;
            }
            A_norm[limb_pad + alen] = carry;
        }
        size_t a_trim = trim_len(A_norm.data(), a_norm_len);

        // Scratch for Karatsuba and iterative workspaces
        std::vector<uint64_t> kscratch(n_pad * 10 + 512, 0);

        struct BZHelper {
            static size_t trim(const uint64_t* p, size_t l) noexcept {
                while (l > 0 && p[l - 1] == 0) --l;
                return l;
            }
            static int cmp(const uint64_t* x, size_t xl, const uint64_t* y, size_t yl) noexcept {
                xl = trim(x, xl);
                yl = trim(y, yl);
                if (xl != yl) return xl < yl ? -1 : 1;
                for (size_t k = xl; k-- > 0;) {
                    if (x[k] != y[k]) return x[k] < y[k] ? -1 : 1;
                }
                return 0;
            }
            static void div_2n_1n(const uint64_t* A, size_t al,
                                  const uint64_t* B, size_t nl,
                                  uint64_t* Q, uint64_t* R,
                                  uint64_t* ks) {
                std::memset(Q, 0, nl * sizeof(uint64_t));
                std::memset(R, 0, nl * sizeof(uint64_t));
                al = trim(A, al);
                if (cmp(A, al, B, nl) < 0) {
                    if (al > 0) std::memcpy(R, A, al * sizeof(uint64_t));
                    return;
                }
                if (nl <= 48 || (nl & 1U) != 0) {
                    size_t ql = al - nl + 1;
                    std::vector<uint64_t> arena(nl + (al + 1) + ql + nl, 0);
                    uint64_t* vn = arena.data();
                    uint64_t* un = vn + nl;
                    uint64_t* qq = un + (al + 1);
                    uint64_t* rr = qq + ql;
                    knuth_divmod_core(A, al, B, nl, vn, un, qq, rr);
                    std::memcpy(Q, qq, std::min(nl, ql) * sizeof(uint64_t));
                    std::memcpy(R, rr, nl * sizeof(uint64_t));
                    return;
                }
                size_t h = nl / 2;
                std::vector<uint64_t> r1(nl, 0);
                // Top step: [A3, A2, A1] / B -> Q[h..2h), r1[0..2h)
                size_t hi_len = (al > h) ? std::min(3 * h, al - h) : 0;
                div_3n_2n(A + h, hi_len, B, h, Q + h, r1.data(), ks);

                // Bottom step: [r1, A0] / B -> Q[0..h), R[0..2h)
                std::vector<uint64_t> z(3 * h, 0);
                size_t lo_copy = std::min(h, al);
                if (lo_copy > 0) std::memcpy(z.data(), A, lo_copy * sizeof(uint64_t));
                std::memcpy(z.data() + h, r1.data(), nl * sizeof(uint64_t));
                div_3n_2n(z.data(), 3 * h, B, h, Q, R, ks);
            }

            static void div_3n_2n(const uint64_t* A, size_t al,
                                  const uint64_t* B, size_t h,
                                  uint64_t* Q, uint64_t* R,
                                  uint64_t* ks) {
                // B has length 2*h = [B0, B1], A has length <= 3*h = [A0, A1, A2]
                size_t nl = 2 * h;
                std::memset(Q, 0, h * sizeof(uint64_t));
                std::memset(R, 0, nl * sizeof(uint64_t));

                const uint64_t* B0 = B;
                const uint64_t* B1 = B + h;

                std::vector<uint64_t> r1(h + 1, 0);
                size_t top_len = (al > nl) ? std::min(h, al - nl) : 0;
                size_t hi_len = (al > h) ? std::min(nl, al - h) : 0;

                if (cmp(A + nl, top_len, B1, h) < 0) {
                    div_2n_1n(A + h, hi_len, B1, h, Q, r1.data(), ks);
                } else {
                    std::memset(Q, 0xFF, h * sizeof(uint64_t));
                    // r1 = [A2, A1] - (B1 << h) + B1 = A1 + B1 (since A2 == B1)
                    // More generally: compute A_hi[0..h) + B1 into r1[0..h+1), plus (A2 - B1)*W^h
                    uint128_t carry = 0;
                    for (size_t i = 0; i < h; ++i) {
                        uint64_t a1i = (h + i < al) ? A[h + i] : 0ULL;
                        carry += static_cast<uint128_t>(a1i) + B1[i];
                        r1[i] = static_cast<uint64_t>(carry);
                        carry >>= 64;
                    }
                    r1[h] = static_cast<uint64_t>(carry);
                }

                std::vector<uint64_t> D(nl, 0);
                mul_karatsuba_arena(Q, h, B0, h, D.data(), ks);

                // R_full = (r1 << h) + A0, kept as R[0..2h) + r_top
                size_t lo_copy = std::min(h, al);
                if (lo_copy > 0) std::memcpy(R, A, lo_copy * sizeof(uint64_t));
                std::memcpy(R + h, r1.data(), h * sizeof(uint64_t));
                int64_t r_top = static_cast<int64_t>(r1[h]);

                uint64_t borrow = 0;
                for (size_t i = 0; i < nl; ++i) {
                    uint64_t ri = R[i];
                    uint64_t di = D[i];
                    uint64_t d1 = ri - di;
                    uint64_t b1 = (ri < di) ? 1ULL : 0ULL;
                    uint64_t d2 = d1 - borrow;
                    uint64_t b2 = (d1 < borrow) ? 1ULL : 0ULL;
                    R[i] = d2;
                    borrow = b1 | b2;
                }
                r_top -= static_cast<int64_t>(borrow);

                while (r_top < 0) {
                    // Decrement Q by 1
                    for (size_t i = 0; i < h; ++i) {
                        if (Q[i]-- != 0ULL) break;
                    }
                    uint128_t c = 0;
                    for (size_t i = 0; i < nl; ++i) {
                        c += static_cast<uint128_t>(R[i]) + B[i];
                        R[i] = static_cast<uint64_t>(c);
                        c >>= 64;
                    }
                    r_top += static_cast<int64_t>(c);
                }
            }
        };

        size_t t = std::max<size_t>(2, (a_trim + n_pad - 1) / n_pad);
        size_t top_off = (t - 1) * n_pad;
        size_t top_cnt = (a_trim > top_off) ? (a_trim - top_off) : 0;
        if (cmp_raw(A_norm.data() + top_off, top_cnt, B_norm.data(), n_pad) >= 0) {
            ++t;
        }

        std::vector<uint64_t> Q_full(t * n_pad, 0);
        std::vector<uint64_t> Z(2 * n_pad, 0);
        std::vector<uint64_t> R_blk(n_pad, 0);
        std::vector<uint64_t> q_blk(n_pad, 0);

        size_t rem_off = (t - 1) * n_pad;
        if (a_trim > rem_off) {
            std::memcpy(R_blk.data(), A_norm.data() + rem_off, (a_trim - rem_off) * sizeof(uint64_t));
        }

        for (size_t j = t - 1; j-- > 0;) {
            std::memset(Z.data(), 0, 2 * n_pad * sizeof(uint64_t));
            size_t blk_off = j * n_pad;
            if (a_trim > blk_off) {
                size_t cp = std::min(n_pad, a_trim - blk_off);
                std::memcpy(Z.data(), A_norm.data() + blk_off, cp * sizeof(uint64_t));
            }
            std::memcpy(Z.data() + n_pad, R_blk.data(), n_pad * sizeof(uint64_t));
            BZHelper::div_2n_1n(Z.data(), 2 * n_pad, B_norm.data(), n_pad, q_blk.data(), R_blk.data(), kscratch.data());
            std::memcpy(Q_full.data() + blk_off, q_blk.data(), n_pad * sizeof(uint64_t));
        }

        // Un-normalize R_blk right by (limb_pad * 64 + clz) bits
        std::vector<uint64_t> R_out(blen, 0);
        if (clz == 0) {
            std::memcpy(R_out.data(), R_blk.data() + limb_pad, blen * sizeof(uint64_t));
        } else {
            int lshift = 64 - clz;
            uint64_t carry = 0;
            for (size_t i = blen; i-- > 0;) {
                R_out[i] = (R_blk[limb_pad + i] >> clz) | carry;
                carry = R_blk[limb_pad + i] << lshift;
            }
        }

        size_t q_trimmed = BZHelper::trim(Q_full.data(), Q_full.size());
        size_t r_trimmed = BZHelper::trim(R_out.data(), blen);
        BigInt q_res, r_res;
        q_res.assign_limbs(q_sign, Q_full.data(), q_trimmed);
        r_res.assign_limbs(r_sign, R_out.data(), r_trimmed);
        return std::make_pair(std::move(q_res), std::move(r_res));
    }

    size_t total = n + (alen + 1) + q_len + n;
    uint64_t* arena = new uint64_t[total];
    uint64_t* vn = arena;
    uint64_t* un = vn + n;
    uint64_t* q = un + (alen + 1);
    uint64_t* rem = q + q_len;

    knuth_divmod_core(a, alen, b, blen, vn, un, q, rem);

    BigInt q_res, r_res;
    q_res.assign_limbs(q_sign, q, q_len);
    r_res.assign_limbs(r_sign, rem, n);
    delete[] arena;
    return std::make_pair(std::move(q_res), std::move(r_res));
}

BigInt& BigInt::operator*=(const BigInt& rhs) {
    *this = *this * rhs;
    return *this;
}

BigInt& BigInt::operator/=(const BigInt& rhs) {
    *this = *this / rhs;
    return *this;
}

BigInt& BigInt::operator%=(const BigInt& rhs) {
    *this = *this % rhs;
    return *this;
}

} // namespace bignum
