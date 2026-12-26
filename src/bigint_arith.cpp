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
        unsigned __int128 sum = static_cast<unsigned __int128>(a[i]) + b[i] + carry;
        out[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    for (; i < alen; ++i) {
        unsigned __int128 sum = static_cast<unsigned __int128>(a[i]) + carry;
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

    // 256-bit stack fast path (<= 4 limbs result)
    if (max_len <= 5) {
        uint64_t buf[5];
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
    int rs = -rhs.sign(); // negate rhs sign
    size_t max_len = std::max(alen, blen) + 1;

    if (max_len <= 5) {
        uint64_t buf[5];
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

constexpr size_t kKaratsubaThreshold = 32;

void mul_schoolbook(const uint64_t* a, size_t alen,
                    const uint64_t* b, size_t blen,
                    uint64_t* out) noexcept {
    std::memset(out, 0, (alen + blen) * sizeof(uint64_t));
    for (size_t i = 0; i < alen; ++i) {
        uint64_t ai = a[i];
        unsigned __int128 carry = 0;
        for (size_t j = 0; j < blen; ++j) {
            unsigned __int128 cur = static_cast<unsigned __int128>(ai) * b[j] + out[i + j] + carry;
            out[i + j] = static_cast<uint64_t>(cur);
            carry = cur >> 64;
        }
        out[i + blen] += static_cast<uint64_t>(carry);
    }
}

void add_inplace_at(uint64_t* dst, size_t dst_len, size_t offset,
                    const uint64_t* src, size_t src_len) noexcept {
    unsigned __int128 carry = 0;
    size_t i = 0;
    for (; i < src_len; ++i) {
        carry += static_cast<unsigned __int128>(dst[offset + i]) + src[i];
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
    uint64_t borrow = 0;
    size_t i = 0;
    for (; i < src_len; ++i) {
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
    unsigned __int128 carry = 0;
    size_t i = 0;
    for (; i < blen; ++i) {
        carry += static_cast<unsigned __int128>(a[i]) + b[i];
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

// Karatsuba multiplication: out must have space for (alen + blen) limbs
void mul_karatsuba(const uint64_t* a, size_t alen,
                   const uint64_t* b, size_t blen,
                   uint64_t* out) {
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

    // Unbalanced case: split `a` into chunks of size `blen`
    if (alen >= 2 * blen) {
        std::memset(out, 0, (alen + blen) * sizeof(uint64_t));
        std::vector<uint64_t> tmp(2 * blen);
        for (size_t offset = 0; offset < alen; offset += blen) {
            size_t chunk = std::min(blen, alen - offset);
            mul_karatsuba(a + offset, chunk, b, blen, tmp.data());
            add_inplace_at(out, alen + blen, offset, tmp.data(), chunk + blen);
        }
        return;
    }

    size_t half = (alen + 1) / 2;
    size_t a0_len = std::min(alen, half);
    size_t a1_len = alen - a0_len;
    size_t b0_len = std::min(blen, half);
    size_t b1_len = blen - b0_len;

    std::memset(out, 0, (alen + blen) * sizeof(uint64_t));

    // z0 = a0 * b0 (placed directly in out[0 .. a0_len + b0_len])
    std::vector<uint64_t> z0(a0_len + b0_len);
    mul_karatsuba(a, a0_len, b, b0_len, z0.data());

    // z2 = a1 * b1
    std::vector<uint64_t> z2(a1_len + b1_len);
    if (a1_len > 0 && b1_len > 0) {
        mul_karatsuba(a + half, a1_len, b + half, b1_len, z2.data());
    }

    // sa = a0 + a1, sb = b0 + b1
    std::vector<uint64_t> sa(half + 1, 0);
    std::vector<uint64_t> sb(half + 1, 0);
    size_t sa_len = add_arrays(a, a0_len, a + half, a1_len, sa.data());
    size_t sb_len = add_arrays(b, b0_len, b + half, b1_len, sb.data());

    // z1 = sa * sb - z0 - z2
    std::vector<uint64_t> z1(sa_len + sb_len, 0);
    mul_karatsuba(sa.data(), sa_len, sb.data(), sb_len, z1.data());
    sub_inplace(z1.data(), z1.size(), z0.data(), z0.size());
    if (!z2.empty()) {
        sub_inplace(z1.data(), z1.size(), z2.data(), z2.size());
    }

    add_inplace_at(out, alen + blen, 0, z0.data(), z0.size());
    add_inplace_at(out, alen + blen, half, z1.data(), z1.size());
    if (!z2.empty()) {
        add_inplace_at(out, alen + blen, 2 * half, z2.data(), z2.size());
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

    // Stack fast path up to 256-bit x 256-bit = 512-bit (8 limbs)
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
        mul_karatsuba(lhs.limbs(), alen, rhs.limbs(), blen, ptr);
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
        return {BigInt(), BigInt()};
    }

    size_t alen = lhs.abs_len();
    size_t blen = rhs.abs_len();
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();

    int c = cmp_magnitude(a, alen, b, blen);
    if (c < 0) {
        return {BigInt(), lhs};
    }

    int q_sign = (lhs.sign() == rhs.sign()) ? 1 : -1;
    int r_sign = lhs.sign();

    if (c == 0) {
        return {BigInt(q_sign), BigInt()};
    }

    // Single-limb divisor fast path
    if (blen == 1) {
        uint64_t d = b[0];
        std::vector<uint64_t> q(alen);
        unsigned __int128 rem = 0;
        for (size_t i = alen; i-- > 0;) {
            unsigned __int128 cur = (rem << 64) | a[i];
            q[i] = static_cast<uint64_t>(cur / d);
            rem = cur % d;
        }
        BigInt q_res, r_res;
        q_res.assign_limbs(q_sign, q.data(), alen);
        uint64_t r64 = static_cast<uint64_t>(rem);
        r_res.assign_limbs(r_sign, &r64, r64 ? 1 : 0);
        return {std::move(q_res), std::move(r_res)};
    }

    // Knuth Algorithm D (base 2^64)
    size_t n = blen;
    size_t m = alen - n;
    int shift = __builtin_clzll(b[n - 1]);

    std::vector<uint64_t> vn(n);
    std::vector<uint64_t> un(alen + 1, 0);

    if (shift == 0) {
        std::memcpy(vn.data(), b, n * sizeof(uint64_t));
        std::memcpy(un.data(), a, alen * sizeof(uint64_t));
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

    std::vector<uint64_t> q(m + 1, 0);
    uint64_t v1 = vn[n - 1];
    uint64_t v0 = vn[n - 2];

    for (size_t j = m + 1; j-- > 0;) {
        uint64_t u2 = un[j + n];
        uint64_t u1 = un[j + n - 1];
        uint64_t u0 = un[j + n - 2];

        unsigned __int128 num = (static_cast<unsigned __int128>(u2) << 64) | u1;
        unsigned __int128 qhat;
        unsigned __int128 rhat;
        if (u2 >= v1) {
            qhat = UINT64_MAX;
            rhat = static_cast<unsigned __int128>(u1) + v1;
        } else {
            qhat = num / v1;
            rhat = num % v1;
        }

        while (rhat <= UINT64_MAX &&
               (qhat * v0) > ((rhat << 64) | static_cast<unsigned __int128>(u0))) {
            --qhat;
            rhat += v1;
        }

        // Multiply and subtract: un[j .. j+n] -= qhat * vn[0 .. n-1]
        unsigned __int128 k = 0;
        for (size_t i = 0; i < n; ++i) {
            unsigned __int128 p = qhat * vn[i] + k;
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
            unsigned __int128 c_add = 0;
            for (size_t i = 0; i < n; ++i) {
                c_add += static_cast<unsigned __int128>(un[j + i]) + vn[i];
                un[j + i] = static_cast<uint64_t>(c_add);
                c_add >>= 64;
            }
            un[j + n] += static_cast<uint64_t>(c_add);
        }
        q[j] = static_cast<uint64_t>(qhat);
    }

    // Denormalize remainder un[0 .. n-1] >> shift
    std::vector<uint64_t> rem(n, 0);
    if (shift == 0) {
        std::memcpy(rem.data(), un.data(), n * sizeof(uint64_t));
    } else {
        int lshift = 64 - shift;
        uint64_t carry = 0;
        for (size_t i = n; i-- > 0;) {
            rem[i] = (un[i] >> shift) | carry;
            carry = un[i] << lshift;
        }
    }

    BigInt q_res, r_res;
    q_res.assign_limbs(q_sign, q.data(), m + 1);
    r_res.assign_limbs(r_sign, rem.data(), n);
    return {std::move(q_res), std::move(r_res)};
}

BigInt& BigInt::operator+=(const BigInt& rhs) {
    *this = *this + rhs;
    return *this;
}

BigInt& BigInt::operator-=(const BigInt& rhs) {
    *this = *this - rhs;
    return *this;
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
