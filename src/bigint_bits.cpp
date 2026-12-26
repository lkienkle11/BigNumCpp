#include "bignum/bigint.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace bignum {

namespace {

uint64_t word_at_twos(const uint64_t* pos_limbs, size_t pos_len, bool is_neg,
                      const uint64_t* m1_limbs, size_t m1_len, size_t idx) noexcept {
    if (!is_neg) {
        return idx < pos_len ? pos_limbs[idx] : 0ULL;
    }
    return idx < m1_len ? ~m1_limbs[idx] : ~0ULL;
}

} // namespace

size_t BigInt::bitLength() const noexcept {
    if (signed_len_ == 0) return 0;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    return (len - 1) * 64 + static_cast<size_t>(64 - __builtin_clzll(p[len - 1]));
}

size_t BigInt::popcount() const noexcept {
    if (signed_len_ == 0) return 0;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    size_t total = 0;
    for (size_t i = 0; i < len; ++i) {
        total += static_cast<size_t>(__builtin_popcountll(p[i]));
    }
    return total;
}

size_t BigInt::trailingZeros() const noexcept {
    if (signed_len_ == 0) return 0;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    size_t tz = 0;
    for (size_t i = 0; i < len; ++i) {
        if (p[i] == 0) {
            tz += 64;
        } else {
            tz += static_cast<size_t>(__builtin_ctzll(p[i]));
            break;
        }
    }
    return tz;
}

BigInt BigInt::operator~() const {
    // Infinite two's complement: ~x == -(x + 1)
    return -(*this + 1);
}

bool BigInt::testBit(size_t index) const noexcept {
    size_t word_idx = index / 64;
    size_t bit_idx = index % 64;
    if (signed_len_ >= 0) {
        if (word_idx >= abs_len()) return false;
        return ((limbs()[word_idx] >> bit_idx) & 1ULL) != 0;
    }
    BigInt m1 = (-*this) - 1;
    if (word_idx >= m1.abs_len()) return true;
    return (((~m1.limbs()[word_idx]) >> bit_idx) & 1ULL) != 0;
}

BigInt BigInt::setBit(size_t index) const {
    return *this | (BigInt(1) << static_cast<int64_t>(index));
}

BigInt BigInt::clearBit(size_t index) const {
    return *this & ~(BigInt(1) << static_cast<int64_t>(index));
}

BigInt BigInt::flipBit(size_t index) const {
    return *this ^ (BigInt(1) << static_cast<int64_t>(index));
}

BigInt operator&(const BigInt& lhs, const BigInt& rhs) {
    bool l_neg = lhs.isNegative();
    bool r_neg = rhs.isNegative();
    BigInt l_m1 = l_neg ? ((-lhs) - 1) : BigInt();
    BigInt r_m1 = r_neg ? ((-rhs) - 1) : BigInt();

    const uint64_t* lp = l_neg ? l_m1.limbs() : lhs.limbs();
    size_t ll = l_neg ? l_m1.abs_len() : lhs.abs_len();
    const uint64_t* rp = r_neg ? r_m1.limbs() : rhs.limbs();
    size_t rl = r_neg ? r_m1.abs_len() : rhs.abs_len();

    size_t max_len = std::max(ll, rl);
    bool res_neg = l_neg && r_neg;
    std::vector<uint64_t> words(max_len);
    for (size_t i = 0; i < max_len; ++i) {
        uint64_t lw = word_at_twos(lp, ll, l_neg, lp, ll, i);
        uint64_t rw = word_at_twos(rp, rl, r_neg, rp, rl, i);
        words[i] = lw & rw;
    }
    if (!res_neg) {
        BigInt res;
        res.assign_limbs(1, words.data(), words.size());
        return res;
    }
    uint64_t carry = 1;
    for (size_t i = 0; i < words.size(); ++i) {
        unsigned __int128 sum = static_cast<unsigned __int128>(~words[i]) + carry;
        words[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    if (carry != 0) words.push_back(carry);
    BigInt res;
    res.assign_limbs(-1, words.data(), words.size());
    return res;
}

BigInt operator|(const BigInt& lhs, const BigInt& rhs) {
    bool l_neg = lhs.isNegative();
    bool r_neg = rhs.isNegative();
    BigInt l_m1 = l_neg ? ((-lhs) - 1) : BigInt();
    BigInt r_m1 = r_neg ? ((-rhs) - 1) : BigInt();

    const uint64_t* lp = l_neg ? l_m1.limbs() : lhs.limbs();
    size_t ll = l_neg ? l_m1.abs_len() : lhs.abs_len();
    const uint64_t* rp = r_neg ? r_m1.limbs() : rhs.limbs();
    size_t rl = r_neg ? r_m1.abs_len() : rhs.abs_len();

    size_t max_len = std::max(ll, rl);
    bool res_neg = l_neg || r_neg;
    std::vector<uint64_t> words(max_len);
    for (size_t i = 0; i < max_len; ++i) {
        uint64_t lw = word_at_twos(lp, ll, l_neg, lp, ll, i);
        uint64_t rw = word_at_twos(rp, rl, r_neg, rp, rl, i);
        words[i] = lw | rw;
    }
    if (!res_neg) {
        BigInt res;
        res.assign_limbs(1, words.data(), words.size());
        return res;
    }
    uint64_t carry = 1;
    for (size_t i = 0; i < words.size(); ++i) {
        unsigned __int128 sum = static_cast<unsigned __int128>(~words[i]) + carry;
        words[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    if (carry != 0) words.push_back(carry);
    BigInt res;
    res.assign_limbs(-1, words.data(), words.size());
    return res;
}

BigInt operator^(const BigInt& lhs, const BigInt& rhs) {
    bool l_neg = lhs.isNegative();
    bool r_neg = rhs.isNegative();
    BigInt l_m1 = l_neg ? ((-lhs) - 1) : BigInt();
    BigInt r_m1 = r_neg ? ((-rhs) - 1) : BigInt();

    const uint64_t* lp = l_neg ? l_m1.limbs() : lhs.limbs();
    size_t ll = l_neg ? l_m1.abs_len() : lhs.abs_len();
    const uint64_t* rp = r_neg ? r_m1.limbs() : rhs.limbs();
    size_t rl = r_neg ? r_m1.abs_len() : rhs.abs_len();

    size_t max_len = std::max(ll, rl);
    bool res_neg = (l_neg != r_neg);
    std::vector<uint64_t> words(max_len);
    for (size_t i = 0; i < max_len; ++i) {
        uint64_t lw = word_at_twos(lp, ll, l_neg, lp, ll, i);
        uint64_t rw = word_at_twos(rp, rl, r_neg, rp, rl, i);
        words[i] = lw ^ rw;
    }
    if (!res_neg) {
        BigInt res;
        res.assign_limbs(1, words.data(), words.size());
        return res;
    }
    uint64_t carry = 1;
    for (size_t i = 0; i < words.size(); ++i) {
        unsigned __int128 sum = static_cast<unsigned __int128>(~words[i]) + carry;
        words[i] = static_cast<uint64_t>(sum);
        carry = static_cast<uint64_t>(sum >> 64);
    }
    if (carry != 0) words.push_back(carry);
    BigInt res;
    res.assign_limbs(-1, words.data(), words.size());
    return res;
}

BigInt operator<<(const BigInt& lhs, int64_t shift) {
    if (shift < 0) {
        return lhs >> (-shift);
    }
    if (lhs.signed_len_ == 0 || shift == 0) {
        return lhs;
    }
    size_t word_shift = static_cast<size_t>(shift) / 64;
    int bit_shift = static_cast<int>(static_cast<size_t>(shift) % 64);

    size_t len = lhs.abs_len();
    const uint64_t* p = lhs.limbs();
    size_t out_len = len + word_shift + (bit_shift ? 1 : 0);
    std::vector<uint64_t> out(out_len, 0);

    if (bit_shift == 0) {
        for (size_t i = 0; i < len; ++i) {
            out[i + word_shift] = p[i];
        }
    } else {
        int rshift = 64 - bit_shift;
        uint64_t carry = 0;
        for (size_t i = 0; i < len; ++i) {
            out[i + word_shift] = (p[i] << bit_shift) | carry;
            carry = p[i] >> rshift;
        }
        out[len + word_shift] = carry;
    }
    BigInt res;
    res.assign_limbs(lhs.sign(), out.data(), out_len);
    return res;
}

BigInt operator>>(const BigInt& lhs, int64_t shift) {
    if (shift < 0) {
        return lhs << (-shift);
    }
    if (lhs.signed_len_ == 0 || shift == 0) {
        return lhs;
    }
    // Arithmetic right shift in infinite two's complement:
    // If x < 0, x >> k == -(((-x - 1) >> k) + 1)
    if (lhs.isNegative()) {
        BigInt m1 = (-lhs) - 1;
        return -((m1 >> shift) + 1);
    }
    size_t word_shift = static_cast<size_t>(shift) / 64;
    int bit_shift = static_cast<int>(static_cast<size_t>(shift) % 64);

    size_t len = lhs.abs_len();
    if (word_shift >= len) {
        return BigInt();
    }
    const uint64_t* p = lhs.limbs();
    size_t out_len = len - word_shift;
    std::vector<uint64_t> out(out_len, 0);

    if (bit_shift == 0) {
        for (size_t i = 0; i < out_len; ++i) {
            out[i] = p[i + word_shift];
        }
    } else {
        int lshift = 64 - bit_shift;
        uint64_t carry = 0;
        for (size_t i = out_len; i-- > 0;) {
            uint64_t cur = p[i + word_shift];
            out[i] = (cur >> bit_shift) | carry;
            carry = cur << lshift;
        }
    }
    BigInt res;
    res.assign_limbs(1, out.data(), out_len);
    return res;
}

BigInt& BigInt::operator&=(const BigInt& rhs) {
    *this = *this & rhs;
    return *this;
}
BigInt& BigInt::operator|=(const BigInt& rhs) {
    *this = *this | rhs;
    return *this;
}
BigInt& BigInt::operator^=(const BigInt& rhs) {
    *this = *this ^ rhs;
    return *this;
}
BigInt& BigInt::operator<<=(int64_t shift) {
    *this = *this << shift;
    return *this;
}
BigInt& BigInt::operator>>=(int64_t shift) {
    *this = *this >> shift;
    return *this;
}

} // namespace bignum
