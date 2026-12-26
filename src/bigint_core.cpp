#include "bignum/bigint.hpp"

#include <algorithm>
#include <cstring>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <vector>

namespace bignum {

static_assert(sizeof(BigInt) == 24, "BigInt must remain 24 bytes");

namespace {

const uint64_t kDecChunkBase = 10000000000000000000ULL; // 10^19
const int kDecChunkDigits = 19;

int digit_val(char ch) noexcept {
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'a' && ch <= 'z') return ch - 'a' + 10;
    if (ch >= 'A' && ch <= 'Z') return ch - 'A' + 10;
    return -1;
}

size_t u64_to_dec(uint64_t v, char* buf) noexcept {
    char tmp[24];
    size_t n = 0;
    do {
        tmp[n++] = static_cast<char>('0' + (v % 10ULL));
        v /= 10ULL;
    } while (v > 0);
    for (size_t i = 0; i < n; ++i) {
        buf[i] = tmp[n - 1 - i];
    }
    return n;
}

void mul_add_scalar(std::vector<uint64_t>& limbs, uint64_t mul, uint64_t add) {
    uint128_t carry = add;
    for (size_t i = 0; i < limbs.size(); ++i) {
        uint128_t cur = static_cast<uint128_t>(limbs[i]) * mul + carry;
        limbs[i] = static_cast<uint64_t>(cur);
        carry = cur >> 64;
    }
    if (carry != 0) {
        limbs.push_back(static_cast<uint64_t>(carry));
    }
}

uint64_t divmod_scalar_inplace_raw(uint64_t* limbs, size_t& len, uint64_t divisor) noexcept {
    uint128_t rem = 0;
    for (size_t i = len; i-- > 0;) {
        uint128_t cur = (rem << 64) | limbs[i];
        limbs[i] = static_cast<uint64_t>(cur / divisor);
        rem = cur % divisor;
    }
    while (len > 0 && limbs[len - 1] == 0) {
        --len;
    }
    return static_cast<uint64_t>(rem);
}

// Cached powers of 10^(19 * 2^k) for O(M(N) log N) decimal parse & formatting without recomputing pow(10, ...)
const BigInt& pow10_dec_ladder(size_t k) {
    thread_local std::vector<BigInt> cache;
    if (cache.empty()) {
        cache.push_back(BigInt(kDecChunkBase));
    }
    while (cache.size() <= k) {
        BigInt next = cache.back() * cache.back();
        cache.push_back(std::move(next));
    }
    return cache[k];
}

void format_dec_dac(const BigInt& v, std::string& out, size_t pad_width) {
    if (v.limbCount() <= 48) {
        std::string leaf = v.toString(10);
        if (leaf.size() < pad_width) {
            out.append(pad_width - leaf.size(), '0');
        }
        out.append(leaf);
        return;
    }
    // Find largest k such that pow10_dec_ladder(k)^2 > v (or pow10_dec_ladder(k) < v)
    size_t k = 0;
    while (k < 20) {
        if (pow10_dec_ladder(k + 1) > v) {
            break;
        }
        ++k;
    }
    size_t split_digits = static_cast<size_t>(kDecChunkDigits) * (static_cast<size_t>(1) << k);
    std::pair<BigInt, BigInt> qr = divmod(v, pow10_dec_ladder(k));
    size_t hi_pad = (pad_width > split_digits) ? (pad_width - split_digits) : 0;
    format_dec_dac(qr.first, out, hi_pad);
    format_dec_dac(qr.second, out, split_digits);
}

} // namespace

void BigInt::ensure_capacity(size_t needed) {
    if (needed <= kInlineLimbs) {
        return;
    }
    if (is_inline()) {
        size_t cap = std::max<size_t>(needed, 4);
        uint64_t* new_ptr = new uint64_t[cap];
        size_t cur_len = abs_len();
        for (size_t i = 0; i < cur_len; ++i) {
            new_ptr[i] = storage_.sso[i];
        }
        storage_.heap.ptr = new_ptr;
        storage_.heap.cap = cap;
        return;
    }
    if (needed > storage_.heap.cap) {
        size_t new_cap = std::max<size_t>(needed, storage_.heap.cap * 2);
        uint64_t* new_ptr = new uint64_t[new_cap];
        size_t cur_len = abs_len();
        if (cur_len > 0) {
            std::memcpy(new_ptr, storage_.heap.ptr, cur_len * sizeof(uint64_t));
        }
        delete[] storage_.heap.ptr;
        storage_.heap.ptr = new_ptr;
        storage_.heap.cap = new_cap;
    }
}

void BigInt::assign_limbs(int sign, const uint64_t* data, size_t len) {
    while (len > 0 && data[len - 1] == 0) {
        --len;
    }
    if (len == 0) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        signed_len_ = 0;
        storage_.sso[0] = 0;
        storage_.sso[1] = 0;
        return;
    }
    if (len <= kInlineLimbs) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        storage_.sso[0] = data[0];
        storage_.sso[1] = (len == 2) ? data[1] : 0ULL;
        signed_len_ = (sign < 0) ? -static_cast<int64_t>(len) : static_cast<int64_t>(len);
        return;
    }
    if (is_inline() || storage_.heap.cap < len) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        size_t cap = std::max<size_t>(len, 4);
        storage_.heap.ptr = new uint64_t[cap];
        storage_.heap.cap = cap;
    }
    std::memcpy(storage_.heap.ptr, data, len * sizeof(uint64_t));
    signed_len_ = (sign < 0) ? -static_cast<int64_t>(len) : static_cast<int64_t>(len);
}

void BigInt::assign_owned_heap(int sign, uint64_t* ptr, size_t cap, size_t len) noexcept {
    while (len > 0 && ptr[len - 1] == 0) {
        --len;
    }
    if (!is_inline()) {
        delete[] storage_.heap.ptr;
    }
    if (len == 0) {
        delete[] ptr;
        signed_len_ = 0;
        storage_.sso[0] = 0;
        storage_.sso[1] = 0;
        return;
    }
    if (len <= kInlineLimbs) {
        storage_.sso[0] = ptr[0];
        storage_.sso[1] = (len == 2) ? ptr[1] : 0ULL;
        delete[] ptr;
        signed_len_ = (sign < 0) ? -static_cast<int64_t>(len) : static_cast<int64_t>(len);
        return;
    }
    storage_.heap.ptr = ptr;
    storage_.heap.cap = cap;
    signed_len_ = (sign < 0) ? -static_cast<int64_t>(len) : static_cast<int64_t>(len);
}

void BigInt::normalize_len(int sign, size_t len) noexcept {
    uint64_t* p = limbs_mut();
    while (len > 0 && p[len - 1] == 0) {
        --len;
    }
    if (len == 0) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        signed_len_ = 0;
        storage_.sso[0] = 0;
        storage_.sso[1] = 0;
        return;
    }
    if (len <= kInlineLimbs && !is_inline()) {
        uint64_t* old_ptr = storage_.heap.ptr;
        uint64_t l0 = old_ptr[0];
        uint64_t l1 = (len == 2) ? old_ptr[1] : 0ULL;
        delete[] old_ptr;
        storage_.sso[0] = l0;
        storage_.sso[1] = l1;
    }
    signed_len_ = (sign < 0) ? -static_cast<int64_t>(len) : static_cast<int64_t>(len);
}

void BigInt::copy_from(const BigInt& other) {
    size_t len = other.abs_len();
    if (len <= kInlineLimbs) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        signed_len_ = other.signed_len_;
        storage_.sso[0] = other.storage_.sso[0];
        storage_.sso[1] = other.storage_.sso[1];
        return;
    }
    if (is_inline() || storage_.heap.cap < len) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        storage_.heap.ptr = new uint64_t[len];
        storage_.heap.cap = len;
    }
    std::memcpy(storage_.heap.ptr, other.storage_.heap.ptr, len * sizeof(uint64_t));
    signed_len_ = other.signed_len_;
}

BigInt::BigInt(const char* s) : signed_len_(0), storage_() {
    if (!s) {
        throw std::invalid_argument("Null pointer passed to BigInt");
    }
    parse_decimal(s, std::strlen(s));
}

BigInt::BigInt(const std::string& s) : signed_len_(0), storage_() {
    parse_decimal(s.data(), s.size());
}

BigInt::BigInt(const std::string& s, int base) : signed_len_(0), storage_() {
    parse_radix(s.data(), s.size(), base);
}

BigInt::BigInt(const char* s, int base) : signed_len_(0), storage_() {
    if (!s) {
        throw std::invalid_argument("Null pointer passed to BigInt");
    }
    parse_radix(s, std::strlen(s), base);
}

#if __cplusplus >= 201703L
BigInt::BigInt(std::string_view sv) : signed_len_(0), storage_() {
    parse_decimal(sv.data(), sv.size());
}

BigInt::BigInt(std::string_view sv, int base) : signed_len_(0), storage_() {
    parse_radix(sv.data(), sv.size(), base);
}

BigInt& BigInt::operator=(std::string_view sv) {
    parse_decimal(sv.data(), sv.size());
    return *this;
}
#endif

BigInt& BigInt::operator=(const char* s) {
    if (!s) {
        throw std::invalid_argument("Null pointer assigned to BigInt");
    }
    parse_decimal(s, std::strlen(s));
    return *this;
}

BigInt& BigInt::operator=(const std::string& s) {
    parse_decimal(s.data(), s.size());
    return *this;
}

void BigInt::parse_decimal(const char* data, size_t len) {
    if (!data || len == 0) {
        throw std::invalid_argument("Empty string passed to BigInt");
    }
    size_t pos = 0;
    int sign = 1;
    while (pos < len && (data[pos] == '-' || data[pos] == '+')) {
        if (data[pos] == '-') sign = -sign;
        ++pos;
    }
    if (pos >= len) {
        throw std::invalid_argument("Invalid BigInt string: no digits");
    }
    for (size_t i = pos; i < len; ++i) {
        if (data[i] < '0' || data[i] > '9') {
            throw std::invalid_argument("Invalid digit in BigInt decimal string");
        }
    }
    while (pos < len && data[pos] == '0') {
        ++pos;
    }
    if (pos == len) {
        assign_limbs(1, nullptr, 0);
        return;
    }

    size_t digits = len - pos;
    if (digits <= 19) {
        uint64_t val = 0;
        for (size_t i = pos; i < len; ++i) {
            val = val * 10 + static_cast<uint64_t>(data[i] - '0');
        }
        assign_limbs(sign, &val, 1);
        return;
    }

#if defined(__SIZEOF_INT128__)
    if (digits <= 38) {
        uint128_t val = 0;
        for (size_t i = pos; i < len; ++i) {
            val = val * 10 + static_cast<uint64_t>(data[i] - '0');
        }
        if (!is_inline()) delete[] storage_.heap.ptr;
        signed_len_ = 0;
        set_inline_u128(sign < 0, val);
        return;
    }
#endif

    if (digits <= 900) {
        std::vector<uint64_t> limbs;
        limbs.reserve((digits + 18) / 19);

        size_t first_len = digits % kDecChunkDigits;
        if (first_len == 0) first_len = kDecChunkDigits;

        uint64_t first_val = 0;
        for (size_t i = 0; i < first_len; ++i) {
            first_val = first_val * 10 + static_cast<uint64_t>(data[pos + i] - '0');
        }
        if (first_val != 0) {
            limbs.push_back(first_val);
        }
        pos += first_len;

        while (pos < len) {
            uint64_t chunk = 0;
            for (int i = 0; i < kDecChunkDigits; ++i) {
                chunk = chunk * 10 + static_cast<uint64_t>(data[pos + i] - '0');
            }
            mul_add_scalar(limbs, kDecChunkBase, chunk);
            pos += kDecChunkDigits;
        }
        assign_limbs(sign, limbs.data(), limbs.size());
        return;
    }

    // Divide-and-conquer decimal parsing for large strings (> 900 digits) using cached powers
    size_t k = 0;
    size_t chunk_digits = static_cast<size_t>(kDecChunkDigits);
    while (chunk_digits * 2 < digits && k < 20) {
        chunk_digits *= 2;
        ++k;
    }
    size_t hi_digits = digits - chunk_digits;
    BigInt hi, lo;
    hi.parse_decimal(data + pos, hi_digits);
    lo.parse_decimal(data + pos + hi_digits, chunk_digits);
    BigInt combined = hi * pow10_dec_ladder(k) + lo;
    if (sign < 0 && !combined.isZero()) {
        combined = -combined;
    }
    *this = std::move(combined);
}

void BigInt::parse_radix(const char* data, size_t len, int base) {
    if (base < 2 || base > 36) {
        throw std::invalid_argument("Radix must be in [2, 36]");
    }
    if (!data || len == 0) {
        throw std::invalid_argument("Empty string passed to BigInt");
    }
    size_t pos = 0;
    int sign = 1;
    while (pos < len && (data[pos] == '-' || data[pos] == '+')) {
        if (data[pos] == '-') sign = -sign;
        ++pos;
    }
    if (base == 16 && pos + 2 <= len && data[pos] == '0' &&
        (data[pos + 1] == 'x' || data[pos + 1] == 'X')) {
        pos += 2;
    } else if (base == 2 && pos + 2 <= len && data[pos] == '0' &&
               (data[pos + 1] == 'b' || data[pos + 1] == 'B')) {
        pos += 2;
    }
    if (pos >= len) {
        throw std::invalid_argument("Invalid BigInt radix string: no digits");
    }
    if (base == 10) {
        parse_decimal(data, len);
        return;
    }

    std::vector<uint64_t> limbs;
    uint64_t max_mul = 1;
    int chunk_digits = 0;
    while (max_mul <= UINT64_MAX / static_cast<uint64_t>(base)) {
        max_mul *= static_cast<uint64_t>(base);
        ++chunk_digits;
    }

    uint64_t cur = 0;
    uint64_t cur_mul = 1;
    int count = 0;
    for (size_t i = pos; i < len; ++i) {
        int d = digit_val(data[i]);
        if (d < 0 || d >= base) {
            throw std::invalid_argument("Invalid digit for base in BigInt");
        }
        cur = cur * static_cast<uint64_t>(base) + static_cast<uint64_t>(d);
        cur_mul *= static_cast<uint64_t>(base);
        ++count;
        if (count == chunk_digits) {
            mul_add_scalar(limbs, cur_mul, cur);
            cur = 0;
            cur_mul = 1;
            count = 0;
        }
    }
    if (count > 0) {
        mul_add_scalar(limbs, cur_mul, cur);
    }
    assign_limbs(sign, limbs.data(), limbs.size());
}

int BigInt::cmp_magnitude(const uint64_t* a, size_t alen,
                          const uint64_t* b, size_t blen) noexcept {
    if (alen != blen) {
        return alen < blen ? -1 : 1;
    }
    for (size_t i = alen; i-- > 0;) {
        if (a[i] != b[i]) {
            return a[i] < b[i] ? -1 : 1;
        }
    }
    return 0;
}

int BigInt::compare_slow(const BigInt& rhs) const noexcept {
    int ls = sign();
    int rs = rhs.sign();
    if (ls != rs) return ls < rs ? -1 : 1;
    if (ls == 0) return 0;
    int c = cmp_magnitude(limbs(), abs_len(), rhs.limbs(), rhs.abs_len());
    return (ls > 0) ? c : -c;
}

bool BigInt::eq_slow(const BigInt& lhs, const BigInt& rhs) noexcept {
    size_t len = lhs.abs_len();
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();
    return std::memcmp(a, b, len * sizeof(uint64_t)) == 0;
}

BigInt BigInt::neg_slow(const BigInt& v) {
    BigInt res(v);
    res.signed_len_ = -res.signed_len_;
    return res;
}

BigInt BigInt::abs_slow(const BigInt& v) {
    BigInt res(v);
    if (res.signed_len_ < 0) res.signed_len_ = -res.signed_len_;
    return res;
}

double BigInt::toDouble() const noexcept {
    if (signed_len_ == 0) return 0.0;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    double res = 0.0;
    const double kTwoPow64 = 18446744073709551616.0;
    for (size_t i = len; i-- > 0;) {
        res = res * kTwoPow64 + static_cast<double>(p[i]);
    }
    return signed_len_ < 0 ? -res : res;
}

long double BigInt::toLongDouble() const noexcept {
    if (signed_len_ == 0) return 0.0L;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    long double res = 0.0L;
    const long double kTwoPow64 = 18446744073709551616.0L;
    for (size_t i = len; i-- > 0;) {
        res = res * kTwoPow64 + static_cast<long double>(p[i]);
    }
    return signed_len_ < 0 ? -res : res;
}

std::string BigInt::toString(int base) const {
    if (base < 2 || base > 36) {
        throw std::invalid_argument("Radix must be in [2, 36]");
    }
    if (signed_len_ == 0) {
        return "0";
    }
    const bool neg = signed_len_ < 0;
    const size_t len = abs_len();
    const uint64_t* p = limbs();

    if (base == 2) {
        size_t bits = bitLength();
        std::string out;
        out.reserve(bits + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        int top_bits = 64 - __builtin_clzll(p[len - 1]);
        for (int b = top_bits - 1; b >= 0; --b) {
            out.push_back(((p[len - 1] >> b) & 1ULL) ? '1' : '0');
        }
        for (size_t i = len - 1; i-- > 0;) {
            for (int b = 63; b >= 0; --b) {
                out.push_back(((p[i] >> b) & 1ULL) ? '1' : '0');
            }
        }
        return out;
    }

    if (base == 16) {
        static const char kHex[] = "0123456789abcdef";
        std::string out;
        out.reserve(len * 16 + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        uint64_t top = p[len - 1];
        int nibbles = 16;
        while (nibbles > 1 && ((top >> ((nibbles - 1) * 4)) & 0xFULL) == 0) {
            --nibbles;
        }
        for (int k = nibbles - 1; k >= 0; --k) {
            out.push_back(kHex[(top >> (k * 4)) & 0xFULL]);
        }
        for (size_t i = len - 1; i-- > 0;) {
            uint64_t v = p[i];
            for (int shift = 60; shift >= 0; shift -= 4) {
                out.push_back(kHex[(v >> shift) & 0xFULL]);
            }
        }
        return out;
    }

    // Zero-allocation fast-paths for 1-limb and 2-limb decimal
    if (base == 10 && len == 1) {
        char buf[32];
        size_t idx = 0;
        if (neg) buf[idx++] = '-';
        idx += u64_to_dec(p[0], buf + idx);
        return std::string(buf, idx);
    }

#if defined(__SIZEOF_INT128__)
    if (base == 10 && len == 2) {
        uint128_t v = inline_mag128();
        uint64_t chunks[3];
        size_t nc = 0;
        while (v > 0) {
            chunks[nc++] = static_cast<uint64_t>(v % kDecChunkBase);
            v /= kDecChunkBase;
        }
        char buf[48];
        size_t idx = 0;
        if (neg) buf[idx++] = '-';
        idx += u64_to_dec(chunks[nc - 1], buf + idx);
        for (size_t i = nc - 1; i-- > 0;) {
            char cbuf[24];
            size_t dlen = u64_to_dec(chunks[i], cbuf);
            for (size_t z = 0; z < kDecChunkDigits - dlen; ++z) buf[idx++] = '0';
            std::memcpy(buf + idx, cbuf, dlen);
            idx += dlen;
        }
        return std::string(buf, idx);
    }
#endif

    // Stack buffer up to 16 limbs (1024-bit) to avoid heap allocations
    if (base == 10 && len <= 16) {
        uint64_t tmp[16];
        std::memcpy(tmp, p, len * sizeof(uint64_t));
        size_t cur_len = len;
        uint64_t chunks[24];
        size_t nc = 0;
        while (cur_len > 0) {
            chunks[nc++] = divmod_scalar_inplace_raw(tmp, cur_len, kDecChunkBase);
        }
        std::string out;
        out.reserve(nc * kDecChunkDigits + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        char buf[24];
        size_t dlen = u64_to_dec(chunks[nc - 1], buf);
        out.append(buf, dlen);
        for (size_t i = nc - 1; i-- > 0;) {
            dlen = u64_to_dec(chunks[i], buf);
            out.append(kDecChunkDigits - dlen, '0');
            out.append(buf, dlen);
        }
        return out;
    }

    // Divide-and-conquer decimal formatting for very large BigInts (> 48 limbs) into a single buffer
    if (base == 10 && len > 48) {
        uint64_t approx_digits = (static_cast<uint64_t>(bitLength()) * 30103ULL) / 100000ULL + 2ULL;
        std::string out;
        out.reserve(static_cast<size_t>(approx_digits) + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        format_dec_dac(this->abs(), out, 0);
        return out;
    }

    std::vector<uint64_t> tmp(p, p + len);
    size_t cur_len = tmp.size();

    if (base == 10) {
        std::vector<uint64_t> chunks;
        chunks.reserve(len + 1);
        while (cur_len > 0) {
            chunks.push_back(divmod_scalar_inplace_raw(tmp.data(), cur_len, kDecChunkBase));
        }
        std::string out;
        out.reserve(chunks.size() * kDecChunkDigits + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        char buf[24];
        size_t dlen = u64_to_dec(chunks.back(), buf);
        out.append(buf, dlen);
        for (size_t i = chunks.size() - 1; i-- > 0;) {
            dlen = u64_to_dec(chunks[i], buf);
            out.append(kDecChunkDigits - dlen, '0');
            out.append(buf, dlen);
        }
        return out;
    }

    static const char kDigits[] = "0123456789abcdefghijklmnopqrstuvwxyz";
    std::string rev;
    while (cur_len > 0) {
        uint64_t r = divmod_scalar_inplace_raw(tmp.data(), cur_len, static_cast<uint64_t>(base));
        rev.push_back(kDigits[r]);
    }
    if (neg) rev.push_back('-');
    std::reverse(rev.begin(), rev.end());
    return rev;
}

size_t BigInt::hashCode() const noexcept {
    uint64_t h = static_cast<uint64_t>(signed_len_) * 0x9e3779b97f4a7c15ULL;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    for (size_t i = 0; i < len; ++i) {
        uint64_t x = p[i];
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        x ^= (x >> 31);
        h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    }
    return static_cast<size_t>(h);
}

std::ostream& operator<<(std::ostream& os, const BigInt& v) {
    std::ios_base::fmtflags flags = os.flags();
    int base = 10;
    if (flags & std::ios_base::hex) {
        base = 16;
    } else if (flags & std::ios_base::oct) {
        base = 8;
    }
    std::string s = v.toString(base);
    if (base == 16 && (flags & std::ios_base::uppercase)) {
        for (size_t i = 0; i < s.size(); ++i) {
            if (s[i] >= 'a' && s[i] <= 'f') s[i] = static_cast<char>(s[i] - 'a' + 'A');
        }
    }
    return os << s;
}

std::istream& operator>>(std::istream& is, BigInt& v) {
    std::string s;
    if (is >> s) {
        try {
            std::ios_base::fmtflags flags = is.flags();
            int base = 10;
            if (flags & std::ios_base::hex) base = 16;
            else if (flags & std::ios_base::oct) base = 8;
            v = BigInt(s, base);
        } catch (...) {
            is.setstate(std::ios_base::failbit);
        }
    }
    return is;
}

} // namespace bignum
