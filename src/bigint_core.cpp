#include "bignum/bigint.hpp"

#include <algorithm>
#include <charconv>
#include <cstring>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <vector>

namespace bignum {

static_assert(sizeof(BigInt) == 24, "BigInt must remain 24 bytes");

namespace {

constexpr uint64_t kDecChunkBase = 10000000000000000000ULL; // 10^19
constexpr int kDecChunkDigits = 19;

int digit_val(char ch) noexcept {
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'a' && ch <= 'z') return ch - 'a' + 10;
    if (ch >= 'A' && ch <= 'Z') return ch - 'A' + 10;
    return -1;
}

void mul_add_scalar(std::vector<uint64_t>& limbs, uint64_t mul, uint64_t add) {
    unsigned __int128 carry = add;
    for (size_t i = 0; i < limbs.size(); ++i) {
        unsigned __int128 cur = static_cast<unsigned __int128>(limbs[i]) * mul + carry;
        limbs[i] = static_cast<uint64_t>(cur);
        carry = cur >> 64;
    }
    if (carry != 0) {
        limbs.push_back(static_cast<uint64_t>(carry));
    }
}

uint64_t divmod_scalar_inplace(std::vector<uint64_t>& limbs, uint64_t divisor) {
    unsigned __int128 rem = 0;
    for (size_t i = limbs.size(); i-- > 0;) {
        unsigned __int128 cur = (rem << 64) | limbs[i];
        limbs[i] = static_cast<uint64_t>(cur / divisor);
        rem = cur % divisor;
    }
    while (!limbs.empty() && limbs.back() == 0) {
        limbs.pop_back();
    }
    return static_cast<uint64_t>(rem);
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
    parse_decimal(std::string_view(s));
}

BigInt::BigInt(std::string_view sv) : signed_len_(0), storage_() {
    parse_decimal(sv);
}

BigInt::BigInt(const std::string& s) : signed_len_(0), storage_() {
    parse_decimal(std::string_view(s));
}

BigInt::BigInt(std::string_view sv, int base) : signed_len_(0), storage_() {
    parse_radix(sv, base);
}

BigInt& BigInt::operator=(const BigInt& other) {
    if (this != &other) {
        copy_from(other);
    }
    return *this;
}

BigInt& BigInt::operator=(BigInt&& other) noexcept {
    if (this != &other) {
        if (!is_inline()) {
            delete[] storage_.heap.ptr;
        }
        if (other.is_inline()) {
            signed_len_ = other.signed_len_;
            storage_.sso[0] = other.storage_.sso[0];
            storage_.sso[1] = other.storage_.sso[1];
        } else {
            signed_len_ = other.signed_len_;
            storage_.heap.ptr = other.storage_.heap.ptr;
            storage_.heap.cap = other.storage_.heap.cap;
        }
        other.signed_len_ = 0;
        other.storage_.sso[0] = 0;
        other.storage_.sso[1] = 0;
    }
    return *this;
}

BigInt& BigInt::operator=(const char* s) {
    if (!s) {
        throw std::invalid_argument("Null pointer assigned to BigInt");
    }
    parse_decimal(std::string_view(s));
    return *this;
}

BigInt& BigInt::operator=(std::string_view sv) {
    parse_decimal(sv);
    return *this;
}

BigInt& BigInt::operator=(const std::string& s) {
    parse_decimal(std::string_view(s));
    return *this;
}

void BigInt::parse_decimal(std::string_view sv) {
    if (sv.empty()) {
        throw std::invalid_argument("Empty string passed to BigInt");
    }
    size_t pos = 0;
    int sign = 1;
    while (pos < sv.size() && (sv[pos] == '-' || sv[pos] == '+')) {
        if (sv[pos] == '-') sign = -sign;
        ++pos;
    }
    if (pos >= sv.size()) {
        throw std::invalid_argument("Invalid BigInt string: no digits");
    }
    for (size_t i = pos; i < sv.size(); ++i) {
        if (sv[i] < '0' || sv[i] > '9') {
            throw std::invalid_argument("Invalid digit in BigInt decimal string");
        }
    }
    while (pos < sv.size() && sv[pos] == '0') {
        ++pos;
    }
    if (pos == sv.size()) {
        assign_limbs(1, nullptr, 0);
        return;
    }

    size_t digits = sv.size() - pos;
    if (digits <= 19) {
        uint64_t val = 0;
        for (size_t i = pos; i < sv.size(); ++i) {
            val = val * 10 + static_cast<uint64_t>(sv[i] - '0');
        }
        assign_limbs(sign, &val, 1);
        return;
    }

    std::vector<uint64_t> limbs;
    limbs.reserve((digits + 18) / 19);

    size_t first_len = digits % kDecChunkDigits;
    if (first_len == 0) first_len = kDecChunkDigits;

    uint64_t first_val = 0;
    for (size_t i = 0; i < first_len; ++i) {
        first_val = first_val * 10 + static_cast<uint64_t>(sv[pos + i] - '0');
    }
    if (first_val != 0) {
        limbs.push_back(first_val);
    }
    pos += first_len;

    while (pos < sv.size()) {
        uint64_t chunk = 0;
        for (int i = 0; i < kDecChunkDigits; ++i) {
            chunk = chunk * 10 + static_cast<uint64_t>(sv[pos + i] - '0');
        }
        mul_add_scalar(limbs, kDecChunkBase, chunk);
        pos += kDecChunkDigits;
    }
    assign_limbs(sign, limbs.data(), limbs.size());
}

void BigInt::parse_radix(std::string_view sv, int base) {
    if (base < 2 || base > 36) {
        throw std::invalid_argument("Radix must be in [2, 36]");
    }
    if (sv.empty()) {
        throw std::invalid_argument("Empty string passed to BigInt");
    }
    size_t pos = 0;
    int sign = 1;
    while (pos < sv.size() && (sv[pos] == '-' || sv[pos] == '+')) {
        if (sv[pos] == '-') sign = -sign;
        ++pos;
    }
    if (base == 16 && pos + 2 <= sv.size() && sv[pos] == '0' &&
        (sv[pos + 1] == 'x' || sv[pos + 1] == 'X')) {
        pos += 2;
    } else if (base == 2 && pos + 2 <= sv.size() && sv[pos] == '0' &&
               (sv[pos + 1] == 'b' || sv[pos + 1] == 'B')) {
        pos += 2;
    }
    if (pos >= sv.size()) {
        throw std::invalid_argument("Invalid BigInt radix string: no digits");
    }
    if (base == 10) {
        parse_decimal(sv);
        return;
    }

    std::vector<uint64_t> limbs;
    // Group digits into chunks fitting in uint64_t
    uint64_t max_mul = 1;
    int chunk_digits = 0;
    while (max_mul <= UINT64_MAX / static_cast<uint64_t>(base)) {
        max_mul *= static_cast<uint64_t>(base);
        ++chunk_digits;
    }

    uint64_t cur = 0;
    uint64_t cur_mul = 1;
    int count = 0;
    for (size_t i = pos; i < sv.size(); ++i) {
        int d = digit_val(sv[i]);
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

std::strong_ordering operator<=>(const BigInt& lhs, const BigInt& rhs) noexcept {
    int ls = lhs.sign();
    int rs = rhs.sign();
    if (ls != rs) {
        return ls <=> rs;
    }
    if (ls == 0) {
        return std::strong_ordering::equal;
    }
    int c = BigInt::cmp_magnitude(lhs.limbs(), lhs.abs_len(), rhs.limbs(), rhs.abs_len());
    if (c == 0) {
        return std::strong_ordering::equal;
    }
    if (ls > 0) {
        return c < 0 ? std::strong_ordering::less : std::strong_ordering::greater;
    }
    return c < 0 ? std::strong_ordering::greater : std::strong_ordering::less;
}

bool operator==(const BigInt& lhs, const BigInt& rhs) noexcept {
    if (lhs.signed_len_ != rhs.signed_len_) {
        return false;
    }
    size_t len = lhs.abs_len();
    if (len == 0) return true;
    const uint64_t* a = lhs.limbs();
    const uint64_t* b = rhs.limbs();
    for (size_t i = 0; i < len; ++i) {
        if (a[i] != b[i]) return false;
    }
    return true;
}

int64_t BigInt::toInt64() const noexcept {
    if (signed_len_ == 0) return 0;
    uint64_t lo = limbs()[0];
    if (signed_len_ < 0) {
        return static_cast<int64_t>(0ULL - lo);
    }
    return static_cast<int64_t>(lo);
}

uint64_t BigInt::toUInt64() const noexcept {
    if (signed_len_ == 0) return 0;
    uint64_t lo = limbs()[0];
    return signed_len_ < 0 ? (0ULL - lo) : lo;
}

#if defined(__SIZEOF_INT128__)
__int128 BigInt::toInt128() const noexcept {
    if (signed_len_ == 0) return 0;
    const uint64_t* p = limbs();
    unsigned __int128 mag = p[0];
    if (abs_len() >= 2) {
        mag |= (static_cast<unsigned __int128>(p[1]) << 64);
    }
    return signed_len_ < 0 ? static_cast<__int128>(0 - mag) : static_cast<__int128>(mag);
}

unsigned __int128 BigInt::toUInt128() const noexcept {
    if (signed_len_ == 0) return 0;
    const uint64_t* p = limbs();
    unsigned __int128 mag = p[0];
    if (abs_len() >= 2) {
        mag |= (static_cast<unsigned __int128>(p[1]) << 64);
    }
    return signed_len_ < 0 ? (0 - mag) : mag;
}
#endif

double BigInt::toDouble() const noexcept {
    if (signed_len_ == 0) return 0.0;
    size_t len = abs_len();
    const uint64_t* p = limbs();
    double res = 0.0;
    constexpr double kTwoPow64 = 18446744073709551616.0;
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
    constexpr long double kTwoPow64 = 18446744073709551616.0L;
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

    // Fast path for binary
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

    // Fast path for hexadecimal
    if (base == 16) {
        static constexpr char kHex[] = "0123456789abcdef";
        std::string out;
        out.reserve(len * 16 + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        char buf[16];
        auto [ptr, ec] = std::to_chars(buf, buf + 16, p[len - 1], 16);
        out.append(buf, ptr);
        for (size_t i = len - 1; i-- > 0;) {
            uint64_t v = p[i];
            for (int shift = 60; shift >= 0; shift -= 4) {
                out.push_back(kHex[(v >> shift) & 0xFULL]);
            }
        }
        return out;
    }

    // Fast path for 1-limb decimal
    if (base == 10 && len == 1) {
        char buf[32];
        char* start = buf;
        if (neg) *start++ = '-';
        auto [ptr, ec] = std::to_chars(start, buf + sizeof(buf), p[0]);
        return std::string(buf, ptr);
    }

    std::vector<uint64_t> tmp(p, p + len);

    if (base == 10) {
        std::vector<uint64_t> chunks;
        chunks.reserve(len + 1);
        while (!tmp.empty()) {
            chunks.push_back(divmod_scalar_inplace(tmp, kDecChunkBase));
        }
        std::string out;
        out.reserve(chunks.size() * kDecChunkDigits + (neg ? 1 : 0));
        if (neg) out.push_back('-');
        char buf[24];
        auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), chunks.back());
        out.append(buf, ptr);
        for (size_t i = chunks.size() - 1; i-- > 0;) {
            auto [p2, ec2] = std::to_chars(buf, buf + sizeof(buf), chunks[i]);
            size_t dlen = static_cast<size_t>(p2 - buf);
            out.append(kDecChunkDigits - dlen, '0');
            out.append(buf, dlen);
        }
        return out;
    }

    static constexpr char kDigits[] = "0123456789abcdefghijklmnopqrstuvwxyz";
    std::string rev;
    while (!tmp.empty()) {
        uint64_t r = divmod_scalar_inplace(tmp, static_cast<uint64_t>(base));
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

BigInt BigInt::abs() const {
    BigInt res = *this;
    if (res.signed_len_ < 0) {
        res.signed_len_ = -res.signed_len_;
    }
    return res;
}

BigInt BigInt::operator-() const {
    BigInt res = *this;
    res.signed_len_ = -res.signed_len_;
    return res;
}

BigInt& BigInt::operator++() {
    *this += 1;
    return *this;
}

BigInt BigInt::operator++(int) {
    BigInt old = *this;
    *this += 1;
    return old;
}

BigInt& BigInt::operator--() {
    *this -= 1;
    return *this;
}

BigInt BigInt::operator--(int) {
    BigInt old = *this;
    *this -= 1;
    return old;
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
        for (char& ch : s) {
            if (ch >= 'a' && ch <= 'f') ch = static_cast<char>(ch - 'a' + 'A');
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
            v = BigInt(std::string_view(s), base);
        } catch (...) {
            is.setstate(std::ios_base::failbit);
        }
    }
    return is;
}

} // namespace bignum
