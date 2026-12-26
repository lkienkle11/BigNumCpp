#pragma once

#include <algorithm>
#include <compare>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct bigint {
    static constexpr int base = 1000000000;
    static constexpr int base_digits = 9;

    std::vector<int> a;
    int sign;

    bigint() : sign(1) {}

    bigint(int v) { *this = static_cast<long long>(v); }
    bigint(unsigned int v) { *this = static_cast<unsigned long long>(v); }
    bigint(long v) { *this = static_cast<long long>(v); }
    bigint(unsigned long v) { *this = static_cast<unsigned long long>(v); }
    bigint(long long v) { *this = v; }
    bigint(unsigned long long v) { *this = v; }
    bigint(const char *s) { read(s ? std::string(s) : std::string()); }
    bigint(const std::string &s) { read(s); }

    bigint &operator=(const bigint &v) = default;
    bigint(const bigint &) = default;
    bigint(bigint &&) noexcept = default;
    bigint &operator=(bigint &&) noexcept = default;

    bigint &operator=(int v) { return *this = static_cast<long long>(v); }
    bigint &operator=(unsigned int v) { return *this = static_cast<unsigned long long>(v); }
    bigint &operator=(long v) { return *this = static_cast<long long>(v); }
    bigint &operator=(unsigned long v) { return *this = static_cast<unsigned long long>(v); }

    bigint &operator=(long long v) {
        a.clear();
        sign = 1;
        unsigned long long uv;
        if (v < 0) {
            sign = -1;
            uv = 0ULL - static_cast<unsigned long long>(v);
        } else {
            uv = static_cast<unsigned long long>(v);
        }
        for (; uv > 0; uv /= base)
            a.push_back(static_cast<int>(uv % base));
        return *this;
    }

    bigint &operator=(unsigned long long v) {
        a.clear();
        sign = 1;
        for (; v > 0; v /= base)
            a.push_back(static_cast<int>(v % base));
        return *this;
    }

    bigint &operator=(const std::string &s) {
        read(s);
        return *this;
    }

    bigint &operator=(const char *s) {
        read(s ? std::string(s) : std::string());
        return *this;
    }

    // Unary & increment/decrement
    bigint operator+() const { return *this; }

    bigint operator-() const {
        bigint res = *this;
        if (!res.isZero())
            res.sign = -sign;
        return res;
    }

    bigint &operator++() {
        *this += 1;
        return *this;
    }

    bigint operator++(int) {
        bigint old = *this;
        *this += 1;
        return old;
    }

    bigint &operator--() {
        *this -= 1;
        return *this;
    }

    bigint operator--(int) {
        bigint old = *this;
        *this -= 1;
        return old;
    }

    explicit operator bool() const { return !isZero(); }
    explicit operator long long() const { return longValue(); }
    explicit operator double() const { return doubleValue(); }
    explicit operator std::string() const { return toString(); }

    // Binary arithmetic (friend for full symmetry: 5 + a, a + 5, "123" + a)
    friend bigint operator+(const bigint &lhs, const bigint &rhs) {
        if (lhs.sign == rhs.sign) {
            bigint res = rhs;
            for (int i = 0, carry = 0;
                 i < static_cast<int>(std::max(lhs.a.size(), rhs.a.size())) || carry; ++i) {
                if (i == static_cast<int>(res.a.size()))
                    res.a.push_back(0);
                res.a[i] += carry + (i < static_cast<int>(lhs.a.size()) ? lhs.a[i] : 0);
                carry = res.a[i] >= base;
                if (carry)
                    res.a[i] -= base;
            }
            return res;
        }
        return lhs - (-rhs);
    }

    friend bigint operator-(const bigint &lhs, const bigint &rhs) {
        if (lhs.sign == rhs.sign) {
            if (lhs.abs() >= rhs.abs()) {
                bigint res = lhs;
                for (int i = 0, carry = 0;
                     i < static_cast<int>(rhs.a.size()) || carry; ++i) {
                    res.a[i] -= carry + (i < static_cast<int>(rhs.a.size()) ? rhs.a[i] : 0);
                    carry = res.a[i] < 0;
                    if (carry)
                        res.a[i] += base;
                }
                res.trim();
                return res;
            }
            return -(rhs - lhs);
        }
        return lhs + (-rhs);
    }

    bigint &operator*=(long long v) {
        if (v == 0 || isZero()) {
            a.clear();
            sign = 1;
            return *this;
        }
        if (std::llabs(v) >= base && v != std::numeric_limits<long long>::min()) {
            *this = *this * bigint(v);
            return *this;
        }
        unsigned long long uv;
        if (v < 0) {
            sign = -sign;
            uv = 0ULL - static_cast<unsigned long long>(v);
        } else {
            uv = static_cast<unsigned long long>(v);
        }
        if (uv >= static_cast<unsigned long long>(base)) {
            *this = *this * bigint(uv);
            return *this;
        }
        unsigned long long carry = 0;
        for (int i = 0; i < static_cast<int>(a.size()) || carry; ++i) {
            if (i == static_cast<int>(a.size()))
                a.push_back(0);
            unsigned long long cur = static_cast<unsigned long long>(a[i]) * uv + carry;
            carry = cur / base;
            a[i] = static_cast<int>(cur % base);
        }
        trim();
        return *this;
    }

    friend bigint operator*(const bigint &lhs, int v) {
        bigint res = lhs;
        res *= static_cast<long long>(v);
        return res;
    }

    friend bigint operator*(int v, const bigint &rhs) {
        return rhs * v;
    }

    friend bigint operator*(const bigint &lhs, long long v) {
        bigint res = lhs;
        res *= v;
        return res;
    }

    friend bigint operator*(long long v, const bigint &rhs) {
        return rhs * v;
    }

    friend std::pair<bigint, bigint> divmod(const bigint &a1, const bigint &b1) {
        if (b1.isZero())
            throw std::domain_error("bigint division by zero");
        if (a1.isZero())
            return {bigint(0), bigint(0)};

        int norm = base / (b1.a.back() + 1);
        bigint a = a1.abs() * norm;
        bigint b = b1.abs() * norm;
        bigint q, r;
        q.a.resize(a.a.size());

        for (int i = static_cast<int>(a.a.size()) - 1; i >= 0; i--) {
            r *= base;
            r += a.a[i];
            int s1 = r.a.size() <= b.a.size() ? 0 : r.a[b.a.size()];
            int s2 = r.a.size() <= b.a.size() - 1 ? 0 : r.a[b.a.size() - 1];
            int d = static_cast<int>((static_cast<long long>(base) * s1 + s2) / b.a.back());
            r -= b * d;
            while (r < 0)
                r += b, --d;
            q.a[i] = d;
        }

        q.sign = a1.sign * b1.sign;
        r.sign = a1.sign;
        q.trim();
        r.trim();
        return std::make_pair(q, r / norm);
    }

    friend bigint operator/(const bigint &lhs, const bigint &rhs) {
        return divmod(lhs, rhs).first;
    }

    friend bigint operator%(const bigint &lhs, const bigint &rhs) {
        return divmod(lhs, rhs).second;
    }

    bigint &operator/=(int v) {
        if (v == 0)
            throw std::domain_error("bigint division by zero");
        if (v == std::numeric_limits<int>::min()) {
            *this = *this / bigint(v);
            return *this;
        }
        if (v < 0) {
            sign = -sign;
            v = -v;
        }
        for (int i = static_cast<int>(a.size()) - 1, rem = 0; i >= 0; --i) {
            long long cur = a[i] + rem * static_cast<long long>(base);
            a[i] = static_cast<int>(cur / v);
            rem = static_cast<int>(cur % v);
        }
        trim();
        return *this;
    }

    friend bigint operator/(const bigint &lhs, int v) {
        bigint res = lhs;
        res /= v;
        return res;
    }

    friend int operator%(const bigint &lhs, int v) {
        if (v == 0)
            throw std::domain_error("bigint modulo by zero");
        if (v == std::numeric_limits<int>::min())
            return static_cast<int>((lhs % bigint(v)).longValue());
        if (v < 0)
            v = -v;
        int m = 0;
        for (int i = static_cast<int>(lhs.a.size()) - 1; i >= 0; --i)
            m = static_cast<int>((lhs.a[i] + m * static_cast<long long>(base)) % v);
        return m * lhs.sign;
    }

    bigint &operator+=(const bigint &v) {
        *this = *this + v;
        return *this;
    }
    bigint &operator-=(const bigint &v) {
        *this = *this - v;
        return *this;
    }
    bigint &operator*=(const bigint &v) {
        *this = *this * v;
        return *this;
    }
    bigint &operator/=(const bigint &v) {
        *this = *this / v;
        return *this;
    }
    bigint &operator%=(const bigint &v) {
        *this = *this % v;
        return *this;
    }

    // Three-way & relational comparisons
    friend std::strong_ordering operator<=>(const bigint &lhs, const bigint &rhs) {
        if (lhs.sign != rhs.sign)
            return lhs.sign <=> rhs.sign;
        if (lhs.a.size() != rhs.a.size())
            return (lhs.a.size() * lhs.sign) <=> (rhs.a.size() * rhs.sign);
        for (int i = static_cast<int>(lhs.a.size()) - 1; i >= 0; --i) {
            if (lhs.a[i] != rhs.a[i])
                return (lhs.a[i] * lhs.sign) <=> (rhs.a[i] * rhs.sign);
        }
        return std::strong_ordering::equal;
    }

    friend bool operator==(const bigint &lhs, const bigint &rhs) {
        return lhs.sign == rhs.sign && lhs.a == rhs.a;
    }

    void trim() {
        while (!a.empty() && !a.back())
            a.pop_back();
        if (a.empty())
            sign = 1;
    }

    bool isZero() const { return a.empty() || (a.size() == 1 && !a[0]); }

    bigint abs() const {
        bigint res = *this;
        res.sign = 1;
        return res;
    }

    long long longValue() const {
        unsigned long long res = 0;
        for (int i = static_cast<int>(a.size()) - 1; i >= 0; i--)
            res = res * base + static_cast<unsigned long long>(a[i]);
        return sign < 0 ? -static_cast<long long>(res) : static_cast<long long>(res);
    }

    double doubleValue() const {
        double res = 0.0;
        for (int i = static_cast<int>(a.size()) - 1; i >= 0; --i)
            res = res * base + a[i];
        return sign < 0 ? -res : res;
    }

    std::string toString() const {
        std::ostringstream oss;
        oss << *this;
        return oss.str();
    }

    static bool isValidString(const std::string &s) {
        if (s.empty())
            return false;
        size_t pos = 0;
        while (pos < s.size() && (s[pos] == '-' || s[pos] == '+'))
            ++pos;
        if (pos >= s.size())
            return false;
        for (; pos < s.size(); ++pos) {
            if (s[pos] < '0' || s[pos] > '9')
                return false;
        }
        return true;
    }

    void read(const std::string &s) {
        if (!isValidString(s))
            throw std::invalid_argument("Invalid bigint string: \"" + s + "\"");
        sign = 1;
        a.clear();
        int pos = 0;
        while (pos < static_cast<int>(s.size()) && (s[pos] == '-' || s[pos] == '+')) {
            if (s[pos] == '-')
                sign = -sign;
            ++pos;
        }
        for (int i = static_cast<int>(s.size()) - 1; i >= pos; i -= base_digits) {
            int x = 0;
            for (int j = std::max(pos, i - base_digits + 1); j <= i; j++)
                x = x * 10 + (s[j] - '0');
            a.push_back(x);
        }
        trim();
    }

    friend std::istream &operator>>(std::istream &stream, bigint &v) {
        std::string s;
        if (stream >> s)
            v.read(s);
        return stream;
    }

    friend std::ostream &operator<<(std::ostream &stream, const bigint &v) {
        if (v.sign == -1 && !v.isZero())
            stream << '-';
        stream << (v.a.empty() ? 0 : v.a.back());
        char old_fill = stream.fill('0');
        for (int i = static_cast<int>(v.a.size()) - 2; i >= 0; --i)
            stream << std::setw(base_digits) << v.a[i];
        stream.fill(old_fill);
        return stream;
    }

    // Mathematical helpers (API inspired by code 2 & 3, implemented on code 1)
    friend bigint gcd(bigint a, bigint b) {
        a = a.abs();
        b = b.abs();
        while (!b.isZero()) {
            bigint r = a % b;
            a = std::move(b);
            b = std::move(r);
        }
        return a;
    }

    friend bigint lcm(const bigint &a, const bigint &b) {
        if (a.isZero() || b.isZero())
            return bigint(0);
        return (a / gcd(a, b)) * b;
    }

    friend bigint abs(const bigint &v) { return v.abs(); }
    friend const bigint &big_max(const bigint &x, const bigint &y) { return (x < y) ? y : x; }
    friend const bigint &big_min(const bigint &x, const bigint &y) { return (y < x) ? y : x; }

    friend bigint pow(bigint base_val, bigint exp_val) {
        if (exp_val.sign == -1)
            throw std::invalid_argument("Negative exponent in bigint::pow");
        bigint res(1);
        while (!exp_val.isZero()) {
            if (exp_val.a[0] & 1)
                res *= base_val;
            base_val *= base_val;
            exp_val /= 2;
        }
        return res;
    }

    friend bigint powMod(bigint base_val, bigint exp_val, const bigint &mod_val) {
        if (mod_val <= 0)
            throw std::invalid_argument("Modulus must be positive in powMod");
        if (exp_val.sign == -1)
            throw std::invalid_argument("Negative exponent in powMod");
        base_val %= mod_val;
        if (base_val.sign == -1)
            base_val += mod_val;
        bigint res = bigint(1) % mod_val;
        while (!exp_val.isZero()) {
            if (exp_val.a[0] & 1)
                res = (res * base_val) % mod_val;
            base_val = (base_val * base_val) % mod_val;
            exp_val /= 2;
        }
        return res;
    }

    friend bigint sqrt(const bigint &n) {
        if (n.sign == -1)
            throw std::domain_error("sqrt of negative bigint");
        if (n.isZero())
            return bigint(0);
        bigint x = n;
        bigint y = (x + 1) / 2;
        while (y < x) {
            x = y;
            y = (x + n / x) / 2;
        }
        return x;
    }

    friend int log10(const bigint &n) {
        if (n <= 0)
            throw std::domain_error("log10 of non-positive bigint");
        int digits = (static_cast<int>(n.a.size()) - 1) * base_digits;
        for (int x = n.a.back(); x > 0; x /= 10)
            ++digits;
        return digits - 1;
    }

    friend int log2(bigint n) {
        if (n <= 0)
            throw std::domain_error("log2 of non-positive bigint");
        int bits = -1;
        while (!n.isZero()) {
            n /= 2;
            ++bits;
        }
        return bits;
    }

    friend bigint logwithbase(const bigint &val, const bigint &b) {
        if (val <= 0 || b <= 1)
            throw std::domain_error("Invalid arguments to logwithbase");
        int k = 0;
        bigint cur = 1;
        while (cur * b <= val) {
            cur *= b;
            ++k;
        }
        return bigint(k);
    }

    friend bigint antilog2(const bigint &x) { return pow(bigint(2), x); }
    friend bigint antilog10(const bigint &x) { return pow(bigint(10), x); }

    friend bigint fact(long long n) {
        if (n < 0)
            throw std::domain_error("Factorial of negative integer");
        bigint res(1);
        for (long long i = 2; i <= n; ++i)
            res *= i;
        return res;
    }

    friend bigint fact(const bigint &n) {
        if (n.sign == -1)
            throw std::domain_error("Factorial of negative integer");
        bigint res(1);
        for (bigint i(2); i <= n; ++i)
            res *= i;
        return res;
    }

    friend bigint reverse(const bigint &n) {
        std::string s = n.abs().toString();
        std::reverse(s.begin(), s.end());
        bigint res(s);
        return n.sign == -1 ? -res : res;
    }

    friend bool isPalindrome(const bigint &n) {
        std::string s = n.abs().toString();
        return std::equal(s.begin(), s.begin() + s.size() / 2, s.rbegin());
    }

    friend bool isPrime(const bigint &n) {
        if (n < 2)
            return false;
        static constexpr int small_primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
        for (int p : small_primes) {
            if (n == p)
                return true;
            if (n % p == 0)
                return false;
        }
        bigint d = n - 1;
        int s = 0;
        while ((d.a[0] & 1) == 0) {
            d /= 2;
            ++s;
        }
        for (int a_base : small_primes) {
            if (bigint(a_base) >= n)
                break;
            bigint x = powMod(bigint(a_base), d, n);
            if (x == 1 || x == n - 1)
                continue;
            bool composite = true;
            for (int r = 1; r < s; ++r) {
                x = (x * x) % n;
                if (x == n - 1) {
                    composite = false;
                    break;
                }
            }
            if (composite)
                return false;
        }
        return true;
    }

    // Karatsuba multiplication
    static std::vector<int> convert_base(const std::vector<int> &a, int old_digits, int new_digits) {
        std::vector<long long> p(std::max(old_digits, new_digits) + 1);
        p[0] = 1;
        for (int i = 1; i < static_cast<int>(p.size()); i++)
            p[i] = p[i - 1] * 10;
        std::vector<int> res;
        long long cur = 0;
        int cur_digits = 0;
        for (int i = 0; i < static_cast<int>(a.size()); i++) {
            cur += a[i] * p[cur_digits];
            cur_digits += old_digits;
            while (cur_digits >= new_digits) {
                res.push_back(static_cast<int>(cur % p[new_digits]));
                cur /= p[new_digits];
                cur_digits -= new_digits;
            }
        }
        res.push_back(static_cast<int>(cur));
        while (!res.empty() && !res.back())
            res.pop_back();
        return res;
    }

    using vll = std::vector<long long>;

    static vll karatsubaMultiply(const vll &a, const vll &b) {
        int n = static_cast<int>(a.size());
        vll res(n + n);
        if (n <= 32) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    res[i + j] += a[i] * b[j];
            return res;
        }

        int k = n >> 1;
        vll a1(a.begin(), a.begin() + k);
        vll a2(a.begin() + k, a.end());
        vll b1(b.begin(), b.begin() + k);
        vll b2(b.begin() + k, b.end());

        vll a1b1 = karatsubaMultiply(a1, b1);
        vll a2b2 = karatsubaMultiply(a2, b2);

        for (int i = 0; i < k; i++)
            a2[i] += a1[i];
        for (int i = 0; i < k; i++)
            b2[i] += b1[i];

        vll r = karatsubaMultiply(a2, b2);
        for (int i = 0; i < static_cast<int>(a1b1.size()); i++)
            r[i] -= a1b1[i];
        for (int i = 0; i < static_cast<int>(a2b2.size()); i++)
            r[i] -= a2b2[i];

        for (int i = 0; i < static_cast<int>(r.size()); i++)
            res[i + k] += r[i];
        for (int i = 0; i < static_cast<int>(a1b1.size()); i++)
            res[i] += a1b1[i];
        for (int i = 0; i < static_cast<int>(a2b2.size()); i++)
            res[i + n] += a2b2[i];
        return res;
    }

    friend bigint operator*(const bigint &lhs, const bigint &rhs) {
        if (lhs.isZero() || rhs.isZero())
            return bigint(0);
        std::vector<int> a6 = convert_base(lhs.a, base_digits, 6);
        std::vector<int> b6 = convert_base(rhs.a, base_digits, 6);
        vll a(a6.begin(), a6.end());
        vll b(b6.begin(), b6.end());
        while (a.size() < b.size())
            a.push_back(0);
        while (b.size() < a.size())
            b.push_back(0);
        while (a.size() & (a.size() - 1))
            a.push_back(0), b.push_back(0);
        vll c = karatsubaMultiply(a, b);
        bigint res;
        res.sign = lhs.sign * rhs.sign;
        long long carry = 0;
        for (int i = 0; i < static_cast<int>(c.size()) || carry; i++) {
            long long cur = (i < static_cast<int>(c.size()) ? c[i] : 0) + carry;
            res.a.push_back(static_cast<int>(cur % 1000000));
            carry = cur / 1000000;
        }
        res.a = convert_base(res.a, 6, base_digits);
        res.trim();
        return res;
    }
};

inline std::string to_string(const bigint &v) { return v.toString(); }
bigint fact(long long n);

namespace std {
template <>
struct hash<bigint> {
    size_t operator()(const bigint &v) const noexcept {
        size_t h = std::hash<int>{}(v.sign);
        for (int x : v.a)
            h ^= std::hash<int>{}(x) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

template <>
class numeric_limits<bigint> {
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
    static constexpr int radix = 10;
    static bigint min() noexcept { return bigint(0); }
    static bigint max() noexcept { return bigint(0); }
    static bigint lowest() noexcept { return bigint(0); }
};
} // namespace std
