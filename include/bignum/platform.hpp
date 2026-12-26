#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

#if __cplusplus >= 201703L
#define BIGNUM_NODISCARD [[nodiscard]]
#else
#define BIGNUM_NODISCARD
#endif

#if __cplusplus >= 202002L
#define BIGNUM_CONSTEXPR_DTOR constexpr
#define BIGNUM_CONSTEXPR_CXX20 constexpr
#else
#define BIGNUM_CONSTEXPR_DTOR
#define BIGNUM_CONSTEXPR_CXX20
#endif

#if defined(__GNUC__) || defined(__clang__)
#define BIGNUM_FORCE_INLINE __attribute__((always_inline)) inline
#define BIGNUM_LIKELY(x) __builtin_expect(!!(x), 1)
#define BIGNUM_UNLIKELY(x) __builtin_expect(!!(x), 0)
#elif defined(_MSC_VER)
#define BIGNUM_FORCE_INLINE __forceinline
#define BIGNUM_LIKELY(x) (x)
#define BIGNUM_UNLIKELY(x) (x)
#else
#define BIGNUM_FORCE_INLINE inline
#define BIGNUM_LIKELY(x) (x)
#define BIGNUM_UNLIKELY(x) (x)
#endif

#if defined(__SIZEOF_INT128__) && !defined(BIGNUM_NO_INT128)
#define BIGNUM_HAS_INT128 1
#else
#define BIGNUM_HAS_INT128 0
#endif

namespace bignum {

#if BIGNUM_HAS_INT128
__extension__ typedef __int128 int128_t;
__extension__ typedef unsigned __int128 uint128_t;
#endif

namespace detail {

BIGNUM_FORCE_INLINE int clz64(uint64_t x) noexcept {
    if (x == 0) return 64;
#if (defined(__GNUC__) || defined(__clang__)) && !defined(BIGNUM_NO_INT128)
    return __builtin_clzll(x);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
    unsigned long idx = 0;
    _BitScanReverse64(&idx, x);
    return static_cast<int>(63 - idx);
#elif defined(_MSC_VER)
    uint32_t hi = static_cast<uint32_t>(x >> 32);
    unsigned long idx = 0;
    if (hi != 0) {
        _BitScanReverse(&idx, hi);
        return static_cast<int>(31 - idx);
    }
    _BitScanReverse(&idx, static_cast<uint32_t>(x));
    return static_cast<int>(63 - idx);
#else
    int n = 0;
    if ((x >> 32) == 0) { n += 32; x <<= 32; }
    if ((x >> 48) == 0) { n += 16; x <<= 16; }
    if ((x >> 56) == 0) { n += 8;  x <<= 8;  }
    if ((x >> 60) == 0) { n += 4;  x <<= 4;  }
    if ((x >> 62) == 0) { n += 2;  x <<= 2;  }
    if ((x >> 63) == 0) { ++n; }
    return n;
#endif
}

BIGNUM_FORCE_INLINE int ctz64(uint64_t x) noexcept {
    if (x == 0) return 64;
#if (defined(__GNUC__) || defined(__clang__)) && !defined(BIGNUM_NO_INT128)
    return __builtin_ctzll(x);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
    unsigned long idx = 0;
    _BitScanForward64(&idx, x);
    return static_cast<int>(idx);
#elif defined(_MSC_VER)
    uint32_t lo = static_cast<uint32_t>(x);
    unsigned long idx = 0;
    if (lo != 0) {
        _BitScanForward(&idx, lo);
        return static_cast<int>(idx);
    }
    _BitScanForward(&idx, static_cast<uint32_t>(x >> 32));
    return static_cast<int>(32 + idx);
#else
    int n = 0;
    if ((x & 0xFFFFFFFFULL) == 0) { n += 32; x >>= 32; }
    if ((x & 0xFFFFULL) == 0)     { n += 16; x >>= 16; }
    if ((x & 0xFFULL) == 0)       { n += 8;  x >>= 8;  }
    if ((x & 0xFULL) == 0)        { n += 4;  x >>= 4;  }
    if ((x & 0x3ULL) == 0)        { n += 2;  x >>= 2;  }
    if ((x & 0x1ULL) == 0)        { ++n; }
    return n;
#endif
}

BIGNUM_FORCE_INLINE int popcount64(uint64_t x) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && !defined(BIGNUM_NO_INT128)
    return __builtin_popcountll(x);
#elif defined(_MSC_VER) && defined(_M_X64) && !defined(__ARM_ARCH)
    return static_cast<int>(__popcnt64(x));
#else
    x -= (x >> 1) & 0x5555555555555555ULL;
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return static_cast<int>((x * 0x0101010101010101ULL) >> 56);
#endif
}

BIGNUM_FORCE_INLINE uint64_t add_u64(uint64_t a, uint64_t b, uint64_t carry_in,
                                     uint64_t& carry_out) noexcept {
#if BIGNUM_HAS_INT128
    uint128_t s = static_cast<uint128_t>(a) + b + carry_in;
    carry_out = static_cast<uint64_t>(s >> 64);
    return static_cast<uint64_t>(s);
#else
    uint64_t s1 = a + b;
    uint64_t c1 = (s1 < a) ? 1ULL : 0ULL;
    uint64_t s2 = s1 + carry_in;
    uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
    carry_out = c1 + c2;
    return s2;
#endif
}

BIGNUM_FORCE_INLINE uint64_t mul_u64(uint64_t a, uint64_t b, uint64_t& hi) noexcept {
#if BIGNUM_HAS_INT128
    uint128_t p = static_cast<uint128_t>(a) * b;
    hi = static_cast<uint64_t>(p >> 64);
    return static_cast<uint64_t>(p);
#elif defined(_MSC_VER) && defined(_M_X64)
    return _umul128(a, b, &hi);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    hi = __umulh(a, b);
    return a * b;
#else
    const uint64_t alo = a & 0xFFFFFFFFULL;
    const uint64_t ahi = a >> 32;
    const uint64_t blo = b & 0xFFFFFFFFULL;
    const uint64_t bhi = b >> 32;

    const uint64_t p00 = alo * blo;
    const uint64_t p01 = alo * bhi;
    const uint64_t p10 = ahi * blo;
    const uint64_t p11 = ahi * bhi;

    const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + (p10 & 0xFFFFFFFFULL);
    hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    return (p00 & 0xFFFFFFFFULL) | (mid << 32);
#endif
}

BIGNUM_FORCE_INLINE uint64_t mul_add2_u64(uint64_t a, uint64_t b,
                                          uint64_t c1, uint64_t c2,
                                          uint64_t& hi) noexcept {
#if BIGNUM_HAS_INT128
    uint128_t cur = static_cast<uint128_t>(a) * b + c1 + c2;
    hi = static_cast<uint64_t>(cur >> 64);
    return static_cast<uint64_t>(cur);
#else
    uint64_t phi = 0;
    uint64_t plo = mul_u64(a, b, phi);
    uint64_t k1 = 0;
    plo = add_u64(plo, c1, 0ULL, k1);
    uint64_t k2 = 0;
    plo = add_u64(plo, c2, 0ULL, k2);
    hi = phi + k1 + k2;
    return plo;
#endif
}

// Requires hi < d and d != 0
BIGNUM_FORCE_INLINE uint64_t divmod_u128_u64(uint64_t hi, uint64_t lo,
                                             uint64_t d, uint64_t& rem) noexcept {
#if BIGNUM_HAS_INT128
    uint128_t num = (static_cast<uint128_t>(hi) << 64) | lo;
    rem = static_cast<uint64_t>(num % d);
    return static_cast<uint64_t>(num / d);
#elif defined(_MSC_VER) && defined(_M_X64) && (_MSC_VER >= 1920)
    return _udiv128(hi, lo, d, &rem);
#else
    if (hi == 0) {
        rem = lo % d;
        return lo / d;
    }
    const int s = clz64(d);
    const uint64_t d_norm = d << s;
    const uint64_t un32 = (s == 0) ? hi : ((hi << s) | (lo >> (64 - s)));
    const uint64_t un10 = lo << s;

    const uint64_t d1 = d_norm >> 32;
    const uint64_t d0 = d_norm & 0xFFFFFFFFULL;
    const uint64_t b = 1ULL << 32;

    const uint64_t un1 = un10 >> 32;
    const uint64_t un0 = un10 & 0xFFFFFFFFULL;

    uint64_t q1 = un32 / d1;
    uint64_t rhat = un32 - q1 * d1;
    while (q1 >= b || q1 * d0 > b * rhat + un1) {
        --q1;
        rhat += d1;
        if (rhat >= b) break;
    }
    const uint64_t un21 = un32 * b + un1 - q1 * d_norm;

    uint64_t q0 = un21 / d1;
    rhat = un21 - q0 * d1;
    while (q0 >= b || q0 * d0 > b * rhat + un0) {
        --q0;
        rhat += d1;
        if (rhat >= b) break;
    }
    rem = ((un21 * b + un0) - q0 * d_norm) >> s;
    return (q1 << 32) | q0;
#endif
}

inline std::string temp_dir_path() {
    const char* env = std::getenv("TMPDIR");
    if (!env || !env[0]) env = std::getenv("TEMP");
    if (!env || !env[0]) env = std::getenv("TMP");
#if defined(_WIN32)
    std::string base = (env && env[0]) ? std::string(env) : std::string(".");
    if (!base.empty() && base.back() != '\\' && base.back() != '/') base.push_back('\\');
#else
    std::string base = (env && env[0]) ? std::string(env) : std::string("/tmp");
    if (!base.empty() && base.back() != '/') base.push_back('/');
#endif
    return base;
}

} // namespace detail
} // namespace bignum
