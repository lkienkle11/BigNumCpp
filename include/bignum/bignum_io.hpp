#pragma once

#include "bignum/bigdecimal.hpp"
#include "bignum/bigint.hpp"

#include <cstdio>
#include <string>
#include <string_view>
#include <vector>

namespace bignum {

// High-speed buffered text & compact binary file/buffer I/O for BigInt & BigDecimal
struct BigNumIO {
    // Text file operations
    static bool writeTextFile(const std::string& path, const BigInt& value, bool append = false);
    static bool writeTextFile(const std::string& path, const BigDecimal& value, bool append = false);
    static BigInt readBigIntTextFile(const std::string& path);
    static BigDecimal readBigDecimalTextFile(const std::string& path);

    // Line-based batch & edit operations (fast buffered read/write/replace/append)
    static bool writeLines(const std::string& path, const std::vector<BigInt>& values, bool append = false);
    static bool writeLines(const std::string& path, const std::vector<BigDecimal>& values, bool append = false);
    static std::vector<BigInt> readBigIntLines(const std::string& path);
    static std::vector<BigDecimal> readBigDecimalLines(const std::string& path);
    static bool replaceLine(const std::string& path, size_t line_index, const BigInt& new_value);
    static bool replaceLine(const std::string& path, size_t line_index, const BigDecimal& new_value);

    // Compact native binary format (raw 64-bit limbs, zero decimal conversion overhead)
    static bool writeBinaryFile(const std::string& path, const BigInt& value);
    static bool writeBinaryFile(const std::string& path, const BigDecimal& value);
    static BigInt readBigIntBinaryFile(const std::string& path);
    static BigDecimal readBigDecimalBinaryFile(const std::string& path);

    // Memory buffer serialization (for sockets, mmap, IPC)
    static std::vector<uint8_t> serialize(const BigInt& value);
    static BigInt deserializeBigInt(const uint8_t* data, size_t size);
    static std::vector<uint8_t> serialize(const BigDecimal& value);
    static BigDecimal deserializeBigDecimal(const uint8_t* data, size_t size);

    // C FILE* compatibility
    static bool fprint(std::FILE* fp, const BigInt& value, const char* suffix = "");
    static bool fprint(std::FILE* fp, const BigDecimal& value, const char* suffix = "");
    static size_t formatToBuffer(char* buf, size_t cap, const BigInt& value);
    static size_t formatToBuffer(char* buf, size_t cap, const BigDecimal& value);
};

} // namespace bignum
