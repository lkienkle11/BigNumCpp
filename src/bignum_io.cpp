#include "bignum/bignum_io.hpp"

#include <cstring>
#include <fstream>
#include <stdexcept>

namespace bignum {

namespace {

constexpr uint32_t kBigIntMagic = 0x42494E54;   // "BINT"
constexpr uint32_t kBigDecMagic = 0x42444543;   // "BDEC"

std::vector<std::string> read_all_lines(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Failed to open file for reading: " + path);
    }
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(ifs, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        lines.push_back(std::move(line));
    }
    return lines;
}

bool write_all_lines(const std::string& path, const std::vector<std::string>& lines) {
    std::ofstream ofs(path, std::ios::trunc);
    if (!ofs) return false;
    for (const auto& l : lines) {
        ofs << l << '\n';
    }
    return ofs.good();
}

} // namespace

bool BigNumIO::writeTextFile(const std::string& path, const BigInt& value, bool append) {
    std::ofstream ofs(path, append ? (std::ios::app) : (std::ios::trunc));
    if (!ofs) return false;
    ofs << value.toString() << '\n';
    return ofs.good();
}

bool BigNumIO::writeTextFile(const std::string& path, const BigDecimal& value, bool append) {
    std::ofstream ofs(path, append ? (std::ios::app) : (std::ios::trunc));
    if (!ofs) return false;
    ofs << value.toString() << '\n';
    return ofs.good();
}

BigInt BigNumIO::readBigIntTextFile(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Failed to open file: " + path);
    }
    BigInt v;
    if (!(ifs >> v)) {
        throw std::runtime_error("Failed to parse BigInt from file: " + path);
    }
    return v;
}

BigDecimal BigNumIO::readBigDecimalTextFile(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Failed to open file: " + path);
    }
    BigDecimal v;
    if (!(ifs >> v)) {
        throw std::runtime_error("Failed to parse BigDecimal from file: " + path);
    }
    return v;
}

bool BigNumIO::writeLines(const std::string& path, const std::vector<BigInt>& values, bool append) {
    std::ofstream ofs(path, append ? std::ios::app : std::ios::trunc);
    if (!ofs) return false;
    for (const auto& v : values) {
        ofs << v.toString() << '\n';
    }
    return ofs.good();
}

bool BigNumIO::writeLines(const std::string& path, const std::vector<BigDecimal>& values, bool append) {
    std::ofstream ofs(path, append ? std::ios::app : std::ios::trunc);
    if (!ofs) return false;
    for (const auto& v : values) {
        ofs << v.toString() << '\n';
    }
    return ofs.good();
}

std::vector<BigInt> BigNumIO::readBigIntLines(const std::string& path) {
    auto lines = read_all_lines(path);
    std::vector<BigInt> out;
    out.reserve(lines.size());
    for (const auto& l : lines) {
        if (!l.empty()) {
            out.emplace_back(l);
        }
    }
    return out;
}

std::vector<BigDecimal> BigNumIO::readBigDecimalLines(const std::string& path) {
    auto lines = read_all_lines(path);
    std::vector<BigDecimal> out;
    out.reserve(lines.size());
    for (const auto& l : lines) {
        if (!l.empty()) {
            out.emplace_back(l);
        }
    }
    return out;
}

bool BigNumIO::replaceLine(const std::string& path, size_t line_index, const BigInt& new_value) {
    auto lines = read_all_lines(path);
    if (line_index >= lines.size()) return false;
    lines[line_index] = new_value.toString();
    return write_all_lines(path, lines);
}

bool BigNumIO::replaceLine(const std::string& path, size_t line_index, const BigDecimal& new_value) {
    auto lines = read_all_lines(path);
    if (line_index >= lines.size()) return false;
    lines[line_index] = new_value.toString();
    return write_all_lines(path, lines);
}

std::vector<uint8_t> BigNumIO::serialize(const BigInt& value) {
    int64_t slen = value.signed_len_;
    size_t len = value.abs_len();
    std::vector<uint8_t> buf(sizeof(uint32_t) + sizeof(int64_t) + len * sizeof(uint64_t));
    size_t off = 0;
    std::memcpy(buf.data() + off, &kBigIntMagic, sizeof(kBigIntMagic));
    off += sizeof(kBigIntMagic);
    std::memcpy(buf.data() + off, &slen, sizeof(slen));
    off += sizeof(slen);
    if (len > 0) {
        std::memcpy(buf.data() + off, value.limbs(), len * sizeof(uint64_t));
    }
    return buf;
}

BigInt BigNumIO::deserializeBigInt(const uint8_t* data, size_t size) {
    constexpr size_t kHeader = sizeof(uint32_t) + sizeof(int64_t);
    if (!data || size < kHeader) {
        throw std::runtime_error("Corrupt BigInt binary buffer: header too short");
    }
    uint32_t magic = 0;
    int64_t slen = 0;
    std::memcpy(&magic, data, sizeof(magic));
    std::memcpy(&slen, data + sizeof(magic), sizeof(slen));
    if (magic != kBigIntMagic) {
        throw std::runtime_error("Invalid BigInt binary magic");
    }
    size_t len = static_cast<size_t>(slen < 0 ? -slen : slen);
    if (size != kHeader + len * sizeof(uint64_t)) {
        throw std::runtime_error("Corrupt BigInt binary buffer: size mismatch");
    }
    BigInt res;
    if (len > 0) {
        int sign = slen < 0 ? -1 : 1;
        if (len <= 16) {
            uint64_t aligned_buf[16];
            std::memcpy(aligned_buf, data + kHeader, len * sizeof(uint64_t));
            res.assign_limbs(sign, aligned_buf, len);
        } else {
            uint64_t* aligned_ptr = new uint64_t[len];
            std::memcpy(aligned_ptr, data + kHeader, len * sizeof(uint64_t));
            res.assign_owned_heap(sign, aligned_ptr, len, len);
        }
    }
    return res;
}

std::vector<uint8_t> BigNumIO::serialize(const BigDecimal& value) {
    auto int_bytes = serialize(value.unscaled_);
    std::vector<uint8_t> buf(sizeof(uint32_t) + sizeof(int64_t) + int_bytes.size());
    size_t off = 0;
    std::memcpy(buf.data() + off, &kBigDecMagic, sizeof(kBigDecMagic));
    off += sizeof(kBigDecMagic);
    std::memcpy(buf.data() + off, &value.scale_, sizeof(value.scale_));
    off += sizeof(value.scale_);
    std::memcpy(buf.data() + off, int_bytes.data(), int_bytes.size());
    return buf;
}

BigDecimal BigNumIO::deserializeBigDecimal(const uint8_t* data, size_t size) {
    constexpr size_t kHeader = sizeof(uint32_t) + sizeof(int64_t);
    if (!data || size < kHeader) {
        throw std::runtime_error("Corrupt BigDecimal binary buffer");
    }
    uint32_t magic = 0;
    int64_t scale = 0;
    std::memcpy(&magic, data, sizeof(magic));
    std::memcpy(&scale, data + sizeof(magic), sizeof(scale));
    if (magic != kBigDecMagic) {
        throw std::runtime_error("Invalid BigDecimal binary magic");
    }
    BigInt unscaled = deserializeBigInt(data + kHeader, size - kHeader);
    return BigDecimal(std::move(unscaled), scale);
}

bool BigNumIO::writeBinaryFile(const std::string& path, const BigInt& value) {
    auto bytes = serialize(value);
    std::ofstream ofs(path, std::ios::binary | std::ios::trunc);
    if (!ofs) return false;
    ofs.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    return ofs.good();
}

bool BigNumIO::writeBinaryFile(const std::string& path, const BigDecimal& value) {
    auto bytes = serialize(value);
    std::ofstream ofs(path, std::ios::binary | std::ios::trunc);
    if (!ofs) return false;
    ofs.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    return ofs.good();
}

BigInt BigNumIO::readBigIntBinaryFile(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary | std::ios::ate);
    if (!ifs) {
        throw std::runtime_error("Failed to open binary file: " + path);
    }
    std::streamsize sz = ifs.tellg();
    if (sz < 0) throw std::runtime_error("Failed to tell file size: " + path);
    std::vector<uint8_t> buf(static_cast<size_t>(sz));
    ifs.seekg(0, std::ios::beg);
    if (!ifs.read(reinterpret_cast<char*>(buf.data()), sz)) {
        throw std::runtime_error("Failed to read binary file: " + path);
    }
    return deserializeBigInt(buf.data(), buf.size());
}

BigDecimal BigNumIO::readBigDecimalBinaryFile(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary | std::ios::ate);
    if (!ifs) {
        throw std::runtime_error("Failed to open binary file: " + path);
    }
    std::streamsize sz = ifs.tellg();
    if (sz < 0) throw std::runtime_error("Failed to tell file size: " + path);
    std::vector<uint8_t> buf(static_cast<size_t>(sz));
    ifs.seekg(0, std::ios::beg);
    if (!ifs.read(reinterpret_cast<char*>(buf.data()), sz)) {
        throw std::runtime_error("Failed to read binary file: " + path);
    }
    return deserializeBigDecimal(buf.data(), buf.size());
}

bool BigNumIO::fprint(std::FILE* fp, const BigInt& value, const char* suffix) {
    if (!fp) return false;
    std::string s = value.toString();
    return std::fprintf(fp, "%s%s", s.c_str(), suffix ? suffix : "") >= 0;
}

bool BigNumIO::fprint(std::FILE* fp, const BigDecimal& value, const char* suffix) {
    if (!fp) return false;
    std::string s = value.toString();
    return std::fprintf(fp, "%s%s", s.c_str(), suffix ? suffix : "") >= 0;
}

size_t BigNumIO::formatToBuffer(char* buf, size_t cap, const BigInt& value) {
    std::string s = value.toString();
    if (buf && cap > 0) {
        size_t copy_len = std::min(cap - 1, s.size());
        std::memcpy(buf, s.data(), copy_len);
        buf[copy_len] = '\0';
    }
    return s.size();
}

size_t BigNumIO::formatToBuffer(char* buf, size_t cap, const BigDecimal& value) {
    std::string s = value.toString();
    if (buf && cap > 0) {
        size_t copy_len = std::min(cap - 1, s.size());
        std::memcpy(buf, s.data(), copy_len);
        buf[copy_len] = '\0';
    }
    return s.size();
}

} // namespace bignum
