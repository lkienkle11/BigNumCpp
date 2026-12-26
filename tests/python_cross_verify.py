#!/usr/bin/env python3
"""
Independent cross-verification of C++ bignum (BigInt & BigDecimal) against
Python's arbitrary-precision int and decimal.Decimal (with 140-digit precision).
Covers 10,900+ distinct scenarios across string parsing (valid + error cases),
BigInt arithmetic/bitwise/roots, BigDecimal arithmetic/rounding/remainder,
and all BigInt + BigDecimal math functions (trig, inverse-trig, hyperbolic,
inverse-hyperbolic, exp/log, roots, hypot, pow).
"""

import math
import os
import platform
import random
import shutil
import subprocess
import sys
import tempfile
import time
from decimal import Decimal, ROUND_CEILING, ROUND_DOWN, ROUND_FLOOR, ROUND_HALF_EVEN, getcontext

getcontext().prec = 140


def py_pi_140() -> Decimal:
    # Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)
    def atan_inv(q: int) -> Decimal:
        q2 = Decimal(q * q)
        term = Decimal(1) / Decimal(q)
        s = term
        k = 1
        sign = -1
        while term != 0:
            term /= q2
            addend = term / Decimal(2 * k + 1)
            if abs(addend) < Decimal("1e-136"):
                break
            s += sign * addend
            sign = -sign
            k += 1
        return s

    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


PI_140 = py_pi_140()
HALF_PI_140 = PI_140 / Decimal(2)
TWO_PI_140 = Decimal(2) * PI_140
LN2_140 = Decimal(2).ln()


def py_sin_cos(x: Decimal):
    k = (x / TWO_PI_140).to_integral_value(rounding=ROUND_HALF_EVEN)
    r = x - k * TWO_PI_140
    q = int((r / HALF_PI_140).to_integral_value(rounding=ROUND_HALF_EVEN))
    r2 = r - Decimal(q) * HALF_PI_140

    u2 = r2 * r2
    s_term = r2
    s_sum = s_term
    kk = 1
    while abs(s_term) >= Decimal("1e-132"):
        s_term = -s_term * u2 / Decimal((2 * kk) * (2 * kk + 1))
        s_sum += s_term
        kk += 1

    c_term = Decimal(1)
    c_sum = c_term
    kk = 1
    while abs(c_term) >= Decimal("1e-132"):
        c_term = -c_term * u2 / Decimal((2 * kk - 1) * (2 * kk))
        c_sum += c_term
        kk += 1

    quad = q % 4
    if quad == 0:
        return s_sum, c_sum
    if quad == 1:
        return c_sum, -s_sum
    if quad == 2:
        return -s_sum, -c_sum
    return -c_sum, s_sum


def py_atan(x: Decimal) -> Decimal:
    if x == 0:
        return Decimal(0)
    if x < 0:
        return -py_atan(-x)
    if x > 1:
        return HALF_PI_140 - py_atan(Decimal(1) / x)
    # 3 argument halvings so u <= tan(pi/32) < 0.1
    u = x
    for _ in range(3):
        u = u / (Decimal(1) + (Decimal(1) + u * u).sqrt())
    u2 = u * u
    term = u
    s = term
    k = 1
    while abs(term) >= Decimal("1e-134"):
        term = -term * u2
        s += term / Decimal(2 * k + 1)
        k += 1
    return Decimal(8) * s


def py_asin(x: Decimal) -> Decimal:
    if x == 1:
        return HALF_PI_140
    if x == -1:
        return -HALF_PI_140
    return py_atan(x / (Decimal(1) - x * x).sqrt())


def py_acos(x: Decimal) -> Decimal:
    return HALF_PI_140 - py_asin(x)


def py_atan2(y: Decimal, x: Decimal) -> Decimal:
    if x > 0:
        return py_atan(y / x)
    if x < 0:
        if y >= 0:
            return py_atan(y / x) + PI_140
        return py_atan(y / x) - PI_140
    if y > 0:
        return HALF_PI_140
    if y < 0:
        return -HALF_PI_140
    return Decimal(0)


def py_cbrt(x: Decimal) -> Decimal:
    if x == 0:
        return Decimal(0)
    if x < 0:
        return -py_cbrt(-x)
    return (x.ln() / Decimal(3)).exp()


def py_int_sqrt(n: int) -> int:
    return math.isqrt(n)


def py_int_cbrt(n: int) -> int:
    if n < 0:
        return -py_int_cbrt(-n)
    if n == 0:
        return 0
    lo, hi = 1, 1 << ((n.bit_length() + 2) // 3 + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid * mid * mid <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


ORACLE_CPP = r"""
#include "bigint.hpp"
#include <iostream>
#include <string>

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::string cmd;
    while (std::cin >> cmd) {
        if (cmd == "PARSE_INT") {
            std::string s;
            int base;
            std::cin >> s >> base;
            BigInt v(s, base);
            std::cout << v.toString(10) << "\n";
        } else if (cmd == "PARSE_INT_ERR") {
            std::string s;
            int base;
            std::cin >> s >> base;
            bool threw = false;
            try {
                BigInt v(s, base);
                (void)v;
            } catch (const std::exception&) {
                threw = true;
            }
            std::cout << (threw ? "ERR" : "OK") << "\n";
        } else if (cmd == "PARSE_DEC") {
            std::string s;
            std::cin >> s;
            BigDecimal v(s);
            std::cout << v.toPlainString() << "\n";
        } else if (cmd == "PARSE_DEC_ERR") {
            std::string s;
            std::cin >> s;
            bool threw = false;
            try {
                BigDecimal v(s);
                (void)v;
            } catch (const std::exception&) {
                threw = true;
            }
            std::cout << (threw ? "ERR" : "OK") << "\n";
        } else if (cmd == "INT_OPS") {
            std::string sa, sb;
            std::cin >> sa >> sb;
            BigInt a(sa), b(sb);
            BigInt abs_a = a.abs();
            std::cout << (a + b) << " " << (a - b) << " " << (a * b) << " "
                      << (a / b) << " " << (a % b) << " "
                      << (a & b) << " " << (a | b) << " " << (a ^ b) << " "
                      << (a << 41) << " " << (a >> 23) << " "
                      << bignum::gcd(a, b) << " " << bignum::lcm(a, b) << " "
                      << bignum::sqrt(abs_a) << " " << bignum::cbrt(a) << " "
                      << bignum::min(a, b) << " " << bignum::max(a, b) << "\n";
        } else if (cmd == "DEC_OPS") {
            std::string sa, sb;
            std::cin >> sa >> sb;
            BigDecimal a(sa), b(sb);
            std::cout << (a + b) << " " << (a - b) << " " << (a * b) << " "
                      << a.divide(b, 30, RoundingMode::HALF_EVEN).stripTrailingZeros() << " "
                      << bignum::fmod(a, b) << " " << bignum::remainder(a, b) << " "
                      << bignum::ceil(a) << " " << bignum::floor(a) << " "
                      << bignum::trunc(a) << " " << bignum::round(a) << " "
                      << bignum::min(a, b) << " " << bignum::max(a, b) << "\n";
        } else if (cmd == "MATH_TRIG_HYP") {
            std::string sx, sy_unit, shyp, sach, satanh, sat2y, sat2x;
            int64_t sc;
            std::cin >> sx >> sy_unit >> shyp >> sach >> satanh >> sat2y >> sat2x >> sc;
            BigDecimal x(sx), u(sy_unit), h(shyp), ac(sach), at(satanh), y2(sat2y), x2(sat2x);
            std::cout << bignum::sin(x, sc) << " "
                      << bignum::cos(x, sc) << " "
                      << bignum::tan(x, sc) << " "
                      << bignum::cot(x, sc) << " "
                      << bignum::sec(x, sc) << " "
                      << bignum::csc(x, sc) << " "
                      << bignum::sinh(h, sc) << " "
                      << bignum::cosh(h, sc) << " "
                      << bignum::tanh(h, sc) << " "
                      << bignum::coth(h, sc) << " "
                      << bignum::atan(x, sc) << " "
                      << bignum::acot(x, sc) << " "
                      << bignum::atan2(y2, x2, sc) << " "
                      << bignum::asin(u, sc) << " "
                      << bignum::acos(u, sc) << " "
                      << bignum::asinh(h, sc) << " "
                      << bignum::acosh(ac, sc) << " "
                      << bignum::atanh(at, sc) << "\n";
        } else if (cmd == "MATH_EXP_LOG_ROOT") {
            std::string sex, sy, sx1, sy1, spw;
            int64_t sc;
            std::cin >> sex >> sy >> sx1 >> sy1 >> spw >> sc;
            BigDecimal ex(sex), y(sy), x1(sx1), y1(sy1), pw(spw);
            std::cout << bignum::exp(ex, sc) << " "
                      << bignum::exp2(ex, sc) << " "
                      << bignum::expm1(ex, sc) << " "
                      << bignum::ln(y, sc) << " "
                      << bignum::log10(y, sc) << " "
                      << bignum::log2(y, sc) << " "
                      << bignum::log1p(x1, sc) << " "
                      << bignum::sqrt(y, sc) << " "
                      << bignum::cbrt(ex, sc) << " "
                      << bignum::hypot(x1, y1, sc) << " "
                      << bignum::pow(y, pw, sc) << "\n";
        } else if (cmd == "INT_MATH") {
            std::string sn;
            int64_t sc;
            std::cin >> sn >> sc;
            BigInt n(sn);
            std::cout << bignum::sin(n, sc) << " "
                      << bignum::cos(n, sc) << " "
                      << bignum::ln(n, sc) << " "
                      << bignum::log2(n, sc) << " "
                      << bignum::sqrt(n, sc) << " "
                      << bignum::cbrt(n) << "\n";
        } else if (cmd == "MATH_EXTRA") {
            std::string sx, sy, sbase, slo, shi;
            int64_t kth, sc;
            std::cin >> sx >> sy >> sbase >> slo >> shi >> kth >> sc;
            BigDecimal x(sx), y(sy), b(sbase), lo(slo), hi(shi);
            BigDecimal ip;
            BigDecimal fp = bignum::modf(x, &ip);
            std::cout << bignum::nthRoot(x.abs(), kth, sc) << " "
                      << bignum::logwithbase(x.abs(), b, sc) << " "
                      << bignum::cotan(x, sc) << " "
                      << bignum::rint(x) << " "
                      << ip << " " << fp << " "
                      << bignum::copysign(x, y) << " "
                      << (bignum::signbit(x) ? 1 : 0) << " "
                      << bignum::fdim(x, y) << " "
                      << bignum::fma(x, y, b) << " "
                      << bignum::clamp(x, lo, hi) << " "
                      << bignum::pi(sc) << " "
                      << bignum::tau(sc) << " "
                      << bignum::e_const(sc) << " "
                      << bignum::phi(sc) << "\n";
        } else if (cmd == "INT_MATH_ALL") {
            std::string sa, sb, sm;
            int64_t sc;
            std::cin >> sa >> sb >> sm >> sc;
            BigInt a(sa), b(sb), m(sm);
            std::cout << bignum::tan(a, sc) << " "
                      << bignum::cot(a, sc) << " "
                      << bignum::sec(a, sc) << " "
                      << bignum::csc(a, sc) << " "
                      << bignum::atan(a, sc) << " "
                      << bignum::acot(a, sc) << " "
                      << bignum::sinh(b, sc) << " "
                      << bignum::cosh(b, sc) << " "
                      << bignum::tanh(b, sc) << " "
                      << bignum::asinh(a, sc) << " "
                      << bignum::exp(b, sc) << " "
                      << bignum::exp2(b, sc) << " "
                      << bignum::log(a.abs(), sc) << " "
                      << bignum::log2_dec(a.abs(), sc) << " "
                      << bignum::log10_dec(a.abs(), sc) << " "
                      << bignum::hypot(a, b, sc) << " "
                      << bignum::powMod(a.abs(), b.abs(), m) << " "
                      << (bignum::isPrime(m) ? 1 : 0) << " "
                      << bignum::fact(b.abs()) << " "
                      << (bignum::isPalindrome(m) ? 1 : 0) << "\n";
        }
    }
    return 0;
}
"""


def compile_oracle(repo_dir: str, out_bin: str) -> None:
    if platform.system() == "Windows":
        msvc_lib = os.path.join(repo_dir, "build", "Release", "bignum.lib")
        mingw_lib = os.path.join(repo_dir, "build", "libbignum.a")
        if os.path.exists(msvc_lib):
            tmpdir = os.path.dirname(out_bin)
            oracle_src = os.path.join(tmpdir, "bignum_oracle.cpp")
            with open(oracle_src, "w", encoding="utf-8") as f:
                f.write(ORACLE_CPP)
            exe_out = out_bin if out_bin.endswith(".exe") else (out_bin + ".exe")
            if shutil.which("cl"):
                cmd = [
                    "cl", "/nologo", "/O2", "/MD", "/EHsc", "/DNOMINMAX",
                    f"/I{repo_dir}/include", f"/I{repo_dir}",
                    oracle_src, msvc_lib, f"/Fe:{exe_out}",
                ]
                subprocess.run(cmd, check=True)
            else:
                cmake_txt = (
                    "cmake_minimum_required(VERSION 3.16)\n"
                    "project(bignum_oracle LANGUAGES CXX)\n"
                    "set(CMAKE_CXX_STANDARD 11)\n"
                    "add_executable(bignum_oracle bignum_oracle.cpp)\n"
                    f"target_include_directories(bignum_oracle PRIVATE \"{repo_dir.replace(os.sep, '/')}/include\" \"{repo_dir.replace(os.sep, '/')}\")\n"
                    "target_compile_definitions(bignum_oracle PRIVATE NOMINMAX WIN32_LEAN_AND_MEAN)\n"
                    f"target_link_libraries(bignum_oracle PRIVATE \"{msvc_lib.replace(os.sep, '/')}\")\n"
                )
                with open(os.path.join(tmpdir, "CMakeLists.txt"), "w", encoding="utf-8") as f:
                    f.write(cmake_txt)
                bdir = os.path.join(tmpdir, "cmake_oracle_build")
                subprocess.run(["cmake", "-S", tmpdir, "-B", bdir, "-A", "x64"], check=True)
                subprocess.run(["cmake", "--build", bdir, "--config", "Release", "-j"], check=True)
                shutil.copy2(os.path.join(bdir, "Release", "bignum_oracle.exe"), exe_out)
            return
        lib_path = mingw_lib
    else:
        lib_path = os.path.join(repo_dir, "build", "libbignum.a")

    if not os.path.exists(lib_path):
        raise RuntimeError(f"Missing {lib_path}; build the project with CMake first.")
    cmd = ["c++", "-std=c++11", "-O3", f"-I{repo_dir}/include", f"-I{repo_dir}"]
    if platform.system() == "Darwin":
        xcode_sdk = "/Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX.sdk"
        if os.path.exists(xcode_sdk):
            cmd.extend(["-isysroot", xcode_sdk])
    cmd.extend(["-x", "c++", "-", "-x", "none", lib_path, "-o", out_bin])
    subprocess.run(cmd, input=ORACLE_CPP, text=True, check=True)


def approx_rel_abs(got: Decimal, exp: Decimal, abs_tol: Decimal, rel_tol: Decimal) -> bool:
    err = abs(got - exp)
    limit = max(abs_tol, rel_tol * abs(exp))
    return err <= limit


def main() -> int:
    t_start = time.time()
    repo_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    with tempfile.TemporaryDirectory() as tmpdir:
        exe_name = "bignum_oracle.exe" if platform.system() == "Windows" else "bignum_oracle"
        oracle_bin = os.path.join(tmpdir, exe_name)
        compile_oracle(repo_dir, oracle_bin)

        rng = random.Random(20261226)
        queries = []
        validators = []
        cat_counts = {}

        def add_case(cat: str, label: str, query: str, fn) -> None:
            queries.append(query)
            validators.append((cat, label, fn))
            cat_counts[cat] = cat_counts.get(cat, 0) + 1

        # ------------------------------------------------------------------
        # 1. String Parsing: 1,500 valid + 300 error cases for BigInt
        # ------------------------------------------------------------------
        fixed_int = [
            ("0", 10), ("-0", 10), ("+00000", 10), ("00012345678901234567890", 10),
            ("-00098765432109876543210987654321", 10),
            ("0xDeadBeefCafeBabe1234567890abcdef", 16),
            ("-0X123456789abcdef0123456789", 16),
            ("0b1101011010111010101110010101011101", 2),
            ("-0B1010101010101010101010101010101", 2),
            ("77777777777777777777777", 8),
            ("--123", 10),
            ("++123", 10),
            ("+-456", 10),
            ("9" * 2500, 10),
            ("-" + "8" * 3000, 10),
        ]
        for s, b in fixed_int:
            # Handle code-1 compatible repeated leading signs if present
            norm = s
            sign_flip = 1
            while norm.startswith("+") or norm.startswith("-"):
                if norm[0] == "-":
                    sign_flip = -sign_flip
                norm = norm[1:]
            ev = str(sign_flip * int(norm, b))
            add_case("PARSE_INT", s[:20], f"PARSE_INT {s} {b}\n", lambda got, e=ev: got == e)

        for i in range(1488):
            base = rng.choice([2, 8, 10, 16])
            digits_len = rng.randint(1, 180 if i % 20 == 0 else 45)
            alphabet = "0123456789abcdef"[:base]
            body = "".join(rng.choice(alphabet) for _ in range(digits_len))
            prefix = ""
            if base == 16 and rng.random() < 0.5:
                prefix = rng.choice(["0x", "0X"])
            elif base == 2 and rng.random() < 0.5:
                prefix = rng.choice(["0b", "0B"])
            sign = rng.choice(["", "", "-", "+"])
            if all(ch == "0" for ch in body):
                s = sign + prefix + body
                ev = "0"
            else:
                s = sign + prefix + ("0" * rng.randint(0, 3)) + body
                ev = str(int(s, base))
            add_case("PARSE_INT", f"b{base}_{i}", f"PARSE_INT {s} {base}\n",
                     lambda got, e=ev: got == e)

        bad_int_base = [
            ("-", 10), ("+", 10), ("0x", 16), ("0b", 2), ("12a3", 10),
            ("129", 8), ("102", 2), ("0xZZ", 16), ("12.34", 10), ("1e5", 10),
            ("12_34", 10), ("123x", 10), ("0b2", 2), ("0x-1", 16), ("abc", 10),
        ]
        for i in range(300):
            if i < len(bad_int_base):
                s, b = bad_int_base[i]
            else:
                b = rng.choice([2, 8, 10, 16])
                bad_ch = {2: "2", 8: "9", 10: "z", 16: "g"}[b]
                s = f"{rng.randint(1,999)}{bad_ch}{rng.randint(0,99)}"
            add_case("PARSE_INT_ERR", s[:20], f"PARSE_INT_ERR {s} {b}\n",
                     lambda got: got == "ERR")

        # ------------------------------------------------------------------
        # 2. String Parsing: 1,500 valid + 300 error cases for BigDecimal
        # ------------------------------------------------------------------
        fixed_dec = [
            "0", "-0.000", ".5", "-.25", "+5.", "-5.", "000123.45000",
            "1.23456789e15", "-9.87654321E-12", "1e100", "-2.5e-80",
            "0." + "0" * 500 + "123456789",
            "9" * 400 + "." + "7" * 400,
        ]
        for s in fixed_dec:
            ed = Decimal(s)
            add_case("PARSE_DEC", s[:20], f"PARSE_DEC {s}\n", lambda got, e=ed: Decimal(got) == e)

        for i in range(1487):
            sign = rng.choice(["", "", "-", "+"])
            int_d = rng.randint(0, 30)
            frac_d = rng.randint(0, 30)
            if int_d == 0 and frac_d == 0:
                int_d = 1
            int_part = "".join(str(rng.randint(0, 9)) for _ in range(int_d)) if int_d > 0 else ""
            frac_part = "".join(str(rng.randint(0, 9)) for _ in range(frac_d)) if frac_d > 0 else ""
            core = f"{int_part}.{frac_part}" if (frac_d > 0 or (int_d > 0 and rng.random() < 0.15)) else int_part
            exp_part = ""
            if rng.random() < 0.45:
                exp_v = rng.randint(-60, 60)
                exp_part = f"{rng.choice(['e', 'E'])}{'+' if exp_v >= 0 and rng.random() < 0.5 else ''}{exp_v}"
            s = f"{sign}{core}{exp_part}"
            ed = Decimal(s)
            add_case("PARSE_DEC", f"d_{i}", f"PARSE_DEC {s}\n", lambda got, e=ed: Decimal(got) == e)

        bad_dec_base = [
            ".", "-", "+", "-.", "+.", "1.2.3", "1e", "1e+", "1e-", "12e3.4",
            "abc", "12a.34", "--1.0", "1e99999999999999999999", "0x10",
        ]
        for i in range(300):
            if i < len(bad_dec_base):
                s = bad_dec_base[i]
            else:
                s = rng.choice([
                    f"{rng.randint(1,99)}.{rng.randint(1,99)}.{rng.randint(1,99)}",
                    f"{rng.randint(1,99)}e",
                    f"{rng.randint(1,99)}x{rng.randint(1,99)}",
                ])
            add_case("PARSE_DEC_ERR", s[:20], f"PARSE_DEC_ERR {s}\n",
                     lambda got: got == "ERR")

        # ------------------------------------------------------------------
        # 3. 2,500 randomized BigInt ops across small, 128-bit & Karatsuba regimes
        # ------------------------------------------------------------------
        for i in range(2500):
            da = rng.choice([1, 8, 19, 38, 80, 220, 500])
            db = rng.choice([1, 8, 19, 38, 60, 180, 450])
            a = rng.randrange(0 if da == 1 else 10 ** (da - 1), 10 ** da) * rng.choice([-1, 1])
            b = rng.randrange(1 if db == 1 else 10 ** (db - 1), 10 ** db) * rng.choice([-1, 1])
            if b == 0:
                b = 7
            q = (abs(a) // abs(b)) * (-1 if (a < 0) ^ (b < 0) else 1)
            r = a - q * b
            g = math.gcd(abs(a), abs(b))
            l = (abs(a) // g) * abs(b)
            isq = py_int_sqrt(abs(a))
            icb = py_int_cbrt(a)
            exp_str = (
                f"{a + b} {a - b} {a * b} {q} {r} "
                f"{a & b} {a | b} {a ^ b} {a << 41} {a >> 23} "
                f"{g} {l} {isq} {icb} {min(a, b)} {max(a, b)}"
            )
            add_case("INT_OPS", f"{i}_{da}x{db}", f"INT_OPS {a} {b}\n",
                     lambda got, e=exp_str: got == e)

        # ------------------------------------------------------------------
        # 4. 2,500 randomized BigDecimal ops (+, -, *, /, fmod, remainder, ceil, floor, trunc, round, min, max)
        # ------------------------------------------------------------------
        for i in range(2500):
            wa = rng.choice([0, 3, 12, 35])
            fa = rng.choice([0, 2, 10, 25])
            wb = rng.choice([1, 4, 15, 30])
            fb = rng.choice([0, 2, 8, 20])
            sa_i = rng.randint(0, 10 ** wa - 1) if wa > 0 else 0
            sb_i = rng.randint(1, 10 ** wb - 1)
            sa = f"{'-' if rng.randint(0,1) else ''}{sa_i}" + (f".{rng.randint(0, 10**fa - 1):0{fa}d}" if fa > 0 else "")
            sb = f"{'-' if rng.randint(0,1) else ''}{sb_i}" + (f".{rng.randint(0, 10**fb - 1):0{fb}d}" if fb > 0 else "")
            da, db = Decimal(sa), Decimal(sb)
            if db == 0:
                sb = "1.5"
                db = Decimal(sb)

            exp_q_int = (da / db).to_integral_value(rounding=ROUND_DOWN)
            exp_fmod = da - exp_q_int * db
            exp_q_rem = (da / db).to_integral_value(rounding=ROUND_HALF_EVEN)
            exp_rem = da - exp_q_rem * db
            exp_ceil = da.to_integral_value(rounding=ROUND_CEILING)
            exp_floor = da.to_integral_value(rounding=ROUND_FLOOR)
            exp_trunc = da.to_integral_value(rounding=ROUND_DOWN)
            exp_round = da.to_integral_value(rounding=ROUND_HALF_EVEN)

            def check_dec(
                got: str,
                a=da, b=db, efm=exp_fmod, erem=exp_rem,
                ec=exp_ceil, efl=exp_floor, etr=exp_trunc, erd=exp_round,
            ) -> bool:
                parts = got.split()
                if len(parts) != 12:
                    return False
                (g_add, g_sub, g_mul, g_div, g_fm, g_rem,
                 g_ceil, g_floor, g_trunc, g_round, g_min, g_max) = [Decimal(p) for p in parts]
                if g_add != a + b or g_sub != a - b or g_mul != a * b:
                    return False
                if not approx_rel_abs(g_div, a / b, Decimal("1e-29"), Decimal("1e-29")):
                    return False
                if g_fm != efm or g_rem != erem:
                    return False
                if g_ceil != ec or g_floor != efl or g_trunc != etr or g_round != erd:
                    return False
                if g_min != min(a, b) or g_max != max(a, b):
                    return False
                return True

            add_case("DEC_OPS", f"{i}_{sa[:12]}", f"DEC_OPS {sa} {sb}\n", check_dec)

        # ------------------------------------------------------------------
        # 5. 1,000 randomized Trig + Inv-Trig + Hyperbolic + Inv-Hyperbolic
        # ------------------------------------------------------------------
        sc_trig = 24
        tol_t = Decimal("1e-20")
        rel_t = Decimal("1e-20")
        for i in range(1000):
            if i == 0:
                sx = "0.5"
            elif i == 1:
                sx = "12345678901234567890.12345"
            elif i == 2:
                sx = "-9876543210987654321098765.4321"
            elif i % 10 == 0:
                # Huge argument for Payne-Hanek / Cody-Waite trig range reduction
                sx = f"{'-' if rng.randint(0,1) else ''}{rng.randrange(10**18, 10**25)}.{rng.randint(100,9999)}"
            else:
                # Avoid multiples of pi/2 or pi for tan/cot/sec/csc poles
                val = Decimal(rng.randint(-50000, 50000)) / Decimal(1000) + Decimal("0.173")
                sx = str(val)

            u_val = Decimal(rng.randint(-950000, 950000)) / Decimal(1000000)
            if abs(u_val) < Decimal("0.01"):
                u_val = Decimal("0.25")
            sy_unit = str(u_val)

            h_val = Decimal(rng.randint(-20000, 20000)) / Decimal(1000)
            if abs(h_val) < Decimal("0.05"):
                h_val = Decimal("1.25")
            shyp = str(h_val)

            ac_val = Decimal(rng.randint(1050, 100000)) / Decimal(1000)
            sach = str(ac_val)

            atanh_val = Decimal(rng.randint(-950000, 950000)) / Decimal(1000000)
            satanh = str(atanh_val)

            y2_val = Decimal(rng.randint(-5000, 5000)) / Decimal(100)
            x2_val = Decimal(rng.randint(-5000, 5000)) / Decimal(100)
            if y2_val == 0 and x2_val == 0:
                x2_val = Decimal("1.5")
            sat2y, sat2x = str(y2_val), str(x2_val)

            dx = Decimal(sx)
            es, ec = py_sin_cos(dx)
            if abs(es) < Decimal("1e-6") or abs(ec) < Decimal("1e-6"):
                dx += Decimal("0.23")
                sx = str(dx)
                es, ec = py_sin_cos(dx)
            et = es / ec
            ecot = ec / es
            esec = Decimal(1) / ec
            ecsc = Decimal(1) / es

            du, dh, dac, dat, dy2, dx2 = Decimal(sy_unit), h_val, ac_val, atanh_val, y2_val, x2_val
            esh = (dh.exp() - (-dh).exp()) / Decimal(2)
            ech = (dh.exp() + (-dh).exp()) / Decimal(2)
            eth = esh / ech
            ecoth = ech / esh
            eatan = py_atan(dx)
            eacot = py_atan(Decimal(1) / dx) if dx > 0 else (py_atan(Decimal(1) / dx) + PI_140)
            eat2 = py_atan2(dy2, dx2)
            easin = py_asin(du)
            eacos = py_acos(du)
            easinh = py_ln_asinh = (dh + (dh * dh + Decimal(1)).sqrt()).ln() if dh >= 0 else -((-dh + (dh * dh + Decimal(1)).sqrt()).ln())
            eacosh = (dac + (dac * dac - Decimal(1)).sqrt()).ln()
            eatanh = Decimal("0.5") * ((Decimal(1) + dat) / (Decimal(1) - dat)).ln()

            def check_trig_hyp(
                got: str,
                vals=(es, ec, et, ecot, esec, ecsc, esh, ech, eth, ecoth,
                      eatan, eacot, eat2, easin, eacos, easinh, eacosh, eatanh),
            ) -> bool:
                parts = [Decimal(p) for p in got.split()]
                if len(parts) != 18:
                    return False
                names = ["sin", "cos", "tan", "cot", "sec", "csc",
                         "sinh", "cosh", "tanh", "coth",
                         "atan", "acot", "atan2", "asin", "acos", "asinh", "acosh", "atanh"]
                for nm, g, e in zip(names, parts, vals):
                    if not approx_rel_abs(g, e, tol_t, rel_t):
                        print(f"TRIG_HYP {nm} mismatch: got={g} exp={e}")
                        return False
                return True

            add_case(
                "MATH_TRIG_HYP",
                f"{i}_{sx[:12]}",
                f"MATH_TRIG_HYP {sx} {sy_unit} {shyp} {sach} {satanh} {sat2y} {sat2x} {sc_trig}\n",
                check_trig_hyp,
            )

        # ------------------------------------------------------------------
        # 6. 1,000 randomized Exp / Log / Root / Hypot / Pow
        # ------------------------------------------------------------------
        sc_exp = 24
        tol_e = Decimal("1e-20")
        rel_e = Decimal("1e-20")
        for i in range(1000):
            ex_d = Decimal(rng.randint(-30000, 30000)) / Decimal(1000)
            if i % 15 == 0:
                # Near-zero regime for expm1
                ex_d = Decimal(rng.randint(-1000, 1000)) / Decimal(10 ** 12)
            sex = str(ex_d)

            if i % 5 == 0:
                # Huge numbers up to 1e300
                p10 = rng.randint(50, 300)
                y_d = Decimal(f"{rng.randint(100, 999)}.{rng.randint(100,999)}e{p10}")
            else:
                y_d = Decimal(rng.randint(1, 10**12)) / Decimal(10 ** rng.randint(0, 6))
                if y_d <= 0:
                    y_d = Decimal("2.5")
            sy = str(y_d)

            x1_d = Decimal(rng.randint(1, 500000)) / Decimal(1000000)
            if i % 10 == 0:
                x1_d = Decimal(rng.randint(-500000, 500000)) / Decimal(10 ** 12)
            y1_d = Decimal(rng.randint(-500000, 500000)) / Decimal(1000)
            pw_d = Decimal(rng.randint(-500, 1500)) / Decimal(1000)
            if y_d > Decimal("1e50"):
                pw_d = Decimal(rng.randint(-120, 120)) / Decimal(1000)

            e_exp = ex_d.exp()
            e_exp2 = (ex_d * LN2_140).exp()
            e_expm1 = e_exp - Decimal(1)
            e_ln = y_d.ln()
            e_l10 = y_d.log10()
            e_l2 = e_ln / LN2_140
            e_l1p = (Decimal(1) + x1_d).ln()
            e_sqrt = y_d.sqrt()
            e_cbrt = py_cbrt(ex_d)
            e_hypot = (x1_d * x1_d + y1_d * y1_d).sqrt()
            e_pow = (pw_d * e_ln).exp()

            def check_exp_log(
                got: str,
                vals=(e_exp, e_exp2, e_expm1, e_ln, e_l10, e_l2, e_l1p,
                      e_sqrt, e_cbrt, e_hypot, e_pow),
            ) -> bool:
                parts = [Decimal(p) for p in got.split()]
                if len(parts) != 11:
                    return False
                names = ["exp", "exp2", "expm1", "ln", "log10", "log2", "log1p",
                         "sqrt", "cbrt", "hypot", "pow"]
                for nm, g, e in zip(names, parts, vals):
                    # scale=24 result, accept tiny relative tol on huge powers
                    rt = Decimal("1e-18") if nm == "pow" else rel_e
                    if not approx_rel_abs(g, e, tol_e, rt):
                        print(f"EXP_LOG {nm} mismatch: got={g} exp={e}")
                        return False
                return True

            add_case(
                "MATH_EXP_LOG_ROOT",
                f"{i}_{sy[:12]}",
                f"MATH_EXP_LOG_ROOT {sex} {sy} {x1_d} {y1_d} {pw_d} {sc_exp}\n",
                check_exp_log,
            )

        # ------------------------------------------------------------------
        # 7. 300 randomized BigInt math overload checks
        # ------------------------------------------------------------------
        sc_im = 24
        for i in range(300):
            n = rng.randint(1, 10 ** rng.choice([3, 12, 30, 80]))
            dn = Decimal(n)
            es, ec = py_sin_cos(dn)
            eln = dn.ln()
            el2 = eln / LN2_140
            esq = dn.sqrt()
            ecb = py_int_cbrt(n)

            def check_im(got: str, vals=(es, ec, eln, el2, esq, ecb)) -> bool:
                parts = got.split()
                if len(parts) != 6:
                    return False
                gs, gc, gln, gl2, gsq = [Decimal(p) for p in parts[:5]]
                gcb = int(parts[5])
                if gcb != vals[5]:
                    return False
                for g, e in zip((gs, gc, gln, gl2, gsq), vals[:5]):
                    if not approx_rel_abs(g, e, Decimal("1e-20"), Decimal("1e-20")):
                        return False
                return True

            add_case("INT_MATH", f"{i}", f"INT_MATH {n} {sc_im}\n", check_im)

        # ------------------------------------------------------------------
        # 8. 500 MATH_EXTRA checks (nthRoot, logwithbase, cotan, rint, modf,
        #    copysign, signbit, fdim, fma, clamp, pi, tau, e_const, phi)
        # ------------------------------------------------------------------
        e_ref = Decimal(1).exp()
        phi_ref = (Decimal(1) + Decimal(5).sqrt()) / Decimal(2)
        for i in range(500):
            x_d = Decimal(rng.randint(-50000, 50000)) / Decimal(1000) + Decimal("0.173")
            y_d = Decimal(rng.randint(-50000, 50000)) / Decimal(1000)
            b_d = Decimal(rng.randint(15, 200)) / Decimal(10)
            lo_d = Decimal("-12.5")
            hi_d = Decimal("12.5")
            kth = rng.randint(2, 9)
            sc_x = 24

            ax = abs(x_d)
            e_nrt = (ax.ln() / Decimal(kth)).exp()
            e_lwb = ax.ln() / b_d.ln()
            es, ec = py_sin_cos(x_d)
            if abs(es) < Decimal("1e-6"):
                x_d += Decimal("0.23")
                ax = abs(x_d)
                e_nrt = (ax.ln() / Decimal(kth)).exp()
                e_lwb = ax.ln() / b_d.ln()
                es, ec = py_sin_cos(x_d)
            e_cotan = ec / es
            e_rint = x_d.to_integral_value(rounding=ROUND_HALF_EVEN)
            e_ip = x_d.to_integral_value(rounding=ROUND_DOWN)
            e_fp = x_d - e_ip
            e_cs = ax if y_d >= 0 else -ax
            e_sb = 1 if x_d < 0 else 0
            e_fdim = (x_d - y_d) if x_d > y_d else Decimal(0)
            e_fma = x_d * y_d + b_d
            e_clamp = lo_d if x_d < lo_d else (hi_d if x_d > hi_d else x_d)

            def check_extra(
                got: str,
                vals=(e_nrt, e_lwb, e_cotan, e_rint, e_ip, e_fp, e_cs, e_sb,
                      e_fdim, e_fma, e_clamp, PI_140, TWO_PI_140, e_ref, phi_ref),
            ) -> bool:
                parts = got.split()
                if len(parts) != 15:
                    return False
                (gnrt, glwb, gcot, grint, gip, gfp, gcs, gsb,
                 gfdim, gfma, gclamp, gpi, gtau, ge, gphi) = [Decimal(p) if idx != 7 else int(p) for idx, p in enumerate(parts)]
                if gsb != vals[7]:
                    return False
                if grint != vals[3] or gip != vals[4] or gfp != vals[5] or gcs != vals[6]:
                    return False
                if gfdim != vals[8] or gfma != vals[9] or gclamp != vals[10]:
                    return False
                for g, e in zip((gnrt, glwb, gcot, gpi, gtau, ge, gphi),
                                (vals[0], vals[1], vals[2], vals[11], vals[12], vals[13], vals[14])):
                    if not approx_rel_abs(g, e, Decimal("1e-20"), Decimal("1e-20")):
                        return False
                return True

            add_case(
                "MATH_EXTRA",
                f"{i}",
                f"MATH_EXTRA {x_d} {y_d} {b_d} {lo_d} {hi_d} {kth} {sc_x}\n",
                check_extra,
            )

        # ------------------------------------------------------------------
        # 9. 300 INT_MATH_ALL checks (remaining BigInt overloads + powMod + primes)
        # ------------------------------------------------------------------
        for i in range(300):
            a = rng.randint(2, 10 ** 12) * rng.choice([-1, 1])
            b = rng.randint(1, 20) * rng.choice([-1, 1])
            m = rng.randint(3, 10 ** 9) | 1
            sc_a = 20

            da, db = Decimal(a), Decimal(b)
            es, ec = py_sin_cos(da)
            e_tan = es / ec
            e_cot = ec / es
            e_sec = Decimal(1) / ec
            e_csc = Decimal(1) / es
            e_atan = py_atan(da)
            e_acot = py_atan(Decimal(1) / da) if a > 0 else (py_atan(Decimal(1) / da) + PI_140)
            e_sh = (db.exp() - (-db).exp()) / Decimal(2)
            e_ch = (db.exp() + (-db).exp()) / Decimal(2)
            e_th = e_sh / e_ch
            abs_a = abs(a)
            d_abs_a = Decimal(abs_a)
            e_ash = (da + (da * da + Decimal(1)).sqrt()).ln() if a >= 0 else -((-da + (da * da + Decimal(1)).sqrt()).ln())
            e_exp = db.exp()
            e_exp2 = (db * LN2_140).exp()
            e_ln = d_abs_a.ln()
            e_l2 = e_ln / LN2_140
            e_l10 = d_abs_a.log10()
            e_hyp = (da * da + db * db).sqrt()
            e_pm = pow(abs_a, abs(b), m)

            def is_prime_py(n: int) -> int:
                if n < 2:
                    return 0
                if n in (2, 3):
                    return 1
                if n % 2 == 0 or n % 3 == 0:
                    return 0
                d = 5
                while d * d <= n:
                    if n % d == 0 or n % (d + 2) == 0:
                        return 0
                    d += 6
                return 1

            e_isp = is_prime_py(m)
            e_fact = math.factorial(abs(b))
            e_pal = 1 if str(m) == str(m)[::-1] else 0

            def check_ima(
                got: str,
                decs=(e_tan, e_cot, e_sec, e_csc, e_atan, e_acot, e_sh, e_ch, e_th,
                      e_ash, e_exp, e_exp2, e_ln, e_l2, e_l10, e_hyp),
                ints=(e_pm, e_isp, e_fact, e_pal),
            ) -> bool:
                parts = got.split()
                if len(parts) != 20:
                    return False
                for g_s, e in zip(parts[:16], decs):
                    if not approx_rel_abs(Decimal(g_s), e, Decimal("1e-16"), Decimal("1e-16")):
                        return False
                if tuple(int(p) for p in parts[16:]) != ints:
                    return False
                return True

            add_case("INT_MATH_ALL", f"{i}", f"INT_MATH_ALL {a} {b} {m} {sc_a}\n", check_ima)

        # Run single batched subprocess for all scenarios
        proc = subprocess.run(
            [oracle_bin], input="".join(queries), text=True, capture_output=True, check=True
        )
        lines = proc.stdout.splitlines()
        if len(lines) != len(validators):
            print(f"Line count mismatch: got {len(lines)}, expected {len(validators)}")
            return 1

        failures = 0
        for idx, ((cat, label, fn), line) in enumerate(zip(validators, lines)):
            if not fn(line):
                print(f"FAIL [{cat}] #{idx} ({label}): {line[:140]}")
                failures += 1
                if failures >= 10:
                    break

        if failures:
            return 1

        elapsed = time.time() - t_start
        print(f"PYTHON CROSS-VERIFICATION PASSED: {len(validators)}/{len(validators)} scenarios match 140-digit Python! ({elapsed:.2f}s)")
        for k in sorted(cat_counts.keys()):
            print(f"  - {k}: {cat_counts[k]} scenarios")
        return 0


if __name__ == "__main__":
    sys.exit(main())
