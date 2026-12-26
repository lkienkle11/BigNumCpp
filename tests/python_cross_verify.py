#!/usr/bin/env python3
"""
Independent cross-verification of C++ bignum (BigInt & BigDecimal) against
Python's arbitrary-precision int and decimal.Decimal (with 120-digit precision).
"""

import math
import os
import platform
import random
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext

getcontext().prec = 140


def py_pi_120() -> Decimal:
    # Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239) in high-precision Decimal
    def atan_inv(q: int) -> Decimal:
        q2 = Decimal(q * q)
        term = Decimal(1) / Decimal(q)
        s = term
        k = 1
        sign = -1
        while term != 0:
            term /= q2
            addend = term / Decimal(2 * k + 1)
            if abs(addend) < Decimal("1e-135"):
                break
            s += sign * addend
            sign = -sign
            k += 1
        return s

    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


PI_120 = py_pi_120()


def py_sin_cos(x: Decimal):
    two_pi = Decimal(2) * PI_120
    k = (x / two_pi).to_integral_value(rounding="ROUND_HALF_EVEN")
    r = x - k * two_pi
    half_pi = PI_120 / Decimal(2)
    q = int((r / half_pi).to_integral_value(rounding="ROUND_HALF_EVEN"))
    r2 = r - Decimal(q) * half_pi

    u2 = r2 * r2
    s_term = r2
    s_sum = s_term
    kk = 1
    while abs(s_term) >= Decimal("1e-130"):
        s_term = -s_term * u2 / Decimal((2 * kk) * (2 * kk + 1))
        s_sum += s_term
        kk += 1

    c_term = Decimal(1)
    c_sum = c_term
    kk = 1
    while abs(c_term) >= Decimal("1e-130"):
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
        } else if (cmd == "PARSE_DEC") {
            std::string s;
            std::cin >> s;
            BigDecimal v(s);
            std::cout << v.toPlainString() << "\n";
        } else if (cmd == "INT_OPS") {
            std::string sa, sb;
            std::cin >> sa >> sb;
            BigInt a(sa), b(sb);
            std::cout << (a + b) << " " << (a - b) << " " << (a * b) << " "
                      << (a / b) << " " << (a % b) << " "
                      << (a & b) << " " << (a | b) << " " << (a ^ b) << " "
                      << (a << 41) << " " << (a >> 23) << " "
                      << bignum::gcd(a, b) << " " << bignum::lcm(a, b) << " "
                      << bignum::big_min(a, b) << " " << bignum::big_max(a, b) << "\n";
        } else if (cmd == "DEC_OPS") {
            std::string sa, sb;
            std::cin >> sa >> sb;
            BigDecimal a(sa), b(sb);
            std::cout << (a + b) << " " << (a - b) << " " << (a * b) << " "
                      << a.divide(b, 34, RoundingMode::HALF_EVEN).stripTrailingZeros() << " "
                      << bignum::big_min(a, b) << " " << bignum::big_max(a, b) << "\n";
        } else if (cmd == "MATH") {
            std::string sx, sexp, sy;
            int64_t scale;
            std::cin >> sx >> sexp >> sy >> scale;
            BigDecimal x(sx), ex(sexp), y(sy);
            std::cout << bignum::sin(x, scale) << " "
                      << bignum::cos(x, scale) << " "
                      << bignum::tan(x, scale) << " "
                      << bignum::ln(y, scale) << " "
                      << bignum::log10(y, scale) << " "
                      << bignum::log2(y, scale) << " "
                      << bignum::exp(ex, scale) << " "
                      << bignum::sqrt(y, scale) << " "
                      << bignum::pow(y, BigDecimal("0.375"), scale) << "\n";
        }
    }
    return 0;
}
"""


def compile_oracle(repo_dir: str, out_bin: str) -> None:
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


def main() -> int:
    repo_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    with tempfile.TemporaryDirectory() as tmpdir:
        oracle_bin = os.path.join(tmpdir, "bignum_oracle")
        compile_oracle(repo_dir, oracle_bin)

        rng = random.Random(20261226)
        queries = []
        validators = []

        # 1. String parsing checks (BigInt dec/hex/bin/oct + BigDecimal sci/edge/large)
        parse_int_cases = [
            ("0", 10), ("-0", 10), ("+00000", 10), ("00012345678901234567890", 10),
            ("-00098765432109876543210987654321", 10),
            ("0xDeadBeefCafeBabe1234567890abcdef", 16),
            ("-0X123456789abcdef0123456789", 16),
            ("0b1101011010111010101110010101011101", 2),
            ("-0B1010101010101010101010101010101", 2),
            ("77777777777777777777777", 8),
            ("9" * 2500, 10),
            ("-" + "8" * 3000, 10),
        ]
        for s, b in parse_int_cases:
            queries.append(f"PARSE_INT {s} {b}\n")
            exp_val = str(int(s, b))
            validators.append(("PARSE_INT", s, lambda got, e=exp_val: got == e))

        parse_dec_cases = [
            "0", "-0.000", ".5", "-.25", "+5.", "-5.", "000123.45000",
            "1.23456789e15", "-9.87654321E-12", "1e100", "-2.5e-80",
            "0." + "0" * 500 + "123456789",
            "9" * 400 + "." + "7" * 400,
        ]
        for s in parse_dec_cases:
            queries.append(f"PARSE_DEC {s}\n")
            exp_dec = Decimal(s)
            validators.append(("PARSE_DEC", s, lambda got, e=exp_dec: Decimal(got) == e))

        # 2. 400 randomized huge BigInt ops (up to 600 digits)
        for _ in range(400):
            da = rng.choice([10, 35, 120, 350, 600])
            db = rng.choice([5, 30, 100, 300, 500])
            a = rng.randrange(10 ** (da - 1), 10 ** da) * rng.choice([-1, 1])
            b = rng.randrange(10 ** (db - 1), 10 ** db) * rng.choice([-1, 1])
            if b == 0:
                b = 7
            queries.append(f"INT_OPS {a} {b}\n")
            q = (abs(a) // abs(b)) * (-1 if (a < 0) ^ (b < 0) else 1)
            r = a - q * b
            g = math.gcd(abs(a), abs(b))
            l = (abs(a) // g) * abs(b)
            exp_str = (
                f"{a + b} {a - b} {a * b} {q} {r} "
                f"{a & b} {a | b} {a ^ b} {a << 41} {a >> 23} "
                f"{g} {l} {min(a, b)} {max(a, b)}"
            )
            validators.append(("INT_OPS", f"{da}x{db}", lambda got, e=exp_str: got == e))

        # 3. 250 randomized BigDecimal ops (+, -, *, /, min, max)
        for _ in range(250):
            sa = f"{'-' if rng.randint(0,1) else ''}{rng.randint(0, 10**45)}.{rng.randint(0, 10**25):025d}"
            sb = f"{'-' if rng.randint(0,1) else ''}{rng.randint(1, 10**35)}.{rng.randint(0, 10**20):020d}"
            da, db = Decimal(sa), Decimal(sb)
            queries.append(f"DEC_OPS {sa} {sb}\n")

            def check_dec(got: str, a=da, b=db) -> bool:
                parts = got.split()
                if len(parts) != 6:
                    return False
                g_add, g_sub, g_mul, g_div, g_min, g_max = [Decimal(p) for p in parts]
                if g_add != a + b or g_sub != a - b or g_mul != a * b:
                    return False
                if g_min != min(a, b) or g_max != max(a, b):
                    return False
                # Verify division to 34 decimal places
                exact_q = a / b
                return abs(g_div - exact_q) <= Decimal("1e-33")

            validators.append(("DEC_OPS", sa[:16], check_dec))

        # 4. Transcendental Math (sin, cos, tan, ln, log10, log2, exp, sqrt, pow) incl. huge numbers
        # Tuple: (x_for_trig, x_for_exp, y_for_log_sqrt_pow, scale)
        math_cases = [
            ("0.5", "0.5", "2.0", 34),
            ("-1.75", "-1.75", "123456.789012345", 34),
            ("12.345", "12.345", "0.00012345", 34),
            ("12345678901234567890.123456789", "45.678", "1e100", 34),
            ("-9876543210987654321098765.4321", "-30.25", "1e500", 34),
            ("0", "0", "123456789012345678901234567890", 34),
        ]
        ln2_ref = Decimal(2).ln()
        for sx, sexp, sy, sc in math_cases:
            queries.append(f"MATH {sx} {sexp} {sy} {sc}\n")
            dx, dex, dy = Decimal(sx), Decimal(sexp), Decimal(sy)
            exp_s, exp_c = py_sin_cos(dx)
            exp_t = exp_s / exp_c
            exp_ln = dy.ln()
            exp_l10 = dy.log10()
            exp_l2 = exp_ln / ln2_ref
            exp_e = dex.exp()
            exp_sq = dy.sqrt()
            exp_pw = (Decimal("0.375") * exp_ln).exp()

            def check_math(
                got: str,
                es=exp_s, ec=exp_c, et=exp_t, eln=exp_ln, el10=exp_l10,
                el2=exp_l2, ee=exp_e, esq=exp_sq, epw=exp_pw,
            ) -> bool:
                parts = [Decimal(p) for p in got.split()]
                if len(parts) != 9:
                    return False
                gs, gc, gt, gln, gl10, gl2, ge, gsq, gpw = parts
                tol = Decimal("1e-30")
                if abs(gs - es) > tol:
                    print(f"sin mismatch: {gs} vs {es}")
                    return False
                if abs(gc - ec) > tol:
                    print(f"cos mismatch: {gc} vs {ec}")
                    return False
                if abs(gt - et) > Decimal("1e-28") * max(Decimal(1), abs(et)):
                    print(f"tan mismatch: {gt} vs {et}")
                    return False
                if abs(gln - eln) > tol:
                    print(f"ln mismatch: {gln} vs {eln}")
                    return False
                if abs(gl10 - el10) > tol:
                    print(f"log10 mismatch: {gl10} vs {el10}")
                    return False
                if abs(gl2 - el2) > tol:
                    print(f"log2 mismatch: {gl2} vs {el2}")
                    return False
                if abs(ge - ee) > Decimal("1e-28") * max(Decimal(1), abs(ee)):
                    print(f"exp mismatch: {ge} vs {ee}")
                    return False
                if abs(gsq - esq) > Decimal("1e-28") * max(Decimal(1), abs(esq)):
                    print(f"sqrt mismatch: {gsq} vs {esq}")
                    return False
                if abs(gpw - epw) > Decimal("1e-26") * max(Decimal(1), abs(epw)):
                    print(f"pow mismatch: {gpw} vs {epw}")
                    return False
                return True

            validators.append(("MATH", f"x={sx[:15]},y={sy[:15]}", check_math))

        proc = subprocess.run(
            [oracle_bin], input="".join(queries), text=True, capture_output=True, check=True
        )
        lines = proc.stdout.splitlines()
        assert len(lines) == len(validators), f"Expected {len(validators)} lines, got {len(lines)}"
        for idx, (line, (kind, desc, fn)) in enumerate(zip(lines, validators)):
            if not fn(line):
                print(f"FAILED [{kind}] case #{idx} ({desc}): got={line[:120]}")
                return 1

        print(
            f"PYTHON CROSS-VERIFICATION PASSED: {len(validators)} multi-op batches "
            f"(parse int/dec + 400 huge BigInt ops + 250 BigDecimal ops + sin/cos/tan/ln/log10/log2/exp/sqrt/pow)!"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
