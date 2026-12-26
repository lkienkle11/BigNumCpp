#pragma once

// Umbrella header for the bignum native library (BigInt & BigDecimal)
#include "bignum/bigdecimal.hpp"
#include "bignum/bigint.hpp"
#include "bignum/bignum_io.hpp"
#include "bignum/bignum_math.hpp"
#include "bignum/bignum_stl.hpp"

// Primitive-style type aliases at global scope for seamless drop-in usage
using bigint = bignum::BigInt;
using bigdecimal = bignum::BigDecimal;
using bignum::BigDecimal;
using bignum::BigInt;
using bignum::BigNumIO;
using bignum::RoundingMode;
using namespace bignum::literals;
