cmake_minimum_required(VERSION 3.16)

# Must be set before project() so CMake's compiler ABI probe uses the matching Xcode SDK
if(APPLE AND NOT DEFINED CMAKE_OSX_SYSROOT AND NOT DEFINED ENV{SDKROOT})
    set(_xcode_sdk "/Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX.sdk")
    if(EXISTS "${_xcode_sdk}")
        set(CMAKE_OSX_SYSROOT "${_xcode_sdk}" CACHE PATH "macOS SDK")
    endif()
endif()

project(bignum_native LANGUAGES CXX)

if(NOT DEFINED CMAKE_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD 11)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(CheckCXXCompilerFlag)
include(CheckIPOSupported)

option(BIGNUM_PORTABLE "Disable host-native ISA flags (-mcpu=native/-march=native) for portable builds" OFF)
option(BIGNUM_NO_INT128 "Force portable 64-bit fallback path without __int128" OFF)

set(BIGNUM_NATIVE_FLAGS "")
if(NOT MSVC AND NOT BIGNUM_PORTABLE)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64")
        check_cxx_compiler_flag("-mcpu=native" HAS_MCPU_NATIVE)
        if(HAS_MCPU_NATIVE)
            list(APPEND BIGNUM_NATIVE_FLAGS "-mcpu=native")
        endif()
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
        check_cxx_compiler_flag("-march=native" HAS_MARCH_NATIVE)
        if(HAS_MARCH_NATIVE)
            list(APPEND BIGNUM_NATIVE_FLAGS "-march=native")
        endif()
    endif()
endif()

set(BIGNUM_USE_LTO OFF)
if(CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
    check_ipo_supported(RESULT _ipo_ok OUTPUT _ipo_err)
    if(_ipo_ok)
        set(BIGNUM_USE_LTO ON)
    endif()
endif()

add_library(bignum STATIC
    src/bigint_core.cpp
    src/bigint_arith.cpp
    src/bigint_bits.cpp
    src/bigint_math.cpp
    src/bigdecimal.cpp
    src/bigdecimal_math.cpp
    src/bignum_io.cpp
)

target_include_directories(bignum
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
)

if(BIGNUM_NO_INT128)
    target_compile_definitions(bignum PUBLIC BIGNUM_NO_INT128=1)
endif()

if(WIN32)
    target_compile_definitions(bignum PUBLIC NOMINMAX WIN32_LEAN_AND_MEAN _CRT_SECURE_NO_WARNINGS)
endif()

if(MSVC)
    set(BIGNUM_WARN_FLAGS /O2 /W4 /EHsc)
    target_compile_options(bignum PRIVATE ${BIGNUM_WARN_FLAGS})
else()
    set(BIGNUM_WARN_FLAGS -O3 ${BIGNUM_NATIVE_FLAGS} -Wall -Wextra)
    target_compile_options(bignum PRIVATE ${BIGNUM_WARN_FLAGS} -Wpedantic)
endif()

add_executable(bigint_demo main.cpp)
target_link_libraries(bigint_demo PRIVATE bignum)
target_compile_options(bigint_demo PRIVATE ${BIGNUM_WARN_FLAGS})

enable_testing()
add_executable(bignum_tests tests/test_runner.cpp)
target_link_libraries(bignum_tests PRIVATE bignum)
target_compile_options(bignum_tests PRIVATE ${BIGNUM_WARN_FLAGS})
add_test(NAME bignum_100k_suite COMMAND bignum_tests)

if(BIGNUM_USE_LTO)
    set_property(TARGET bignum PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
    set_property(TARGET bigint_demo PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
    set_property(TARGET bignum_tests PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
endif()
