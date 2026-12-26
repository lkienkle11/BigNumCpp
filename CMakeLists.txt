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

add_library(bignum STATIC
    src/bigint_core.cpp
    src/bigint_arith.cpp
    src/bigint_bits.cpp
    src/bigint_math.cpp
    src/bigdecimal.cpp
    src/bignum_io.cpp
)

target_include_directories(bignum
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
)

target_compile_options(bignum PRIVATE
    -O3
    -Wall
    -Wextra
    -Wpedantic
)

add_executable(bigint_demo main.cpp)
target_link_libraries(bigint_demo PRIVATE bignum)
target_compile_options(bigint_demo PRIVATE -O3 -Wall -Wextra)

enable_testing()
add_executable(bignum_tests tests/test_runner.cpp)
target_link_libraries(bignum_tests PRIVATE bignum)
target_compile_options(bignum_tests PRIVATE -O3 -Wall -Wextra)
add_test(NAME bignum_100k_suite COMMAND bignum_tests)
