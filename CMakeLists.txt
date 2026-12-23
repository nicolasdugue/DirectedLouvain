# Directed Louvain: single build for the library, the command-line tools, the Python module
# and the tests (roadmap issue 03).
#
#   cmake -B build                      # Release by default
#   cmake --build build -j
#   ./build/bin/community -h
#
# Options:
#   -DDL_BUILD_PYTHON=ON   Python module (pybind11 found on the system, or downloaded over HTTPS)
#   -DDL_BUILD_TESTS=ON    C++ unit tests (Catch2, downloaded over HTTPS), run with ctest
#   -DDL_SANITIZE=ON       AddressSanitizer + UndefinedBehaviorSanitizer (GCC/Clang)
# 3.18: first version with the Development.Module component of FindPython3 (DL_BUILD_PYTHON)
cmake_minimum_required(VERSION 3.18)
project(directedlouvain VERSION 0.9.0 LANGUAGES CXX)

option(DL_BUILD_CLI    "Build the command-line tools (community, hierarchy)" ON)
option(DL_BUILD_PYTHON "Build the Python module" OFF)
option(DL_BUILD_TESTS  "Build the C++ unit tests" OFF)
option(DL_SANITIZE     "Build with ASan/UBSan" OFF)

get_property(DL_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT DL_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)   # the core library is also linked into the Python module
if(NOT CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
endif()

# Same floating-point results on every platform (a given --seed must give the same partition):
# no fused multiply-add contraction (Clang on arm64 contracts by default), strict IEEE semantics.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
elseif(MSVC)
    add_compile_options(/fp:precise /utf-8)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
endif()

# ---------------------------------------------------------------- core library
add_library(directedlouvain_core STATIC src/graph.cpp src/community.cpp)
add_library(directedlouvain::core ALIAS directedlouvain_core)
target_include_directories(directedlouvain_core PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
target_compile_features(directedlouvain_core PUBLIC cxx_std_11)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(directedlouvain_core PRIVATE -Wall -Wextra -Wno-unused-parameter)
elseif(MSVC)
    target_compile_options(directedlouvain_core PRIVATE /W3)
endif()


if(DL_SANITIZE)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        message(FATAL_ERROR "DL_SANITIZE=ON needs GCC or Clang (ASan + UBSan flags); "
                            "compiler found: ${CMAKE_CXX_COMPILER_ID}")
    endif()
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
    target_compile_options(directedlouvain_core PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(directedlouvain_core PUBLIC -fsanitize=address,undefined)
endif()

# ---------------------------------------------------------------- command-line tools
if(DL_BUILD_CLI)
    add_executable(community src/main.cpp)
    target_link_libraries(community PRIVATE directedlouvain_core)

    add_executable(hierarchy src/hierarchy.cpp)
    target_compile_features(hierarchy PRIVATE cxx_std_11)

    include(GNUInstallDirs)
    install(TARGETS community hierarchy RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

# ---------------------------------------------------------------- Python module
if(DL_BUILD_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development.Module REQUIRED)
    find_package(pybind11 CONFIG QUIET)
    if(NOT pybind11_FOUND)
        include(FetchContent)
        FetchContent_Declare(pybind11
            URL https://github.com/pybind/pybind11/archive/refs/tags/v2.13.6.tar.gz
            URL_HASH SHA256=e08cb87f4773da97fa7b5f035de8763abc656d87d5773e62f6da0587d1f0ec20)
        FetchContent_MakeAvailable(pybind11)
    endif()
    pybind11_add_module(directedlouvain src/pybind_main.cpp)
    target_link_libraries(directedlouvain PRIVATE directedlouvain_core)
    set_target_properties(directedlouvain PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/python)
endif()

# ---------------------------------------------------------------- tests
if(DL_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests/cpp)
endif()
