# Directed Louvain: single build for the library, the command-line tools, the Python module
# and the tests (roadmap issue 03).
#
#   cmake -B build                      # Release by default
#   cmake --build build -j
#   ./build/bin/community -h
#
# Options:
#   -DDL_BUILD_PYTHON=ON   Python package in build/python/ (pybind11 found on the system, or downloaded
#                          over HTTPS). `pip install .` builds the same package (pyproject.toml).
#   -DDL_BUILD_TESTS=ON    C++ unit tests (Catch2, downloaded over HTTPS), run with ctest
#   -DDL_SANITIZE=ON       AddressSanitizer + UndefinedBehaviorSanitizer (GCC/Clang)
#   -DDL_STRICT_WARNINGS=ON    also -Wconversion -Wsign-conversion (noisy for now, roadmap issue 21)
#   -DDL_WARNINGS_AS_ERRORS=ON -Werror / /WX on the project's own targets
# 3.18: first version with the Development.Module component of FindPython3 (DL_BUILD_PYTHON)
cmake_minimum_required(VERSION 3.18)

# compile_commands.json for clang-tidy and editors, unless set by the user (before project():
# the generator defines the variable; ignored by the Visual Studio and Xcode generators)
if(NOT DEFINED CMAKE_EXPORT_COMPILE_COMMANDS AND NOT DEFINED ENV{CMAKE_EXPORT_COMPILE_COMMANDS})
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON CACHE BOOL "Write compile_commands.json")
endif()
project(directedlouvain VERSION 0.9.0 LANGUAGES CXX)

option(DL_BUILD_CLI    "Build the command-line tools (community, hierarchy)" ON)
option(DL_BUILD_PYTHON "Build the Python module" OFF)
option(DL_BUILD_TESTS  "Build the C++ unit tests" OFF)
option(DL_SANITIZE     "Build with ASan/UBSan" OFF)
option(DL_STRICT_WARNINGS    "Add -Wconversion -Wsign-conversion" OFF)
option(DL_WARNINGS_AS_ERRORS "Treat warnings as errors on the project's own targets" OFF)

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

# ---------------------------------------------------------------- warnings
# Applied to the project's own targets only (not to Catch2, pybind11 or the unit tests).
# Warnings do not fail the build unless DL_WARNINGS_AS_ERRORS=ON (roadmap issue 21).
add_library(dl_warnings INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(dl_warnings INTERFACE
        -Wall -Wextra -Wno-unused-parameter -Wshadow -Wpedantic)
    if(DL_STRICT_WARNINGS)
        target_compile_options(dl_warnings INTERFACE -Wconversion -Wsign-conversion)
    endif()
    if(DL_WARNINGS_AS_ERRORS)
        target_compile_options(dl_warnings INTERFACE -Werror)
    endif()
elseif(MSVC)
    target_compile_options(dl_warnings INTERFACE /W4)
    if(DL_WARNINGS_AS_ERRORS)
        target_compile_options(dl_warnings INTERFACE /WX)
    endif()
endif()

# ---------------------------------------------------------------- core library
add_library(directedlouvain_core STATIC src/graph.cpp src/community.cpp)
add_library(directedlouvain::core ALIAS directedlouvain_core)
target_include_directories(directedlouvain_core PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
target_compile_features(directedlouvain_core PUBLIC cxx_std_11)
target_link_libraries(directedlouvain_core PRIVATE $<BUILD_INTERFACE:dl_warnings>)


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
    target_link_libraries(community PRIVATE directedlouvain_core dl_warnings)

    add_executable(hierarchy src/hierarchy.cpp)
    target_compile_features(hierarchy PRIVATE cxx_std_11)
    target_link_libraries(hierarchy PRIVATE dl_warnings)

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
    # Extension directedlouvain._core, wrapped by the pure-Python package python/directedlouvain
    pybind11_add_module(_core src/pybind_main.cpp)
    target_link_libraries(_core PRIVATE directedlouvain_core dl_warnings)
    if(SKBUILD)
        # pip install / wheel (scikit-build-core): the package files come from wheel.packages
        install(TARGETS _core LIBRARY DESTINATION directedlouvain COMPONENT python)
    else()
        # Plain CMake build: an importable package in build/python/ (PYTHONPATH=build/python)
        set(DL_PY_PKG ${CMAKE_BINARY_DIR}/python/directedlouvain)
        set_target_properties(_core PROPERTIES
            LIBRARY_OUTPUT_DIRECTORY ${DL_PY_PKG}
            LIBRARY_OUTPUT_DIRECTORY_RELEASE ${DL_PY_PKG}
            LIBRARY_OUTPUT_DIRECTORY_DEBUG ${DL_PY_PKG})
        file(GLOB DL_PY_FILES CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/python/directedlouvain/*.py
                                                  ${PROJECT_SOURCE_DIR}/python/directedlouvain/*.pyi
                                                  ${PROJECT_SOURCE_DIR}/python/directedlouvain/py.typed)
        add_custom_command(TARGET _core POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different ${DL_PY_FILES} ${DL_PY_PKG}
            COMMENT "Copying the Python package next to the extension")
    endif()
endif()

# ---------------------------------------------------------------- tests
if(DL_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests/cpp)
endif()
