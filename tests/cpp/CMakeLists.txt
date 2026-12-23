# C++ unit tests (Catch2). Built from the root CMakeLists.txt:
#
#   cmake -B build -DDL_BUILD_TESTS=ON [-DDL_SANITIZE=ON]
#   cmake --build build -j
#   ctest --test-dir build --output-on-failure
#
# It can still be configured on its own (cmake -S tests/cpp -B build-tests): the core library
# is then compiled here.
cmake_minimum_required(VERSION 3.16)
if(NOT CMAKE_PROJECT_NAME)
    project(directedlouvain_tests CXX)
endif()

option(DL_SANITIZE "Build with ASan/UBSan" OFF)

include(FetchContent)
FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG        v3.4.0
    GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(Catch2)

set(DL_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/../..)

# Library under test: the root project's target, or compiled here when configured on its own
if(TARGET directedlouvain_core)
    add_library(dl_core ALIAS directedlouvain_core)
    set(DL_STANDALONE OFF)
else()
    add_library(dl_core STATIC ${DL_ROOT}/src/graph.cpp ${DL_ROOT}/src/community.cpp)
    target_include_directories(dl_core PUBLIC ${DL_ROOT}/include)
    target_compile_features(dl_core PUBLIC cxx_std_11)
    set(DL_STANDALONE ON)
endif()

add_executable(dl_unit_tests test_graph.cpp test_community.cpp test_rng.cpp)
target_link_libraries(dl_unit_tests PRIVATE dl_core Catch2::Catch2WithMain)
target_compile_features(dl_unit_tests PRIVATE cxx_std_17)
target_compile_definitions(dl_unit_tests PRIVATE DL_TEST_DATA="${DL_ROOT}/tests/data")

if(DL_SANITIZE AND DL_STANDALONE)   # in the root build, the sanitizer flags are already global
    foreach(t dl_core dl_unit_tests)
        target_compile_options(${t} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(${t} PRIVATE -fsanitize=address,undefined)
    endforeach()
endif()

include(CTest)
include(Catch)
catch_discover_tests(dl_unit_tests)
