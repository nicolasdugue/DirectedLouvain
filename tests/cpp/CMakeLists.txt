# C++ unit tests (Catch2). Standalone for now; roadmap issue 03 will hook it into a root CMakeLists.txt.
#
#   cmake -S tests/cpp -B build-tests -DCMAKE_BUILD_TYPE=Debug
#   cmake --build build-tests -j
#   ctest --test-dir build-tests --output-on-failure
#
# Options:
#   -DDL_SANITIZE=ON   build with AddressSanitizer + UndefinedBehaviorSanitizer
cmake_minimum_required(VERSION 3.16)
project(directedlouvain_tests CXX)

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

# Library sources under test (community.cpp / graph.cpp #include their *_friend_static.cpp files).
add_library(dl_core STATIC ${DL_ROOT}/src/graph.cpp ${DL_ROOT}/src/community.cpp)
target_include_directories(dl_core PUBLIC ${DL_ROOT}/include)
target_compile_features(dl_core PUBLIC cxx_std_11)

add_executable(dl_unit_tests test_graph.cpp test_community.cpp test_rng.cpp)
target_link_libraries(dl_unit_tests PRIVATE dl_core Catch2::Catch2WithMain)
target_compile_features(dl_unit_tests PRIVATE cxx_std_17)
target_compile_definitions(dl_unit_tests PRIVATE DL_TEST_DATA="${DL_ROOT}/tests/data")

if(DL_SANITIZE)
    foreach(t dl_core dl_unit_tests)
        target_compile_options(${t} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(${t} PRIVATE -fsanitize=address,undefined)
    endforeach()
endif()

include(CTest)
include(Catch)
catch_discover_tests(dl_unit_tests)
