// Portable randomness and seeds (roadmap issue 02).
//
// The expected values below are FROZEN: they must be identical with libstdc++, libc++ and
// MSVC. If one of these tests fails on a platform, results for a given --seed differ there.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <map>
#include <vector>

#include "community.hpp"
#include "rng.hpp"
#include "test_helpers.hpp"

namespace {
constexpr int kNoDisplay = -3;
}

TEST_CASE("mt19937_64 is the standard generator", "[rng]") {
    // Required by the C++ standard ([rand.predef]): 10000th output for the default seed
    dl::rng_t standard;
    standard.discard(9999);
    CHECK(standard() == 9981545732273789042ULL);

    dl::rng_t seeded(42);
    CHECK(seeded() == 13930160852258120406ULL);
}

TEST_CASE("portable_shuffle gives a frozen permutation for a given seed", "[rng]") {
    dl::rng_t rng(42);
    std::vector<int> v = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    dl::portable_shuffle(v, rng);
    CHECK(v == std::vector<int>{1, 7, 9, 0, 3, 8, 4, 2, 5, 6});
}

TEST_CASE("portable_shuffle is a permutation and edge cases are safe", "[rng]") {
    dl::rng_t rng(7);
    std::vector<int> empty, one = {5};
    dl::portable_shuffle(empty, rng);
    dl::portable_shuffle(one, rng);
    CHECK(empty.empty());
    CHECK(one == std::vector<int>{5});

    std::vector<int> v(1000);
    for (int i = 0; i < 1000; ++i) v[i] = i;
    dl::portable_shuffle(v, rng);
    std::vector<int> sorted = v;
    std::sort(sorted.begin(), sorted.end());
    for (int i = 0; i < 1000; ++i) REQUIRE(sorted[i] == i);
    CHECK(v != sorted);
}

TEST_CASE("bounded_random stays in range and covers it", "[rng]") {
    dl::rng_t rng(1);
    std::map<uint64_t, int> counts;
    for (int i = 0; i < 6000; ++i) {
        uint64_t x = dl::bounded_random(rng, 6);
        REQUIRE(x < 6);
        ++counts[x];
    }
    REQUIRE(counts.size() == 6);
    for (const auto &kv : counts) CHECK(kv.second > 800);  // ~1000 each
    CHECK(dl::bounded_random(rng, 1) == 0);
}

TEST_CASE("a seed fully determines a random run", "[community][seed]") {
    dltest::TempDir tmp;
    std::string graph = tmp.copy_data("eu_core.txt");

    Community a(graph, 0.0001, 1.0, false, true, true, 12345);
    Community b(graph, 0.0001, 1.0, false, true, true, 12345);
    CHECK(a.get_seed() == 12345);
    a.run(false, kNoDisplay, "");
    b.run(false, kNoDisplay, "");
    CHECK(a.get_last_level() == b.get_last_level());
    CHECK(a.modularity() == b.modularity());

    // Without a seed, one is drawn and reported: replaying it gives the same run
    Community drawn(graph, 0.0001, 1.0, false, true, true);
    Community replay(graph, 0.0001, 1.0, false, true, true, drawn.get_seed());
    drawn.run(false, kNoDisplay, "");
    replay.run(false, kNoDisplay, "");
    CHECK(drawn.get_last_level() == replay.get_last_level());
}

TEST_CASE("different seeds explore different partitions", "[community][seed]") {
    dltest::TempDir tmp;
    std::string graph = tmp.copy_data("eu_core.txt");
    std::vector<std::map<unsigned int, unsigned int>> found;
    for (uint64_t seed = 0; seed < 10; ++seed) {
        Community c(graph, 0.0001, 1.0, false, true, true, seed);
        c.run(false, kNoDisplay, "");
        found.push_back(c.get_last_level());
    }
    std::sort(found.begin(), found.end());
    CHECK(std::unique(found.begin(), found.end()) - found.begin() >= 2);
}
