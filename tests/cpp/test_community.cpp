// Unit tests of class Community (modularity, deterministic run, levels).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <map>
#include <set>
#include <type_traits>

#include "community.hpp"
#include "test_helpers.hpp"

using Catch::Approx;

namespace {

constexpr int kNoDisplay = -3;  // run(): only -1 (whole tree) and -2 (last level) print, and level k >= 1

// Groups of original labels of a "label -> community" map, independent of community ids.
std::set<std::set<unsigned>> groups(const std::map<unsigned int, unsigned int> &partition) {
    std::map<unsigned, std::set<unsigned>> by_comm;
    for (const auto &kv : partition) by_comm[kv.second].insert(kv.first);
    std::set<std::set<unsigned>> result;
    for (const auto &kv : by_comm) result.insert(kv.second);
    return result;
}

}  // namespace

TEST_CASE("modularity of the singleton partition", "[community][modularity]") {
    dltest::TempDir tmp;

    SECTION("unweighted, hand computed") {
        // sinks_sources: m = 8, no self-loop -> Q = - sum_u d_out(u) d_in(u) / m^2
        // d_out = (1,1,2,1,1,1,1), d_in = (1,1,1,3,1,1,0) -> sum = 1+1+2+3+1+1+0 = 9 -> Q = -9/64
        Community c(tmp.copy_data("sinks_sources.txt"), 0.0001, 1.0, false, true, false);
        CHECK(c.modularity() == Approx(-9.0 / 64.0));
    }

    SECTION("weighted with self-loops (GitHub issue #11 graph)") {
        // Same value as the undirected Louvain of Blondel et al. on the symmetrised graph: -0.172653...
        Community c(tmp.copy_data("issue11_selfloops_weighted.txt"), 0.0001, 1.0, false, true, false);
        CHECK(c.modularity() == Approx(-0.1726530612244898).epsilon(1e-12));
    }
}

TEST_CASE("modularity(gamma) and quality() (roadmap issue 01)", "[community][modularity][gamma]") {
    dltest::TempDir tmp;

    SECTION("singleton partition: Q^gamma = -gamma * sum_u d_out(u) d_in(u) / m^2") {
        // sinks_sources: sum_u d_out(u) d_in(u) = 9, m = 8, no self-loop
        Community c(tmp.copy_data("sinks_sources.txt"), 0.0001, 0.5, false, true, false);
        CHECK(c.modularity() == Approx(-9.0 / 64.0));          // default: standard Q_d (gamma = 1)
        CHECK(c.modularity(1.0) == Approx(-9.0 / 64.0));
        CHECK(c.modularity(0.5) == Approx(-4.5 / 64.0));
        CHECK(c.modularity(2.0) == Approx(-18.0 / 64.0));
        CHECK(c.quality() == Approx(c.modularity(0.5)));      // the optimised function uses the constructor's gamma
        CHECK(c.get_gamma() == 0.5);
        CHECK(c.quality_name() == "quality (gamma=0.5)");
    }

    SECTION("two triangles, gamma = 0.5") {
        // Partition {0,1,2},{3,4,5}: inner weight 12/13; d_out = (7, 6), d_in = (6, 7), m = 13
        // Q^0.5 = 12/13 - 0.5 * 84/169 = 114/169 ; Q (gamma = 1) = 72/169
        Community c(tmp.copy_data("two_triangles_one_way.txt"), 0.0001, 0.5, false, true, false);
        c.run(false, kNoDisplay, "");
        REQUIRE(groups(c.get_last_level()) == std::set<std::set<unsigned>>{{0, 1, 2}, {3, 4, 5}});
        CHECK(c.quality() == Approx(114.0 / 169.0).epsilon(1e-12));
        CHECK(c.modularity() == Approx(72.0 / 169.0).epsilon(1e-12));
    }

    SECTION("gamma = 1: quality() is the modularity") {
        Community c(tmp.copy_data("karate_weighted.txt"), 0.0001, 1.0, false, true, false);
        c.run(false, kNoDisplay, "");
        CHECK(c.quality() == c.modularity());
        CHECK(c.quality_name() == "modularity");
    }
}

TEST_CASE("deterministic run finds the two triangles", "[community][run]") {
    dltest::TempDir tmp;
    Community c(tmp.copy_data("two_triangles_one_way.txt"), 0.0001, 1.0, false, true, false);
    int levels = c.run(false, kNoDisplay, "");

    CHECK(levels == 2);
    CHECK(groups(c.get_last_level()) == std::set<std::set<unsigned>>{{0, 1, 2}, {3, 4, 5}});
    // Q = 2*(6/13) - (7*6 + 6*7)/13^2 = 72/169
    CHECK(c.modularity() == Approx(72.0 / 169.0).epsilon(1e-12));
}

TEST_CASE("non-random runs are deterministic", "[community][run]") {
    dltest::TempDir tmp;
    std::string file = tmp.copy_data("karate_weighted.txt");
    Community a(file, 0.0001, 1.0, false, true, false);
    Community b(file, 0.0001, 1.0, false, true, false);
    int la = a.run(false, kNoDisplay, "");
    int lb = b.run(false, kNoDisplay, "");
    REQUIRE(la == lb);
    for (int l = 0; l < la; ++l) CHECK(a.get_level(l) == b.get_level(l));
    CHECK(a.modularity() == b.modularity());
}

TEST_CASE("every level covers all original labels", "[community][levels]") {
    dltest::TempDir tmp;
    Community c(tmp.copy_data("big_ids.txt"), 0.0001, 1.0, false, true, false);
    int levels = c.run(false, kNoDisplay, "");
    for (int l = 0; l < levels; ++l) {
        auto level = c.get_level(l);
        std::set<unsigned> labels;
        for (const auto &kv : level) labels.insert(kv.first);
        CHECK(labels == std::set<unsigned>{10000001, 20000002, 30000003, 40000004, 50000005, 60000006});
    }
}

TEST_CASE("constructor from a Graph object equals constructor from file", "[community]") {
    dltest::TempDir tmp;
    std::string file = tmp.copy_data("karate_weighted.txt");
    Graph g(file, false, true);
    Community from_graph(g, 0.0001, 1.0, false, true, false);
    Community from_file(file, 0.0001, 1.0, false, true, false);
    CHECK(from_graph.modularity() == from_file.modularity());
    int l1 = from_graph.run(false, kNoDisplay, "");
    int l2 = from_file.run(false, kNoDisplay, "");
    REQUIRE(l1 == l2);
    CHECK(from_graph.get_last_level() == from_file.get_last_level());
}

// Roadmap issue 20c: ownership of the graphs held by Community.

TEST_CASE("destroying a Community whose run() was never called", "[community][ownership]") {
    // community_graph is only allocated in run(): it used to be deleted uninitialised (segfault).
    dltest::TempDir tmp;
    { Community c(tmp.copy_data("sinks_sources.txt"), 0.0001, 1.0, false, true, false); }
    { Graph g(tmp.copy_data("karate_weighted.txt"), false, true); Community c(g, 0.0001, 1.0, false, true, false); }
    SUCCEED("no crash");
}

TEST_CASE("a Community cannot be copied", "[community][ownership]") {
    // The implicit copy shared the raw owning pointers: Community c2 = c; ended in a double delete.
    static_assert(!std::is_copy_constructible<Community>::value, "Community must not be copyable");
    static_assert(!std::is_copy_assignable<Community>::value, "Community must not be copy-assignable");
    SUCCEED();
}

TEST_CASE("run() twice on the same object gives the same result", "[community][ownership][run]") {
    // The second run() used to leak the last aggregated graph (seen by LSan in the sanitized build),
    // to append to the levels of the first run (so get_level() kept returning them) and to continue
    // the random sequence instead of replaying it.
    dltest::TempDir tmp;
    std::string file = tmp.copy_data("karate_weighted.txt");

    SECTION("random order, fixed seed") {
        Community c(file, 0.0001, 1.0, false, true, true, 42);
        int l1 = c.run(false, kNoDisplay, "");
        std::vector<std::map<unsigned int, unsigned int>> first;
        for (int l = 0; l < l1; ++l) first.push_back(c.get_level(l));
        double q1 = c.modularity();

        int l2 = c.run(false, kNoDisplay, "");
        REQUIRE(l2 == l1);
        for (int l = 0; l < l2; ++l) CHECK(c.get_level(l) == first[l]);
        CHECK(c.modularity() == q1);

        // ... and the same as a fresh object with the same seed
        Community fresh(file, 0.0001, 1.0, false, true, true, 42);
        REQUIRE(fresh.run(false, kNoDisplay, "") == l1);
        CHECK(fresh.get_last_level() == first.back());
        CHECK(fresh.modularity() == q1);
    }

    SECTION("deterministic order, many runs") {
        Community c(file, 0.0001, 1.0, false, true, false);
        int l1 = c.run(false, kNoDisplay, "");
        auto last = c.get_last_level();
        for (int i = 0; i < 5; ++i) {
            CHECK(c.run(false, kNoDisplay, "") == l1);
            CHECK(c.get_last_level() == last);
        }
    }

    SECTION("levels are complete and consistent after the second run") {
        Community c(tmp.copy_data("two_triangles_one_way.txt"), 0.0001, 1.0, false, true, false);
        c.run(false, kNoDisplay, "");
        CHECK(c.run(false, kNoDisplay, "") == 2);
        CHECK(groups(c.get_last_level()) == std::set<std::set<unsigned>>{{0, 1, 2}, {3, 4, 5}});
        CHECK(c.modularity() == Approx(72.0 / 169.0).epsilon(1e-12));
    }
}
