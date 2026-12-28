// Unit tests of class Graph (CSR storage, degrees, self-loops, renumbering, binary I/O).
//
// Tags:
//   [!shouldfail]  known bug, deterministic: the test passes while the bug exists and
//                  FAILS once it is fixed -> remove the tag in the fixing PR.
//   [.known-bug]   known bug with undefined behaviour (non-deterministic): hidden,
//                  run explicitly with `dl_unit_tests "[.known-bug]"`.
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <set>
#include <utility>

#include "graph.hpp"
#include "test_helpers.hpp"

using Catch::Approx;

namespace {

// Out-arcs (u -> v) read through the CSR accessors.
std::multiset<std::pair<unsigned, unsigned>> out_arcs(Graph &g) {
    std::multiset<std::pair<unsigned, unsigned>> arcs;
    for (unsigned u = 0; u < g.get_nodes(); ++u) {
        size_t p = g.out_neighbors(u);
        for (unsigned i = 0; i < g.out_degree(u); ++i) arcs.insert({u, g.get_out_neighbor(p + i)});
    }
    return arcs;
}

std::multiset<std::pair<unsigned, unsigned>> in_arcs_reversed(Graph &g) {
    std::multiset<std::pair<unsigned, unsigned>> arcs;
    for (unsigned v = 0; v < g.get_nodes(); ++v) {
        size_t p = g.in_neighbors(v);
        for (unsigned i = 0; i < g.in_degree(v); ++i) arcs.insert({g.get_in_neighbor(p + i), v});
    }
    return arcs;
}

}  // namespace

TEST_CASE("unweighted edgelist: sizes and degrees", "[graph]") {
    dltest::TempDir tmp;
    // sinks_sources: 0->1->2->0, 3->4->5->3, 2->3, 6->3
    Graph g(tmp.copy_data("sinks_sources.txt"), false, true);

    CHECK_FALSE(g.is_weighted());
    CHECK(g.get_nodes() == 7);
    CHECK(g.get_arcs() == 8);
    CHECK(g.get_total_weight() == Approx(8.0));

    unsigned total_out = 0, total_in = 0;
    for (unsigned u = 0; u < g.get_nodes(); ++u) {
        total_out += g.out_degree(u);
        total_in += g.in_degree(u);
        CHECK(g.weighted_out_degree(u) == Approx(g.out_degree(u)));
        CHECK(g.weighted_in_degree(u) == Approx(g.in_degree(u)));
    }
    CHECK(total_out == 8);
    CHECK(total_in == 8);
}

TEST_CASE("CSR in-arcs are exactly the reversed out-arcs", "[graph]") {
    dltest::TempDir tmp;
    for (const char *name : {"sinks_sources.txt", "karate_weighted.txt", "issue11_selfloops_weighted.txt", "big_ids.txt"}) {
        INFO(name);
        Graph g(tmp.copy_data(name), false, true);
        CHECK(out_arcs(g) == in_arcs_reversed(g));
    }
}

TEST_CASE("weighted edgelist: weighted degrees and total weight", "[graph]") {
    dltest::TempDir tmp;
    Graph g(tmp.copy_data("issue11_selfloops_weighted.txt"), false, true);

    REQUIRE(g.is_weighted());
    CHECK(g.get_nodes() == 4);
    CHECK(g.get_arcs() == 10);
    CHECK(g.get_total_weight() == Approx(35.0));

    double sum_out = 0, sum_in = 0;
    for (unsigned u = 0; u < g.get_nodes(); ++u) {
        sum_out += g.weighted_out_degree(u);
        sum_in += g.weighted_in_degree(u);
        CHECK(g.weighted_degree(u) == Approx(g.weighted_out_degree(u) + g.weighted_in_degree(u)));
    }
    CHECK(sum_out == Approx(35.0));
    CHECK(sum_in == Approx(35.0));
}

TEST_CASE("self-loops count once in out- and in-degree", "[graph][selfloops]") {
    dltest::TempDir tmp;
    // Node labels are kept (first-appearance renumbering keeps 0..3 here): 0->0 weight 3, 3->3 weight 1.
    Graph g(tmp.copy_data("issue11_selfloops_weighted.txt"), false, true);
    const auto &labels = g.get_correspondance();
    for (unsigned u = 0; u < g.get_nodes(); ++u) {
        INFO("original label " << labels[u]);
        if (labels[u] == 0) {
            CHECK(g.count_selfloops(u) == Approx(3.0));
            CHECK(g.weighted_out_degree(u) == Approx(4.0));  // 0->0 (3) + 0->1 (1)
            CHECK(g.weighted_in_degree(u) == Approx(4.0));   // 0->0 (3) + 1->0 (1)
        } else if (labels[u] == 3) {
            CHECK(g.count_selfloops(u) == Approx(1.0));
        } else {
            CHECK(g.count_selfloops(u) == Approx(0.0));
        }
    }
}

TEST_CASE("renumbering maps large non-contiguous labels to 0..n-1", "[graph][renumbering]") {
    dltest::TempDir tmp;
    Graph g(tmp.copy_data("big_ids.txt"), false, true);
    CHECK(g.get_nodes() == 6);
    std::set<unsigned long> labels(g.get_correspondance().begin(), g.get_correspondance().end());
    CHECK(labels == std::set<unsigned long>{10000001, 20000002, 30000003, 40000004, 50000005, 60000006});
}

TEST_CASE("without renumbering, contiguous labels are kept as is", "[graph][renumbering]") {
    dltest::TempDir tmp;
    Graph g(tmp.copy_data("karate_weighted.txt"), false, false);
    CHECK(g.get_nodes() == 34);
    for (unsigned u = 0; u < g.get_nodes(); ++u) CHECK(g.get_correspondance()[u] == u);
}

TEST_CASE("binary file round trip (unweighted)", "[graph][io]") {
    dltest::TempDir tmp;
    Graph g(tmp.copy_data("big_ids.txt"), false, true);
    g.write(tmp.path("copy.bin"));
    Graph h(tmp.path("copy.bin"), false, true);

    CHECK(h.get_nodes() == g.get_nodes());
    CHECK(h.get_arcs() == g.get_arcs());
    CHECK(h.get_total_weight() == Approx(g.get_total_weight()));
    CHECK(h.get_correspondance() == g.get_correspondance());
    CHECK(out_arcs(h) == out_arcs(g));
    CHECK(in_arcs_reversed(h) == in_arcs_reversed(g));
}

TEST_CASE("KNOWN BUG: binary file round trip loses the weighted flag", "[graph][io][!shouldfail]") {
    dltest::TempDir tmp;
    Graph g(tmp.copy_data("karate_weighted.txt"), false, true);
    REQUIRE(g.is_weighted());
    g.write(tmp.path("copy.bin"));
    Graph h(tmp.path("copy.bin"), false, true);
    CHECK(h.is_weighted());
    CHECK(h.get_total_weight() == Approx(g.get_total_weight()));
}

// Roadmap issue 18: the accessors used to return unsigned int (0.5 -> 0, 2.5 -> 2).
TEST_CASE("weighted neighbour accessors do not truncate non-integer weights", "[graph]") {
    dltest::TempDir tmp;
    Graph g(tmp.write("half.txt", "0 1 0.5\n1 0 2.5\n"), false, true);
    REQUIRE(g.is_weighted());
    double sum = 0, sum_in = 0;
    for (unsigned u = 0; u < g.get_nodes(); ++u) {
        size_t p = g.out_neighbors(u);
        for (unsigned i = 0; i < g.out_degree(u); ++i) sum += g.get_weighted_out_neighbor(p + i);
        size_t p_in = g.in_neighbors(u);
        for (unsigned i = 0; i < g.in_degree(u); ++i) sum_in += g.get_weighted_in_neighbor(p_in + i);
    }
    CHECK(sum == Approx(3.0));
    CHECK(sum_in == Approx(3.0));
}

TEST_CASE("KNOWN BUG: adjacency-list constructors leave the weighted flag uninitialised", "[graph][.known-bug]") {
    std::vector<std::vector<std::pair<unsigned int, double>>> adj = {{{1, 0.5}}, {{0, 2.0}}};
    Graph g(adj, false, false, false, true);
    CHECK(g.is_weighted());
    CHECK(g.get_total_weight() == Approx(2.5));

    std::vector<std::vector<unsigned int>> adj_unweighted = {{1}, {0}};
    Graph h(adj_unweighted, false, false, false, false);
    CHECK_FALSE(h.is_weighted());
}
