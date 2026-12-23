/*! \file main.cpp
 *  \brief Header for class Graph (under [CSR](linktogithub) format)
 *         Base of the Directed Louvain community detection algorithm
 * 
 * ### Based on the articles:
 * + ["Fast unfolding of community hierarchies in large networks"](https://arxiv.org/abs/0803.0476)
 * Copyright (C) 2008 V. Blondel, J.-L. Guillaume, R. Lambiotte, E. Lefebvre
 * + ["Directed Louvain: maximizing modularity in directed networks"](https://hal.archives-ouvertes.fr/hal-01231784) 
 * N. Dugué, A.Perez 
 * This program must not be distributed without agreement of the above mentionned authors.
 *
 * ### Authors : 
 * + E. Lefebvre, adapted by J.-L. Guillaume 
 * + Adapted by Anthony Perez and Nicolas Dugué for handling directed graphs and modularity
 */

#include "../include/community.hpp"
#include "../include/utils.hpp" 
#include <chrono>
#include <memory>
#include <sstream>

static int run_main(int argc, char ** argv) {
    auto start = chrono::high_resolution_clock::now();
    parse_args(argc, argv);
    if (filename.empty()) {
        cerr << "Option -f|--file is required (input graph)" << endl;
        return EXIT_FAILURE;
    }

    // Creating Community object
    // unique_ptr: released even when run() throws (unreadable partition file)
    unique_ptr<Community> c(seed_given
        ? new Community(filename, precision, resolution, reproducibility, renumbering, randomized, seed)
        : new Community(filename, precision, resolution, reproducibility, renumbering, randomized));
    // The seed is always reported in random mode, so that any run can be replayed with -S
    if (c->is_randomized())
        cerr << "seed: " << c->get_seed() << endl;

    auto end = chrono::high_resolution_clock::now();
    // Displaying time (seconds) needed to renumber and load graph
    double time_taken = chrono::duration_cast<chrono::nanoseconds>(end - start).count();
    time_taken *= 1e-9;
    cerr << "loading graph in: " << fixed << time_taken << " seconds" << endl;
   
    // Computing communities and keeping the number of levels computed
    int levels = c->run(verbose, display_level, filename_part);
    // The last level of the hierarchical structure can be printed using the following
    //c->print_level(levels-1);

    cerr << levels << "computed" << endl;
    // Standard directed modularity (gamma = 1): the value to report, independent of the resolution
    cerr << "modularity: " << c->modularity() << endl;
    // Function actually optimised (equal to the above when gamma = 1)
    ostringstream gamma_str;
    gamma_str << c->get_gamma();
    cerr << "quality (gamma=" << gamma_str.str() << "): " << c->quality() << endl;
    end = chrono::high_resolution_clock::now();
    time_taken = chrono::duration_cast<chrono::nanoseconds>(end - start).count();
    time_taken *= 1e-9;
    cerr << "computing communities in: " << fixed << time_taken << setprecision(9) << " seconds" << endl;

    return EXIT_SUCCESS;
}

int main(int argc, char ** argv) {
    // Input errors (unreadable or malformed files) are exceptions: report them and exit with 1
    try {
        return run_main(argc, argv);
    } catch (const exception &e) {
        cerr << "Error: " << e.what() << endl;
    }
    return EXIT_FAILURE;
}
