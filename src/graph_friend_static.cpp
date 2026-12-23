#include <sstream>
#include <stdexcept>
#include <climits>
#include <cerrno>
#include <cmath>
#include <cstdlib>

// ----------------------------------------------------------------------------
// Edge-list parsing (roadmap issue 20). Input errors are reported with exceptions
// (std::invalid_argument for a malformed file, std::runtime_error for a file that
// cannot be read): asserts disappear in Release builds, and pybind11 turns these
// exceptions into ValueError / RuntimeError on the Python side.
//
// Accepted line format: "src dest [weight] [ignored columns...]", fields separated by
// spaces and/or tabs, optional '\r' (CRLF files). Blank lines and lines whose first
// non-blank character is '#' or '%' (SNAP / Matrix Market comments) are skipped.
// ----------------------------------------------------------------------------

static const char *const FIELD_SEPARATORS = " \t\r\n\v\f";

[[noreturn]] static void input_error(const string &filename, size_t line_number, const string &message) {
    throw invalid_argument(filename + ":" + to_string(line_number) + ": " + message);
}

static unsigned int parse_node(const string &field, const string &filename, size_t line_number) {
    if (field.empty() || field.find_first_not_of("0123456789") != string::npos)
        input_error(filename, line_number, "invalid node identifier '" + field + "' (expected a non-negative integer)");
    errno = 0;
    unsigned long long value = strtoull(field.c_str(), nullptr, 10);
    if (errno == ERANGE || value > UINT_MAX)
        input_error(filename, line_number, "node identifier '" + field + "' is too large (maximum " + to_string(UINT_MAX) + ")");
    return static_cast<unsigned int>(value);
}

static double parse_weight(const string &field, const string &filename, size_t line_number) {
    char *end = nullptr;
    errno = 0;
    double value = strtod(field.c_str(), &end);
    if (end == field.c_str() || *end != '\0' || errno == ERANGE || !std::isfinite(value))
        input_error(filename, line_number, "invalid weight '" + field + "' (expected a finite number)");
    if (value < 0)
        input_error(filename, line_number, "negative weight '" + field + "' (directed modularity needs non-negative weights)");
    return value;
}

// Parses one line of an edge list. Returns false for a blank or comment line.
static bool parse_arc_line(const string &line, const string &filename, size_t line_number,
                           unsigned int &src, unsigned int &dest, double &weight, bool &has_weight) {
    vector<string> fields;
    size_t start = line.find_first_not_of(FIELD_SEPARATORS);
    if (start == string::npos || line[start] == '#' || line[start] == '%')
        return false;
    while (start != string::npos && fields.size() < 3) {
        size_t stop = line.find_first_of(FIELD_SEPARATORS, start);
        fields.push_back(line.substr(start, stop == string::npos ? string::npos : stop - start));
        start = stop == string::npos ? stop : line.find_first_not_of(FIELD_SEPARATORS, stop);
    }
    if (fields.size() < 2)
        input_error(filename, line_number, "expected \"src dest [weight]\", got '" + line + "'");
    src = parse_node(fields[0], filename, line_number);
    dest = parse_node(fields[1], filename, line_number);
    has_weight = fields.size() == 3;
    weight = has_weight ? parse_weight(fields[2], filename, line_number) : 1.;
    return true;
}


// This method adds node to the small or large int correspondance "map"
// A reference to a counter is given, which will be the number of nodes in the end
static void add_to_map(unsigned int node, unsigned int &cpt, vector<unsigned long> &correspondance, vector<int> &corres, map<unsigned long, unsigned int> &corres_big_ids, bool renumbering) {
    if(renumbering) {
        if (node < MAP_LIMIT) {
            if (corres[node] == -1) {
                corres[node] = cpt++;
                    correspondance.push_back(node);
            }
        } else {
            if(corres_big_ids.find(node) == corres_big_ids.end()) {
                corres_big_ids[node] = cpt++;
                    correspondance.push_back(node);
            }
        }
    }
    else if (cpt < node)
        cpt = node;
}

// This function returns the renumbered identifier of a given node
static inline unsigned int get_mapped_node(unsigned long int node, const vector<int>& corres, const map< unsigned long, unsigned int> &corres_big_ids, bool renumbering) {
    unsigned int mapped_node = node;
    if(renumbering) {
        if (node < MAP_LIMIT)
            mapped_node = corres[node];
        else
            mapped_node = corres_big_ids.at(node);
    }
    return mapped_node;
}

// This function builds the map for renumbering the input graph and returns cpt (the number of nodes)
// If reproducibility is set to true, the renumbered graph is written into a file under edgelist format: src dest (weight)
static unsigned int build_map(Graph &g, string filename, vector<unsigned long> &correspondance, vector<vector<pair<unsigned int,double> > > &LOUT, vector<vector<pair<unsigned int,double> > > &LIN, bool renumbering, bool reproducibility, bool verbose) {

    vector<int> corres(MAP_LIMIT,-1);
    map < unsigned long, unsigned int > corres_big_ids;
    if(renumbering && verbose)
        cerr << "renumbering graph..." << endl;
    ofstream foutput;
    if(reproducibility) {
        size_t name_size = filename.size();
        string name = filename.substr(0,name_size-4);
        string extension = filename.substr(name_size-4,name_size);
        string tmp=name+"_renum";
        tmp+=extension;
        foutput.open(tmp, fstream::out | fstream::binary);
    }

    ifstream finput;
    finput.open(filename, fstream:: in );
    if (!finput)
        throw runtime_error("cannot open input file '" + filename + "'");

    unsigned int cpt = 0;
    size_t number_of_arcs = 0;

    // Read the graph file to generate a map of node
    string line;
    size_t line_number = 0;
    unsigned int src = 0;
    unsigned int dest = 0;
    double weight = 1.;
    bool has_weight = false;
    while (getline(finput, line)) {
        if (!parse_arc_line(line, filename, ++line_number, src, dest, weight, has_weight))
            continue;
        ++number_of_arcs;
        add_to_map(src, cpt, correspondance, corres, corres_big_ids, renumbering);
        add_to_map(dest, cpt, correspondance, corres, corres_big_ids, renumbering);
    }
    if (finput.bad())
        throw runtime_error("error while reading input file '" + filename + "'");
    if (number_of_arcs == 0)
        throw invalid_argument("input file '" + filename + "' contains no arc");


    // If the graph is already renumbered the correspondance must be identity
    if(!renumbering) {
        // Number of nodes in that case is cpt+1
        ++cpt;
        for(unsigned int i = 0; i < cpt; ++i)
            correspondance.push_back(i);
    }

    LOUT.resize(cpt);
    LIN.resize(cpt);

    finput.clear();
    finput.seekg(0);
    line_number = 0;

    while (getline(finput, line)) {
        unsigned int map_src, map_dest;
        if (!parse_arc_line(line, filename, ++line_number, src, dest, weight, has_weight))
            continue;

        if (has_weight && !g.is_weighted())
            g.set_weighted(true);

        map_src = get_mapped_node(src, corres, corres_big_ids, renumbering);
        map_dest = get_mapped_node(dest, corres, corres_big_ids, renumbering);

        LOUT[map_src].push_back(make_pair(map_dest, weight));
        LIN[map_dest].push_back(make_pair(map_src, weight));

        if(reproducibility) {
            foutput << map_src << " " << map_dest;
            if (g.is_weighted())
                foutput << " " << weight;
            foutput << endl;
        }
    }

    if(reproducibility)
        foutput.close();

    return cpt;
}

// This method initializes all attributs of Graph object g from out- and in- adjacency lists LOUT and LIN
void init_attributes(Graph &g, vector<vector<pair<unsigned int,double> > > &LOUT, vector<vector<pair<unsigned int,double> > > &LIN, bool verbose) {
    if(verbose) {
        cerr << "initializing graph..." << endl;
        cerr << "number of nodes: " << g.nodes << endl;
    }

    // Building cumulative out-degree sequence
    g.outdegrees.resize(g.nodes);
    unsigned long int tot = 0;
    for (size_t i = 0; i < g.nodes; ++i) {
        tot += (unsigned long int) LOUT[i].size();
        g.outdegrees[i] = tot;
    }
    g.arcs = g.outdegrees[g.nodes - 1];
    g.outcoming_arcs.resize(g.arcs);

    if(g.weighted)
        g.outcoming_weights.resize(g.arcs);
    else
        g.outcoming_weights.resize(0);

    // Stocking out-neighbors and weights (if any)
    unsigned long int total_LOUT = 0;
    for (size_t i = 0; i < g.nodes; ++i) {
        for (auto edge : LOUT[i]) {
            g.outcoming_arcs[total_LOUT]=edge.first;
            if(g.weighted)
                g.outcoming_weights[total_LOUT]=edge.second;
            ++total_LOUT;
        }
    }

    // Releasing memory for efficiency purposes
    for (size_t i = 0; i < LOUT.size(); ++i) {
        LOUT[i].clear();
        vector < pair < unsigned int, double > > ().swap(LOUT[i]);
    }

    LOUT.clear();
    vector < vector < pair < unsigned int, double > > > ().swap(LOUT);

    // Building cumulative in-degree sequence
    g.indegrees.resize(g.nodes);
    tot = 0;
    for (size_t i = 0; i < g.nodes; ++i) {
        tot += (unsigned long int) LIN[i].size();
        g.indegrees[i] = tot;
    }
    g.incoming_arcs.resize(g.arcs);

    if(g.weighted)
        g.incoming_weights.resize(g.arcs);
    else
        g.incoming_weights.resize(0);

    // Stocking in-neighbors and weights (if any)
    unsigned long int total_LIN = 0;
    for (size_t i = 0; i < g.nodes; ++i) {
        for (auto edge : LIN[i]) {
            g.incoming_arcs[total_LIN]=edge.first;
            if(g.weighted)
                g.incoming_weights[total_LIN]=edge.second;
            ++total_LIN;
        }
    }

    // Releasing memory for efficiency purposes
    for (size_t i = 0; i < LIN.size(); ++i) {
        LIN[i].clear();
        vector < pair < unsigned int, double > > ().swap(LIN[i]);
    }

    LIN.clear();
    vector < vector < pair < unsigned int, double > > > ().swap(LIN);

    if(verbose)
        cerr << "number of arcs: " << g.arcs << endl;

    // Computing the total weight of the graph
    g.total_weight = 0.;

    for (unsigned int i = 0; i < g.nodes; ++i) {
        g.total_weight += g.weighted_out_degree(i);
    }

    if(verbose)
        cerr << "total weight: " << g.total_weight << endl << "done." << endl;
}
