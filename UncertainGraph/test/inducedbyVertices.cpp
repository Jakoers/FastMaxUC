#include "UncertainGraph.hpp"
#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;

using std::cout;
using std::endl;

using UncertainGraph::Graph;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto  f = fstream(argv[1], std::ios::in);
    Graph graph(8);
    f >> graph;
    auto g = graph.induceByVertices({1, 2, 3, 4, 8});
    assert(g.topKProbability(8, 3) == 0.9 * 0.9 * 0.9);
    return 0;
}