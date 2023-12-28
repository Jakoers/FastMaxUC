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
    assert(graph.topKProbability(8, 3) == 0.9);
    return 0;
}