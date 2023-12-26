#include "UncertainGraph.hpp"
#include <iostream>
#include <fstream>

using std::fstream;

using std::cout;
using std::endl;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto           f = fstream(argv[1], std::ios::in);
    UncertainGraph graph;
    f >> graph;
    Vertex v{1};
    Vertex u{2};
    if (graph.edges[u][v] != 0.9)
        return 1;
    return 0;
}