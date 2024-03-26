#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;
using std::unordered_set;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile(f);
    g.induceByVertices({4, 5, 6, 7, 8});
    assert(auto_compare(g.getVertexNeighbors(8), {4, 5, 6, 7}));
    return 0;
}