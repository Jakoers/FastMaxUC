#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>
#include <functional>

using std::fstream;
using std::unordered_set;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile(f);
    assert(g.verticesSize == 8);
    assert(g.getVertexDegree(1) == 4);
    assert(g.getVertexDegree(8) == 7);
    assert(auto_compare(g.getVertexNeighbors(4), {3, 5, 6, 7, 8}));
    return 0;
}