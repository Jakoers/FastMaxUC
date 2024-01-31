#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;
using std::unordered_set;

static bool unordered_set_compare(verticeSet_t s1, verticeSet_t s2)
{
    if (s1.size() != s2.size())
        return false;

    for (auto i : s1)
    {
        if (s2.find(i) == s2.end())
            return false;
    }
    return true;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile(f);
    assert(g.verticesSize == 8);
    assert(g.getVertexDegree(1) == 4);
    assert(g.getVertexDegree(8) == 7);
    assert(unordered_set_compare(g.getVertexNeighbors(4), {3, 5, 6, 7, 8}));

    return 0;
}