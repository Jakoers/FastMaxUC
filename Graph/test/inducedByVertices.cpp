#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;
using std::unordered_set;

static bool unordered_set_compare(unordered_set<id_t> s1,
                                  unordered_set<id_t> s2)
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
    auto  f = fstream(argv[1], std::ios::in);
    Graph g = buildFromFile(f);
    g.induceByVertices({3, 4, 5, 6, 7});
    assert(unordered_set_compare(g.getVertexNeighbors(8), {3, 4, 5, 6}));

    return 0;
}