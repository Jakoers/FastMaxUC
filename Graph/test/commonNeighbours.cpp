#include "Graph.hpp"

using namespace GraphNameSpace;

#include <iostream>
#include <fstream>
#include <cassert>
#include <algorithm>

using std::fstream;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile(f);

    assert(auto_compare(g.commonNeighbours(4, 5), {6, 7, 8}));

    return 0;
}