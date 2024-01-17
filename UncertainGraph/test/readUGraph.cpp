#include "UncertainGraph.hpp"
#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;

using std::cout;
using std::endl;

using namespace GraphNameSpace;

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto  f = fstream(argv[1], std::ios::in);
    UncertainGraph g = buildFromFile_uncertain(f);
    assert(g.getEdgeProability(1, 2) == 0.9);
    return 0;
}