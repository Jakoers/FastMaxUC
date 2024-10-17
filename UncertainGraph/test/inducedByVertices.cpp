#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <iostream>
#include <cassert>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;
int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        cerr << "need file name" << endl;
        return -1;
    }
    auto             g        = readFromFile(argv[1]);
    // std::vector<int> vertices = {1, 2, 4, 5, 6};
    g.inducedByVertice({1, 2, 4, 5, 6});
    assert(auto_compare(g.getVertexNeighbors(1), {{2, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(2), {{1, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(3), {}));
    assert(auto_compare(g.getVertexNeighbors(4), {{6, 1.0}, {5, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(5), {{4, 0.9}, {6, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(6), {{4, 1.0}, {5, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(7), {}));
    assert(auto_compare(g.getVertexNeighbors(8), {}));
    return 0;
}