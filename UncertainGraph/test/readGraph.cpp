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
    auto g = readFromFile(argv[1]);
    assert(auto_compare(g.getVertexNeighbors(1),
                        {{2, 0.9}, {3, 0.9}, {7, 0.9}, {8, 0.9}}));
    assert(
        auto_compare(g.getVertexNeighbors(2), {{1, 0.9}, {3, 0.9}, {8, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(3),
                        {{1, 0.9}, {2, 0.9}, {4, 0.9}, {8, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(4),
                        {{6, 1.0}, {7, 1.0}, {3, 0.9}, {5, 0.9}, {8, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(5),
                        {{7, 1.0}, {8, 1.0}, {4, 0.9}, {6, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(6),
                        {{4, 1.0}, {8, 1.0}, {5, 0.9}, {7, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(7),
                        {{4, 1.0}, {5, 1.0}, {1, 0.9}, {6, 0.9}, {8, 0.9}}));
    assert(auto_compare(g.getVertexNeighbors(8), {{5, 1.0},
                                                  {6, 1.0},
                                                  {1, 0.9},
                                                  {2, 0.9},
                                                  {3, 0.9},
                                                  {4, 0.9},
                                                  {7, 0.9}}));
    return 0;
}