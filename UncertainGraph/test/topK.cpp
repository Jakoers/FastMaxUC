#include "UncertainGraph.hpp"
#include <iostream>
#include <fstream>
#include <cassert>

using std::fstream;

using std::cout;
using std::endl;

using namespace GraphNameSpace;

void printSet(verticeSet_t s)
{
    for (auto v : s)
    {
        cout << v << " ";
    }
    cout << endl;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
        return -1;
    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile_uncertain(f);
    assert(g.topKProability(8, 3) == 0.9);
    g.toTopkTauCore(3, 0.81);
    // printSet(core);
    assert(auto_compare(g.vertices, {4, 5, 6, 7, 8}));
    // g.induceByVertices(core);
    for (auto v : getDegeneracyOrder(g,0.81))
    {
        cout << v << " ";
    }
    cout << endl;
    return 0;
}