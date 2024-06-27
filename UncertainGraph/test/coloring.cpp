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

    int    k   = 1;
    double tau = 0.81;
    auto   g   = readFromFile(argv[1]);
    // auto   vertices   = g.topKTauCore(k, tau);
    g.topKTauCore(k, tau);
    auto degenOrder = g.topKCoreDecomposition(k, tau, g.vertices);
    g.coloring(degenOrder);

    for (auto i = 1U; i < g.V; i++)
    {
        cout << "vertex:" << i << " color:" << g.color[i] << "\n";
    }
    cout << endl;
    return 0;
}