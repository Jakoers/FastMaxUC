#include "UncertainGraph.hpp"
#include "utils.hpp"

#include <iostream>
#include <cassert>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

using std::vector;

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        cerr << "need file name" << endl;
        return -1;
    }
    auto         g = readFromFile(argv[1]);
    vector<bool> deleted(g.V, false);
    // assert(g.toptauTriangle(1, 2, 0.71) == 1);
    // assert(g.toptauTriangle(4, 5, 0.71) == 3);

    auto vertices = g.topKtauTruss(6, 0.01);
    for (auto v : vertices)
    {
        cout << v << "\t";
    }
    cout << endl;
    return 0;
}