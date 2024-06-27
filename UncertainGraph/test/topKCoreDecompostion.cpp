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
    // auto vertices   = g.topKTauCore(1, 0.81);
    g.topKTauCore(1, 0.81);
    auto degenOrder = g.topKCoreDecomposition(1, 0.81, g.vertices);
    int  n          = degenOrder.size();
    for (int i = 1; i < n; ++i)
    {
        assert(g.topkTauDegree[degenOrder[i - 1]] <=
               g.topkTauDegree[degenOrder[i]]);
    }
    return 0;
}