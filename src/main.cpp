#include "algo.hpp"

#include <iostream>
#include <fstream>
#include <ctime>
using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

void testGenColor(std::fstream &f)
{
    auto g     = buildFromFile_uncertain(f);
    auto order = getDegeneracyOrder(g.toTopkTauCore(1, 0.0), 0.0);
    auto color = getColor(g, order);
    for (auto v : order)
    {
        cout << v << " color:" << color[v] << "\n";
    }
    cout << endl;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    auto   f         = fstream(argv[1], std::ios::in);
    int    k         = atoi(argv[2]);
    double tau       = atof(argv[3]);
    auto   g         = buildFromFile_uncertain(f);
    auto   startTime = clock();
    auto   clique    = searchMaximumKTauClique(g, k, tau);
    auto   endTime   = clock();
    for (auto v : clique)
    {
        cout << v << " ";
    }
    cout << "\n" << (endTime - startTime) * 1.0 / CLOCKS_PER_SEC << "s used.";
    cout << endl;
    return 0;
}
