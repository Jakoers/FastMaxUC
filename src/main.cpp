#include "algo.hpp"

#include <iostream>
#include <fstream>
using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

void testGenColor(std::fstream &f)
{
    auto g     = buildFromFile_uncertain(f);
    auto order = getDegeneracyOrder(g.toTopkTauCore(1, 0.0),0.0);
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

    auto f      = fstream(argv[1], std::ios::in);
    auto g      = buildFromFile_uncertain(f);
    auto clique = searchMaximumKTauClique(g, 1, 0.65);
    for (auto v : clique)
    {
        cout << v << " ";
    }
    cout << endl;
    return 0;
}
