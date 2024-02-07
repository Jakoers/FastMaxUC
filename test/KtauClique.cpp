#include "algo.hpp"

#include <iostream>
#include <fstream>
#include <cassert>
using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

bool isKTauClique(UncertainGraph &g, verticeSet_t &vertices, int k, double tau)
{
    auto n = vertices.size();
    if (n < k)
        return false;

    auto p = 1.0;
    for (auto it = vertices.begin(); it != vertices.end(); it++)
    {
        for (auto jt = std::next(it); jt != vertices.end(); jt++)
        {
            p *= g.getEdgeProbability(*it, *jt);
            if (p < tau)
                return false;
        }
    }
    return true;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    auto f = fstream(argv[1], std::ios::in);
    auto g = buildFromFile_uncertain(f);

    auto gt     = g;
    auto clique = searchMaximumKTauClique(gt, 1, 0.65);
    assert(isKTauClique(g, clique, 4, 0.65));

    gt     = g;
    clique = searchMaximumKTauClique(gt, 4, 0.59);
    assert(isKTauClique(g, clique, 5, 0.59));

    gt     = g;
    clique = searchMaximumKTauClique(gt, 1, 0.0);
    assert(isKTauClique(g, clique, 5, 0.59));
    return 0;
}
