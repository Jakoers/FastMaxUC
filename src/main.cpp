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

    auto   f      = fstream(argv[1], std::ios::in);
    int    k      = atoi(argv[2]);
    double tau    = atof(argv[3]);
    auto   g      = buildFromFile_uncertain(f);
    auto   clique = searchMaximumKTauClique(g, k, tau);

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";

    if (!isKTauClique(g, clique, k, tau))
    {
        cout << "wrong answer!\n";
    }

    cout << "clique found:";
    for (auto v : clique)
    {
        cout << v << " ";
    }
    cout << "\nPreprocessing :"
         << (HeurStartTime - preStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Heuristic :"
         << (BBStartTime - HeurStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "BB :" << (BBEndTime - BBStartTime) * 1.0 / CLOCKS_PER_SEC
         << "s.\n";
    cout << "Heuristic Size:" << HeuristicSize
         << " Final Size:" << clique.size() << endl;

    return 0;
}
