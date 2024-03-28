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

    // auto f = fstream(argv[1], std::ios::in);
    auto f = fopen64(argv[1], "r");
    // if (!f.good())
    if (f == NULL)
    {
        std::cerr << "Could not open file: " << argv[1] << std::endl;
        return -1;
    }
    int    k         = atoi(argv[2]);
    double tau       = atof(argv[3]);
    auto   readBegin = clock();
    auto   g         = buildFromFile_uncertain(f);
    auto   readEnd   = clock();
    auto   n         = g.vertices.size();
    auto   clique    = searchMaximumKTauClique(g, k, tau);

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";

    if (!isKTauClique(g, clique, k, tau))
    {
        cout << "wrong answer!\n";
    }

    cout << "clique found:\t";
    for (auto v : clique)
    {
        cout << v << "\t";
    }
    cout << "\n";

    cout << "clique colors:\t";
    for (auto v : clique)
        cout << g.color[v] << "\t";
    cout << "\n";

    cout << "core numbers:\t";
    for (auto v : clique)
        cout << g.topk_tau_core_number[v] << "\t";
    cout << "\n";

    cout << "tau degrees:\t";
    for (auto v : clique)
        cout << g.topk_tau_core_degree[v] << "\t";
    cout << "\n";

    cout << "readGraph:\t" << (readEnd - readBegin) * 1.0 / CLOCKS_PER_SEC
         << "s.\n";
    cout << "kTauCore:\t"
         << (degenStartTime - preStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "degenerate:\t"
         << (DAGStartTime - degenStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "changedtoDAG:\t"
         << (colorStartTime - DAGStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "coloring:\t"
         << (HeurStartTime - colorStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Heuristic:\t"
         << (BBStartTime - HeurStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Branch&Bound:\t"
         << (BBEndTime - BBStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "total time:\t" << (BBEndTime - preStartTime) * 1.0 / CLOCKS_PER_SEC
         << "s.\n";
    cout << "Heuristic Size:" << HeuristicSize
         << ", Final Size:" << clique.size() << "\n";
    cout << "vertices size before reduction:" << n << "\n";
    cout << "vertices size after reduction:" << verticeSize_reduced << "\n";
    cout << endl;

    return 0;
}
