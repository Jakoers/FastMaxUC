#include "algo.hpp"

#include <iostream>
#include <fstream>
#include <ctime>
using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

using std::vector;

// void testGenColor(std::fstream &f)
// {
//     auto g     = buildFromFile_uncertain(f);
//     auto order = getDegeneracyOrder(g.toTopkTauCore(1, 0.0), 0.0);
//     auto color = getColor(g, order);
//     for (auto v : order)
//     {
//         cout << v << " color:" << color[v] << "\n";
//     }
//     cout << endl;
// }

bool isKTauClique(UncertainGraph &g, vector<int> &vertices, int k, double tau)
{
    auto n = vertices.size();
    if (n < k)
        return false;

    auto p = 1.0;
    for (auto it = vertices.begin(); it != vertices.end(); it++)
    {
        for (auto jt = std::next(it); jt != vertices.end(); jt++)
        {
            if (auto kt = g.isNeighbor(*it, *jt); kt != g.edges[*it].end())
            {
                p *= kt->p;
                if (p < tau)
                    return false;
            }
            else if (kt = g.isNeighbor(*jt, *it); kt != g.edges[*jt].end())
            {
                p *= kt->p;
                if (p < tau)
                    return false;
            }
            else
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

    // auto f = fopen(argv[1], "r");
    // if (f == NULL)
    // {
    //     std::cerr << "Could not open file: " << argv[1] << std::endl;
    //     return -1;
    // }

    auto readBegin = clock();
    auto g         = readFromFile(argv[1]);
    auto readEnd   = clock();

    int    k   = atoi(argv[2]);
    double tau = atof(argv[3]);

    auto n = g.V - 1;
    // cout << "begin" << endl;
    auto clique = searchMaximumKTauClique(g, k, tau);

    auto curTime       = time(NULL);
    auto curTimeStruct = localtime(&curTime);
    cout << "begin time:" << curTimeStruct->tm_mon + 1 << "/"
         << curTimeStruct->tm_mday << " " << curTimeStruct->tm_hour << ":"
         << curTimeStruct->tm_min << ":" << curTimeStruct->tm_sec << "\n";

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";

    if (!isKTauClique(g, clique, k, tau))
    {
        cout << "wrong answer!\n";
    }
    if (g.answerSize != -1 && clique.size() != g.answerSize)
    {
        cout << "not maximum clique! Maximum clique size is " << g.answerSize
             << "\n";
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
        cout << g.topkCoreNumber[v] << "\t";
    cout << "\n";

    cout << "tau degrees:\t";
    for (auto v : clique)
        cout << g.edges[v].size() << "\t";
    cout << "\n";

    cout << "readGraph:\t" << (readEnd - readBegin) * 1.0 / CLOCKS_PER_SEC
         << "s.\n";
    cout << "kTauCore:\t"
         << (degenStartTime - preStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "degenerate:\t"
         << (colorStartTime - degenStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "coloring:\t"
         << (HeurStartTime1 - colorStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Heuristic1:\t"
         << (HeurStartTime2 - HeurStartTime1) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Heuristic2:\t"
         << (trussStartTime - HeurStartTime2) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "trussReduce:\t"
         << (BBStartTime - trussStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "Branch&Bound:\t"
         << (BBEndTime - BBStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << "total time:\t" << (BBEndTime - preStartTime) * 1.0 / CLOCKS_PER_SEC
         << "s.\n";
    cout << "Heuristic Size:" << HeuristicSize
         << ", Final Size:" << clique.size() << "\n";
    cout << "vertices size before reduction:" << n << "\n";
    cout << "vertices size after reduction:" << verticeSize_reduced << "\n";
    cout << "vertices size before B&B:" << verticeSize_beforeBB << "\n";
    cout << endl;

    return 0;
}
