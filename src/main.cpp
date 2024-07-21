#include "algo.hpp"
#include "tools.hpp"
#include "utils.hpp"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <ctime>
#include <getopt.h>

using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

using std::vector;

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    auto readBegin = clock();
    auto g         = readFromFile(argv[1]);
    auto readEnd   = clock();

    int      k        = 3;
    double   tau      = 1.0;
    algoType algotype = algoType::truss;

    const char *optString = "k:t:a:";
    int         opt;
    optind = 2;
    while ((opt = getopt(argc, argv, optString)) != -1)
    {
        switch (opt)
        {
            case 'k':
                k = atoi(optarg);
                break;
            case 't':
                tau = atof(optarg);
                break;
            case 'a':
                algotype = atoi(optarg) == 0 ? algoType::core : algoType::truss;
                break;
            default:
                cout << "unknown option: " << static_cast<char>(opt) << endl;
                break;
        }
    }

    auto n = g.V - 1;
    // cout << "begin" << endl;
    auto clique = searchMaximumKTauClique(g, k, tau, algotype);

    auto curTime       = time(NULL);
    auto curTimeStruct = localtime(&curTime);
    cout << "begin time:" << std::setfill('0') << std::setw(2)
         << curTimeStruct->tm_mon + 1 << "/" << std::setfill('0')
         << std::setw(2) << curTimeStruct->tm_mday << " " << std::setfill('0')
         << std::setw(2) << curTimeStruct->tm_hour << ":" << std::setfill('0')
         << std::setw(2) << curTimeStruct->tm_min << ":" << std::setfill('0')
         << std::setw(2) << curTimeStruct->tm_sec << "\n";

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";
    cout << "algotype: " << (algotype == algoType::core ? "core" : "truss")
         << "\n";
    if (auto_compare(clique, {g.V}))
    {
        cout << "no solution" << "\n";
        cout << std::scientific;
        cout << "total time:\t"
             << (BBEndTime - preStartTime) * 1.0 / CLOCKS_PER_SEC << "s.\n";
        cout << endl;
        return 0;
    }
    if (!isKTauClique(g, clique, k, tau))
    {
        cout << "wrong answer!\n";
    }
    if (g.answerSize != -1 &&
        clique.size() != static_cast<size_t>(g.answerSize))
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

    cout << "maximum core number: " << g.maxCore << "\n";
    cout << "maximum color number: " << g.maxColor << "\n";

    cout << std::scientific;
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
    cout << "iterations: " << iteration << "\n";
    cout << "update time: " << updateTime * 1.0 / CLOCKS_PER_SEC << "s.\n";
    cout << endl;

    return 0;
}
