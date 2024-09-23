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

using std::clock_t;
using std::vector;

void printTimeInfo(clock_t readBegin, clock_t readEnd)
{
    auto const algoStart = readBegin;

    auto printClkLn1 = [](char const *s, clock_t t)
    { cout << s << ":\t" << t * 1.0 / CLOCKS_PER_SEC << " s.\n"; };

    auto printClkLn2 = [&algoStart](char const *s, clock_t end, clock_t begin)
    {
        auto sec = 0.0;
        if (begin >= algoStart && end > algoStart)
            sec = (end - begin) * 1.0 / CLOCKS_PER_SEC;
        cout << s << ":\t" << sec << " s.\n";
    };
    auto fs = osFmtState(cout);
    cout << std::scientific;

    printClkLn2("readGraph", readEnd, readBegin);
    printClkLn2("kTauCore", degenStart, preStart);
    printClkLn2("degenerate", HeurDegenStart, degenStart);
    printClkLn2("HeurDegen", colorStart, HeurDegenStart);
    printClkLn2("coloring", HeurColorStart, colorStart);
    printClkLn2("HeurColor", trussStartTime, HeurColorStart);
    printClkLn2("EdgeSort", BBStart, trussStartTime);
    printClkLn2("Brch&Bnd", BBEnd, BBStart);
    printClkLn2("total time", BBEnd, preStart);
    printClkLn1("update time", updateTime);
    // printClkLn1("matrix time", matrixTime);
    cout << fs;
    return;
}

void printCliqueInfo(vector<vID_t> const &clique, UncertainGraph const &g)
{
    cout << "clique found:\t";
    for (auto v : clique) { cout << v << "\t"; }
    cout << "\n";

    cout << "clique colors:\t";
    for (auto v : clique) cout << g.color[v] << "\t";
    cout << "\n";

    cout << "core numbers:\t";
    for (auto v : clique) cout << g.topkCoreNumber[v] << "\t";
    cout << "\n";

    cout << "tau degrees:\t";
    for (auto v : clique) cout << g.edges[v].size() << "\t";
    cout << "\n";
}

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
    algoType algotype = algoType::core;

    char const *optString = "k:t:a:";
    int         opt;
    optind = 2;
    while ((opt = getopt(argc, argv, optString)) != -1)
    {
        switch (opt)
        {
            case 'k': k = atoi(optarg); break;
            case 't': tau = atof(optarg); break;
            case 'a': algotype = algoType(atoi(optarg)); break;
            default:
                cout << "unknown option: " << static_cast<char>(opt) << endl;
                break;
        }
    }

    auto n = g.V - 1;
    // cout << "begin" << endl;
    auto cliqueSet = searchMaximumKTauClique(g, k, tau, algotype);
    auto clique    = vector<vID_t>(cliqueSet.begin(), cliqueSet.end());
    sort(clique.begin(), clique.end());

    auto curTime       = time(NULL);
    auto curTimeStruct = localtime(&curTime);
    cout << "begin times:" << std::put_time(curTimeStruct, "%F %T") << "\n";

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";
    cout << "algotype: " << (algotype == algoType::core ? "core" : "truss")
         << "\n";
    if (auto_compare(clique, {g.V}))
    {
        cout << "no solution" << "\n";
        printTimeInfo(readBegin, readEnd);
        cout << endl;
        return 0;
    }
    // if (!isKTauClique(g, clique, k, tau)) { cout << "wrong answer!\n"; }
    // if (g.answerSize != -1
    //     && clique.size() != static_cast<size_t>(g.answerSize))
    // {
    //     cout << "not maximum clique! Maximum clique size is " << g.answerSize
    //          << "\n";
    // }

    printCliqueInfo(clique, g);
    printTimeInfo(readBegin, readEnd);

    cout << "maximum core number: " << g.maxCore << "\n";
    cout << "maximum color number: " << g.maxColor << "\n";
    cout << "core color: " << g.coreColor[g.maxCore] << "\n";
    cout << "Heuristic Size:" << HeuristicSize
         << ", Final Size:" << clique.size() << "\n";
    cout << "vertices size before reduction:" << n << "\n";
    cout << "vertices size after reduction:" << verticeSize_reduced << "\n";
    cout << "vertices size before B&B:" << verticeSize_beforeBB << "\n";
    cout << "iterations: " << iteration << "\n";

    cout << endl;

    return 0;
}
