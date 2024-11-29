#include "algo.hpp"
#include "tools.hpp"
#include "utils.hpp"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <ctime>
#include <string_view>
#include <getopt.h>

#include <cmath>

#include <limits>

using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

using std::clock_t;
using std::string_view;
using std::vector;

Timer totalTime;
Timer readGraphTimer;

constexpr bool isCSV = true;

void printClkLn1(char const *s, clock_t t)
{
    cout << s << ":\t" << t * 1.0 / CLOCKS_PER_SEC << " s.\n";
    return;
}

void printClkLn1(string_view const s, Timer t)
{
    cout << s << ":\t" << t << "s\n";
}

void printTimeInfo(UncertainGraph const &g)
{
    auto fs = osFmtState(cout);
    cout << std::scientific;

    printClkLn1("readGraph", readGraphTimer);
    printClkLn1("calDegree", calDgreeTime);
    printClkLn1("HeurDegree", heurDgrTime);
    printClkLn1("Decompose", decompTime);
    printClkLn1("HeurDegen", heurDgnTime);
    printClkLn1("coloring", coloringTime);
    printClkLn1("HeurColor", heurColorTime);
    printClkLn1("EdgeSort", trussTime);
    printClkLn1("Brch&Bnd", brchBndTime);
    printClkLn1("total time", totalTime);
    printClkLn1("upd time", updateTime);
    // printClkLn1("matrix time", matrixTime);

    printClkLn1("egotime", g.EGOtime);
    printClkLn1("getVert", g.getVerticesTime);
    printClkLn1("copyEdge", g.copyEdgeTime);
    printClkLn1("calUpBnd", g.UBTime);
    printClkLn1("otherinfo", g.otherTime);
    cout << fs;
    return;
}

void printCliqueInfo(vector<vID_t> const &clique, UncertainGraph const &g)
{
    cout << "clique found:\t";
    for (auto v : clique) { cout << v << "\t"; }
    cout << "\n";

    if (g.color.size() == g.V)
    {
        cout << "clique colors:\t";
        for (auto v : clique) cout << g.color[v] << "\t";
        cout << "\n";
    }

    if (g.topkCoreNumber.size() == g.V)
    {
        cout << "core numbers:\t";
        for (auto v : clique) cout << g.topkCoreNumber[v] << "\t";
        cout << "\n";
    }

    cout << "tau degrees:\t";
    for (auto v : clique) cout << g.topkTauDegree[v] << "\t";
    cout << "\n";
}

void printCSVInfo(string_view &filePath, size_t ansSize)
{
    auto fs = osFmtState(cout);
    cout << std::scientific;

    cout << filePath << "," << ansSize << "," << totalTime.elapsedTime() << ","
         << iteration << "\n";

    cout << fs;
    return;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    readGraphTimer.start();
    auto g = readFromFile(argv[1]);
    readGraphTimer.stop();

    auto     k        = 1;
    auto     tau      = std::numeric_limits<double>::min();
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
    totalTime.start();
#ifdef LOGPROB
    auto clique = searchMaximumKTauClique(g, k, std::log(tau), algotype);
#else
    auto clique = searchMaximumKTauClique(g, k, tau, algotype);
#endif
    totalTime.stop();
    // auto clique = vector<vID_t>(cliqueSet.begin(), cliqueSet.end());
    sort(clique.begin(), clique.end());

    auto      curTime = time(NULL);
    struct tm curTimeStruct_s;
    auto      curTimeStruct = localtime_r(&curTime, &curTimeStruct_s);
    if constexpr (isCSV)
    {
        auto filePath = string_view(argv[1]);
        filePath      = filePath.substr(filePath.find_last_of('/') + 1);
        printCSVInfo(filePath, clique.size());
        cout << "(";
    }
    cout << "begin times:" << std::put_time(curTimeStruct, "%F %T") << "\n";

    cout << "finding maxmium " << k << " " << tau << " clique in " << argv[1]
         << "\n";
    cout << "algotype: " << (algotype == algoType::core ? "core" : "truss")
         << "\n";

    printCliqueInfo(clique, g);
    printTimeInfo(g);

    if (g.topkCoreNumber.size() == g.V)
        cout << "maximum core number: " << g.maxCore << "\n";

    if (g.color.size() == g.V)
    {
        cout << "maximum color number: " << g.maxColor << "\n";
        cout << "core color: " << g.coreColor[g.maxCore] << "\n";
    }
    cout << "Heuristic Size:" << HeurSize << ", Final Size:" << clique.size()
         << "\n";
    cout << "vertices size before reduction:" << n << "\n";
    cout << "vertices size after reduction:" << verticeSize_reduced << "\n";
    cout << "vertices size before B&B:" << verticeSize_beforeBB << "\n";
    cout << "iterations: " << iteration << "\n";

    if constexpr (isCSV) cout << ")\n";
    cout << endl;

    return 0;
}
