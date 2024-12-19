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

void printClkProp(string_view const key, Timer s, Timer t)
{
    cout << key << ":\t" << s << "s" << "\t" << std::fixed
         << std::setprecision(2) << s.elapsedTime() / t.elapsedTime() * 100
         << "%"
         << "\n";
    cout << std::scientific;
}

void printTimeInfo()
{
    auto fs = osFmtState(cout);
    cout << std::scientific;

    printClkLn1("readGraph", readGraphTimer);
    cout << "\n------";
    printClkProp("Preprocess", PreProTime, totalTime);
    printClkProp("calDegree", calDgreeTime, PreProTime);
    printClkProp("HeurDegree", heurDgrTime, PreProTime);
    printClkProp("Decompose", decompTime, PreProTime);
    printClkProp("HeurDegen", heurDgnTime, PreProTime);
    printClkProp("coloring", coloringTime, PreProTime);
    printClkProp("HeurColor", heurColorTime, PreProTime);
    printClkProp("EdgeSort", trussTime, PreProTime);
    cout << "\n------";
    printClkProp("Branch&Bound", brchBndTime, totalTime);
    printClkProp("helperInit", helperInit, brchBndTime);
    printClkProp("helperVer", helperVert, brchBndTime);
    printClkProp("egotime", EGOtime, brchBndTime);
    printClkProp("\tgetVert", getVerticesTime, EGOtime);
    printClkProp("\tcopyEdge", copyEdgeTime, EGOtime);
    printClkProp("\tcalUpBnd", UBTime, EGOtime);
    printClkProp("\totherinfo", otherTime, EGOtime);
    printClkProp("\tsortEdge", sortTime, EGOtime);
    printClkProp("CanInit", helperCand, brchBndTime);
    printClkProp("colorUB", helperclUB, brchBndTime);
    printClkProp("branchTime", Helperbrch, brchBndTime);
    printClkProp("\tsortOrder", brchOrder, Helperbrch);
    printClkProp("\tupdateCan", brchUpdate, Helperbrch);
    printClkProp("\tnewAnsUpd", brchNewAns, Helperbrch);
    printClkProp("\tcolorBound", brchBound, Helperbrch);
    printClkProp("helperCore", helperCore, brchBndTime);
    cout << "\n-----";
    printClkLn1("total time", totalTime);
    cout << "\n";
    // printClkLn1("upd time", updateTime);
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
    printTimeInfo();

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
    cout << "max subgraph size: " << BranchmaxDegree << "\n";

    if constexpr (isCSV) cout << ")\n";
    cout << endl;

    return 0;
}
