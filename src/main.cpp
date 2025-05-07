#include "algo.hpp"
#include "utils.hpp"
#include "SystemHandler.hpp"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <ctime>
#include <string_view>
#include <getopt.h>
#include <filesystem>

#include <cmath>

#include <limits>

using std::cout;
using std::endl;
using std::fstream;

using namespace GraphNameSpace;

using std::clock_t;
using std::string;
using std::string_view;
using std::vector;

Timer totalTime;
Timer readGraphTimer;

constexpr bool isCSV = true;

void printClkLn1(string_view const s, Timer t)
{
    cout << s << ":\t" << t << "s\n";
}

void printClkProp(string_view const key, Timer s, Timer t)
{
    cout << key << ":\t" << s << "s" << "\t" << std::fixed
         << s.elapsedTime() / t.elapsedTime() * 100 << "%"
         << "\n";
    cout << std::scientific;
}

void printTimeInfo(algoType type)
{
    auto fs = osFmtState(cout);
    cout << std::scientific << std::setprecision(2);

    printClkLn1("readGraph", readGraphTimer);
    cout << "\n------";
    printClkProp("Preprocess", PreProTime, totalTime);
    printClkProp("calDegree", calDgreeTime, PreProTime);
    printClkProp("HeurDegree", heurDgrTime, PreProTime);
    printClkProp("Decompose", decompTime, PreProTime);
    printClkProp("HeurDegen", heurDgnTime, PreProTime);
    printClkProp("colorize", coloringTime, PreProTime);
    printClkProp("HeurColor", heurColorTime, PreProTime);
    printClkProp("EdgeSort", edgeSortTime, PreProTime);
    if (type == algoType::truss)
    {
        // printClkProp("TrussTime", trussTime, PreProTime);
        // printClkProp("\topposite", CTCP_oppo, trussTime);
        // printClkProp("\tVertsinit", CTCP_vCal, trussTime);
        // printClkProp("\tEdgesInit", CTCP_eCal, trussTime);
        // printClkProp("\t\ttopTriangle", CTCP_topTri, CTCP_eCal);
        // printClkProp("\t\t\tprobTriangle", CTCP_probTri, CTCP_topTri);
        // printClkProp("\tcheckEdge", CTCP_chkE, trussTime);
        // printClkProp("\tupdateE", CTCP_upde, trussTime);
        // // printClkProp("\tupdateV", CTCP_updv, trussTime);
        // printClkProp("\treBuild", CTCP_reBd, trussTime);
    }
    cout << "\n------";
    printClkProp("Branch&Bound", brchBndTime, totalTime);
    printClkProp("helperInit", helperInit, brchBndTime);
    printClkProp("helperVer", helperVert, brchBndTime);
    printClkProp("egotime", EGOtime, brchBndTime);
    printClkProp("\tgetVert", getVerticesTime, EGOtime);
    printClkProp("\tcopyEdge", copyEdgeTime, EGOtime);
    printClkProp("\tcorePrune", coPrueTime, EGOtime);
    printClkProp("\tcalUpBnd", UBTime, EGOtime);
    printClkProp("\totherinfo", otherTime, EGOtime);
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

    if (g.topCoreNumber.size() == g.V)
    {
        cout << "core numbers:\t";
        for (auto v : clique) cout << g.topCoreNumber[v] << "\t";
        cout << "\n";
    }

    cout << "tau degrees:\t";
    for (auto v : clique) cout << g.topTauDegree[v] << "\t";
    cout << "\n";
}

void printCSVInfo(string const &filename, size_t ansSize)
{
    auto fs = osFmtState(cout);
    cout << std::scientific;

    cout << filename << "," << ansSize << "," << totalTime.elapsedTime() << ","
         << iteration << "," << get_peak_memory_usage() << "\n";

    cout << fs;
    return;
}

void printHeurInfo(size_t finalSize)
{
    cout << "Heuristic Size:" << HeurSize << ", Final Size:" << finalSize
         << "\n\tDegree:" << HeurDegreSize << "\n\tDegen:" << HeurDegenSize
         << "\n\tColor:" << HeurColorSize << "\n";
    return;
}

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    auto      curTime = time(NULL);
    struct tm curTimeStruct_s;
    auto      curTimeStruct = localtime_r(&curTime, &curTimeStruct_s);

    readGraphTimer.start();
    auto g = readFromFile(argv[1]);
    readGraphTimer.stop();

    auto     tau      = double2Prob(1.0);
    algoType algotype = algoType::core;
    string   savePath;

    char const *optString = "k:t:a:s:";
    int         opt;
    optind = 2;
    while ((opt = getopt(argc, argv, optString)) != -1)
    {
        switch (opt)
        {
            case 't': tau = double2Prob(atof(optarg)); break;
            case 'a': algotype = algoType(atoi(optarg)); break;
            case 's': savePath = optarg; break;
            default:
                cout << "unknown option: " << static_cast<char>(opt) << endl;
                break;
        }
    }

    auto fullFileName = string(argv[1]);
    auto fileName     = fullFileName;
    fileName          = fileName.substr(fileName.find_last_of('/') + 1);
    fileName          = fileName.substr(0, fileName.find_last_of("."));

    if (!savePath.empty())
    {
        if (!std::filesystem::exists(savePath))
            std::filesystem::create_directories(savePath);
        savePath = savePath + "/" + fileName + ".bin";
        saveToFile(g, savePath);
        return 0;
    }

    auto n = g.V - 1;
    totalTime.start();
    auto clique = searchMaximumKTauClique(g, tau, algotype);
    totalTime.stop();
    // auto clique = vector<vID_t>(cliqueSet.begin(), cliqueSet.end());
    sort(clique.begin(), clique.end());

    if constexpr (isCSV)
    {
        printCSVInfo(fileName, clique.size());
        cout << "(";
    }
    cout << "begin times:" << std::put_time(curTimeStruct, "%F %T") << "\n";

    cout << "finding maxmium " << tau << " clique in " << fullFileName << "\n";
    cout << "algotype: " << (algotype == algoType::core ? "core" : "truss")
         << "\n";
    cout << "NO FAKE INFO!!!\n";

    printCliqueInfo(clique, g);
    printTimeInfo(algotype);

    if (g.topCoreNumber.size() == g.V)
        cout << "maximum core number: " << g.maxCoreNumber << "\n";

    if (g.color.size() == g.V)
    {
        cout << "maximum color number: " << g.maxColor << "\n";
    }
    // cout << "Heuristic Size:" << HeurSize << ", Final Size:" << clique.size()
    //      << "\n";
    printHeurInfo(clique.size());
    cout << "vertices size before reduction:" << n << "\n";
    cout << "vertices size after reduction:" << verticeSize_reduced << "\n";
    cout << "vertices size before B&B:" << verticeSize_beforeBB << "\n";
    cout << "iterations: " << iteration << "\n";
    cout << "max subgraph size: " << BranchmaxDegree << "\n";
    cout << get_peak_memory_usage() << "KB\n";
    if constexpr (isCSV) cout << ")\n";
    cout << endl;

    return 0;
}
