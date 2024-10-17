#include "algo.hpp"
#include "tools.hpp"

#include <iostream>
#include <fstream>
#include <cassert>
using std::cout;
using std::endl;
using std::fstream;

#include <algorithm>

using namespace GraphNameSpace;

using std::vector;

// bool isKTauClique(UncertainGraph &g, vector<int> vertices, int k, double tau)
// {
//     auto n = vertices.size();
//     if (n < k)
//         return false;

//     auto p = 1.0;
//     for (auto it = vertices.begin(); it != vertices.end(); it++)
//     {
//         for (auto jt = std::next(it); jt != vertices.end(); jt++)
//         {
//             auto e = g.isNeighbor(*it, *jt);
//             if (e == g.edges[*it].end())
//                 e = g.isNeighbor(*jt, *it);
//             if (e == g.edges[*jt].end())
//                 return false;
//             p *= e->p;
//             cout << *it << "," << *jt << ":" << e->p << "\n";
//             if (p < tau)
//                 return false;
//         }
//     }
//     return true;
// }

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cout << "need file name" << endl;
        return -1;
    }

    auto g = readFromFile(argv[1]);
    // for (auto &e : g.edges)
    // {
    //     std::sort(e.begin(), e.end(),
    //               [](edgeEle a, edgeEle b) { return a.v < b.v; });
    // }
    // g.sortFlag = UncertainGraph::SortBy::sortByVertexID;

    // auto gt = g;
    cout << isKTauClique(g, {3165, 2539, 2317, 3099, 3118, 2506, 2516}, 7, 0.01)
         << "\n"
         << endl;
    return 0;
}
