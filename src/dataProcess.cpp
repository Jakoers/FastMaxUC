#include <iostream>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <string>
#include <algorithm>

using std::cerr;
using std::cout;
using std::endl;
using std::fstream;

using std::string;
using std::unordered_map;
using std::vector;

struct edgeEle
{
    int    v;
    double p;

    bool operator<(const edgeEle &rhs) const noexcept
    {
        return (v == rhs.v) ? p > rhs.p : v < rhs.v;
    }

    bool operator==(const edgeEle &rhs) const noexcept
    {
        return p == rhs.p && v == rhs.v;
    }
};

int main(int argc, char *argv[])
{
    if (argc == 1)
    {
        cerr << "need file name" << endl;
        return -1;
    }

    auto f = fopen(argv[1], "r");
    if (f == NULL)
    {
        std::cerr << "Could not open file: " << argv[1] << std::endl;
        exit(1);
    }

    char buffer[128];
    fgets(buffer, 128, f);
    int maximumVertexID, V, E;
    sscanf(buffer, "%d %d", &maximumVertexID, &E);
    V = maximumVertexID + 1;
    vector<int>                        degrees(V);
    vector<unordered_map<int, double>> edges(V);
    int                                edgeCount = 0;

    for (auto i = 0; i < E; i++)
    {
        int    u, v;
        double p;
        fgets(buffer, 128, f);
        sscanf(buffer, "%d %d %lf", &u, &v, &p);
        if (u == v)
            continue;
        else if (u > v)
            std::swap(u, v);
        if (edges[u].find(v) == edges[u].end())
        {
            edges[u][v] = p;
            edgeCount++;
        }
        else
            edges[u][v] = std::max(edges[u][v], p);
    }
    fclose(f);

    string newname  = argv[1];
    newname        += ".data1";
    auto g          = fstream(newname, std::ios::out);
    g << maximumVertexID << " " << edgeCount << endl;
    for (auto v = 1; v < V; ++v)
    {
        vector<edgeEle> vec;
        for (auto [u, p] : edges[v])
        {
            vec.emplace_back(u, p);
        }
        std::sort(vec.begin(), vec.end());
        for (auto [u, p] : vec)
        {
            g << v << " " << u << " " << p << endl;
        }
    }
    g.close();
    return 0;
}