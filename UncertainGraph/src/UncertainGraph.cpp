#include "UncertainGraph.hpp"

#include <stdio.h>
#include <iostream>

#include <set>
#include <queue>

#include <algorithm>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

using std::queue;
using std::set;
using std::vector;

static inline double myFabs(double x) { return (x > 0) ? x : -x; }

UncertainGraph GraphNameSpace::readFromFile(std::string_view fileName)
{
    int                     V, answerSize, maxDegree;
    vector<vector<edgeEle>> edges;

    auto suffixBegin = fileName.find('.');
    if (fileName.substr(suffixBegin + 1) == "bin")
    {
        auto f = fopen(fileName.data(), "rb");
        if (f == NULL)
        {
            std::cerr << "Could not open file: " << fileName << std::endl;
            exit(1);
        }

        std::size_t unusedVar = fread(&V, sizeof(V), 1, f);
        edges.resize(V);

        for (auto i = 1; i < V; i++)
        {
            std::size_t n;
            unusedVar = fread(&n, sizeof(n), 1, f);
            edges[i].resize(n);
            unusedVar = fread(edges[i].data(), sizeof(edgeEle), n, f);
        }

        unusedVar = fread(&(maxDegree), sizeof(maxDegree), 1, f);
        unusedVar = fread(&(answerSize), sizeof(answerSize), 1, f);
        unusedVar++;
        fclose(f);
    }
    else
    {
        auto f = fopen(fileName.data(), "r");
        if (f == NULL)
        {
            std::cerr << "Could not open file: " << fileName << std::endl;
            exit(1);
        }

        char  buffer[128];
        char *ptr;
        ptr = fgets(buffer, 128, f);
        if (ptr != buffer)
        {
            cerr << "error in readFromFile" << endl;
            exit(1);
        }
        int  maximumVertexID, E;
        auto readCount =
            sscanf(buffer, "%d %d %d", &maximumVertexID, &E, &answerSize);
        if (readCount == 2)
            answerSize = -1;
        V = maximumVertexID + 1;
        vector<int> degrees(V);
        // vector<vector<edgeEle>> edges(V);
        edges.resize(V);

        for (auto i = 0; i < E; i++)
        {
            int    u, v;
            double p;
            ptr = fgets(buffer, 128, f);
            if (ptr != buffer)
            {
                cerr << "error in readFromFile" << endl;
                exit(1);
            }
            sscanf(buffer, "%d %d %lf", &u, &v, &p);
            if (u == v)
                continue;
            edges[u].emplace_back(v, p);
            edges[v].emplace_back(u, p);
            ++degrees[u];
            ++degrees[v];
        }
        fclose(f);

        maxDegree = *std::max_element(degrees.begin(), degrees.end());

        for (auto &row : edges)
        {
            std::sort(row.begin(), row.end());
        }
    }

    return UncertainGraph(V, maxDegree, std::move(edges), answerSize);
}

void GraphNameSpace::saveToFile(const UncertainGraph &g,
                                std::string_view      filename)
{
    auto f = fopen(filename.data(), "wb");
    fwrite(&(g.V), sizeof(g.V), 1, f);
    for (auto i = 1; i < g.V; i++)
    {
        auto n = g.edges[i].size();
        fwrite(&n, sizeof(n), 1, f);
        fwrite(g.edges[i].data(), sizeof(edgeEle), n, f);
    }
    fwrite(&(g.maxDegree), sizeof(g.maxDegree), 1, f);
    fwrite(&(g.answerSize), sizeof(g.answerSize), 1, f);
    fclose(f);
    return;
}

vector<edgeEle> UncertainGraph::getCommomNeighbors(int u, int v) const
{
    const auto &uNeibr = getVertexNeighbors(u);
    const auto &vNeibr = getVertexNeighbors(v);

    vector<edgeEle> commonNeighbours;
    for (auto it = uNeibr.begin(), jt = vNeibr.begin();
         it != uNeibr.end() && jt != vNeibr.end();)
    {
        auto un = it->v;
        auto vn = jt->v;
        if (un < vn)
            ++it;
        else if (un > vn)
            ++jt;
        else
        {
            if (auto up = it->p, vp = jt->p; up > 0 && vp > 0)
                commonNeighbours.emplace_back(un, up * vp);
            ++it;
            ++jt;
        }
    }

    // std::sort(commonNeighbours.begin(), commonNeighbours.end());
    return commonNeighbours;
}

void UncertainGraph::topKTauCore(size_t k, double tau)
{
    vector<bool> deleted(V, false);
    topkTauDegree = vector<int>(V, 0);

    // 筛掉小于tau的边和数量不够的点
    for (auto v : vertices)
    {
        if (!edges[v].empty() && edges[v].back().p < tau)
        {
            for (int size = edges[v].size(); size >= 0; size--)
            {
                if (edges[v][size - 1].p > tau)
                {
                    edges[v].resize(size);
                    break;
                }
            }
        }

        if (edges[v].size() < k)
            deleted[v] = true;
    }

    vector<int> deleteq;
    for (auto v : vertices)
    {
        if (deleted[v])
            continue;
        size_t d = topTauDegree(v, tau, deleted);
        if (d < k)
        {
            deleted[v] = true;
            deleteq.push_back(v);
        }
        else
        {
            topkTauDegree[v] = d;
        }
    }

    while (!deleteq.empty())
    {
        int v = deleteq.back();
        deleteq.pop_back();
        for (auto e : edges[v])
        {
            if (deleted[e.v])
                continue;

            size_t d = topTauDegree(e.v, tau, deleted);
            if (d < k)
            {
                deleted[e.v] = true;
                deleteq.push_back(e.v);
                topkTauDegree[e.v] = 0;
            }
            else
            {
                topkTauDegree[e.v] = d;
            }
        }
    }

    vector<int> newVertices;
    newVertices.reserve(V);
    for (auto v : vertices)
    {
        if (!deleted[v])
            newVertices.push_back(v);
    }
    inducedByVertice(std::move(newVertices));
    return;
}

void UncertainGraph::topKTauCore_fast(int k)
{
    vector<int> newVertices;
    for (auto v : vertices)
    {
        if (topkCoreNumber[v] >= k)
            newVertices.push_back(v);
    }
    inducedByVertice(std::move(newVertices));
    return;
}

void UncertainGraph::topKtauTruss(size_t k, double tau)
{
    // positionIndex[v][i]表示edges[v的第i个邻居]中v的下标
    vector<vector<int>>  positionIndex(V);
    vector<unsigned int> curdegree(V, 0);

    // 所有边的共同邻居，按概率降序排序
    // [x, y]=cmnnbruv[u][v][0]表示u的第x个邻居和v的第y个邻居是共同邻居
    vector<vector<vector<std::pair<int, int>>>> cmnnbruv(V);

    auto t_prepare = clock();
    for (auto v : vertices)
    {
        positionIndex[v].reserve(edges[v].size());
        sort(edges[v].begin(), edges[v].end(),
             [](auto a, auto b) { return a.v < b.v; });
    }

    for (auto v : vertices)
    {
        cmnnbruv[v].resize(edges[v].size());
        for (auto [u, _] : edges[v])
        {
            if (u < v)
                continue;
            positionIndex[v].emplace_back(curdegree[u]++);
            positionIndex[u].emplace_back(curdegree[v]++);
        }
    }

    auto signEdge = [&](int v, int u, int index)
    {
        auto prob = -(edges[v][index].p);

        edges[v][index].p                   = prob;
        edges[u][positionIndex[v][index]].p = prob;
        curdegree[v]--;
        curdegree[u]--;
    };

    // stage I: 遍历所有点和边

    auto                       t_stageI = clock();
    queue<std::pair<int, int>> q;
    vector<edgeEle>            cn; // common neighbors

    vector<int> vnVec(V); // 顶点的边的缓存，加快查询速度

    for (auto v : vertices)
    {
        std::fill(vnVec.begin(), vnVec.end(), -1);
        auto maxNeighbour = edges[v].back().v;
        for (size_t i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (p > 0)
                vnVec[u] = i;
        }

        for (size_t i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (u < v)
                continue;
            if (curdegree[v] < k || curdegree[u] < k)
            {
                q.emplace(v, u);
                signEdge(v, u, i);
                vnVec[u] = -1;
                continue;
            }

            cn.clear();
            for (auto [w, q] : edges[u])
            {
                if (w > maxNeighbour)
                    break;
                if (vnVec[w] == -1 || q < 0)
                    continue;
                if (auto prob = q * edges[v][vnVec[w]].p; prob > tau)
                    cn.emplace_back(w, prob);
            }

            if (cn.size() < k)
            {
                q.emplace(v, u);
                signEdge(v, u, i);
                vnVec[u] = -1;
            }
            else
            {
                sort(cn.begin(), cn.end());
                if (toptauTriangle(cn, p, tau) < k)
                {
                    q.emplace(v, u);
                    signEdge(v, u, i);
                    vnVec[u] = -1;
                }
            }
        }
    }

    auto t_stageII = clock();
    while (!q.empty())
    {
        auto [x, y] = q.front();
        q.pop();

        int xDegree = edges[x].size();
        int yDegree = edges[y].size();

        for (auto xi = 0, yi = 0; xi < xDegree && yi < yDegree;)
        {
            auto u = edges[x][xi].v;
            auto v = edges[y][yi].v;
            if (u < v)
            {
                ++xi;
                continue;
            }
            if (u > v)
            {
                ++yi;
                continue;
            }

            if (myFabs(edges[x][xi].p * edges[y][yi].p) < tau)
                continue;

            if (edges[x][xi].p > 0)
            { // TODO: 检查边(x,u)的triangle
                cn.clear();
                if (curdegree[x] >= k && curdegree[u] >= k)
                    cn = getCommomNeighbors(x, u);

                if (cn.size() < k)
                {
                    q.emplace(x, u);
                    signEdge(x, u, xi);
                }
                else
                {
                    sort(cn.begin(), cn.end());
                    if (toptauTriangle(cn, edges[x][xi].p, tau) < k)
                    {
                        q.emplace(x, u);
                        signEdge(x, u, xi);
                    }
                }
            }

            if (edges[y][yi].p > 0)
            { // TODO: 检查边(y,v)的triangle
                cn.clear();
                if (curdegree[y] >= k && curdegree[v] >= k)
                    cn = getCommomNeighbors(y, v);

                if (cn.size() < k)
                {
                    q.emplace(y, v);
                    signEdge(y, v, yi);
                }
                else
                {
                    sort(cn.begin(), cn.end());
                    if (toptauTriangle(cn, edges[y][yi].p, tau) < k)
                    {
                        q.emplace(y, v);
                        signEdge(y, v, yi);
                    }
                }
            }

            xi++;
            yi++;
        }
    }

    auto        t_induce = clock();
    vector<int> newVertices;
    for (auto v : vertices)
    {
        if (curdegree[v] < k)
            continue;
        sort(edges[v].begin(), edges[v].end());
        int d = 0;
        for (auto &e : edges[v])
        {
            if (e.p > 0)
                edges[v][d++] = std::move(e);
        }
        edges[v].resize(d);
        newVertices.emplace_back(v);
    }
    this->vertices = std::move(newVertices);

    auto t_end = clock();
    cout << "prepare time: " << std::scientific
         << static_cast<double>((t_stageI - t_prepare)) / CLOCKS_PER_SEC
         << "\n";
    cout << "stageI time: " << std::scientific
         << static_cast<double>((t_stageII - t_stageI)) / CLOCKS_PER_SEC
         << "\n";
    cout << "stageII time: " << std::scientific
         << static_cast<double>((t_induce - t_stageII)) / CLOCKS_PER_SEC
         << "\n";
    cout << "induce time: " << std::scientific
         << static_cast<double>((t_end - t_induce)) / CLOCKS_PER_SEC << "\n";
    return;
}

vector<int> UncertainGraph::topKCoreDecomposition(int k, double tau,
                                                  vector<int> &vertices)
{
    auto tempDegree = topkTauDegree;
    auto maxDegree  = *std::max_element(tempDegree.begin(), tempDegree.end());

    vector<int>         position(V);
    vector<vector<int>> decompositionOrder(maxDegree + 1);
    vector<bool>        deleted(V, true);
    topkCoreNumber = vector<int>(V, 0);

    for (auto v : vertices)
    {
        auto d      = tempDegree[v];
        position[v] = decompositionOrder[d].size();
        decompositionOrder[d].emplace_back(v);
        deleted[v] = false;
    }

    vector<int> degeneracyOrder;
    degeneracyOrder.reserve(vertices.size());

    for (int coreNum = k; coreNum <= maxDegree; ++coreNum)
    {
        for (size_t i = 0; i != decompositionOrder[coreNum].size(); ++i)
        {
            auto v = decompositionOrder[coreNum][i];
            // decompositionOrder[coreNum].pop_back();
            degeneracyOrder.emplace_back(v);
            topkCoreNumber[v] = coreNum;
            deleted[v]        = true;

            for (auto [u, _] : getVertexNeighbors(v))
            {
                if (deleted[u])
                    continue;
                auto newdegree = std::max(
                    coreNum, static_cast<int>(topTauDegree(u, tau, deleted)));
                auto &d = tempDegree[u];
                if (newdegree != d)
                {
                    auto w      = decompositionOrder[d].back();
                    position[w] = position[u];
                    decompositionOrder[d][position[u]] = w;
                    decompositionOrder[d].pop_back();
                    position[u] = decompositionOrder[newdegree].size();
                    decompositionOrder[newdegree].emplace_back(u);
                    d = newdegree;
                }
            }
        }
    }

    return degeneracyOrder;
}

void UncertainGraph::coloring(const std::vector<int> &order)
{
    color                = vector<int>(V, 0);
    auto        maxColor = topkCoreNumber[order.back()] + 1;
    vector<int> colorCount(maxColor + 1, 0);
    for (auto it = order.rbegin(); it != order.rend(); ++it)
    {
        int        v         = *it;
        const auto neighbors = getVertexNeighbors(v);
        for (auto [u, _] : neighbors)
        {
            colorCount[color[u]]++;
        }
        for (int c = 1; c <= maxColor; ++c)
        {
            if (colorCount[c] == 0)
            {
                color[v] = c;
                break;
            }
        }
        if (color[v] == 0)
        {
            color[v] = ++maxColor;
            colorCount.push_back(0);
        }
        std::fill(colorCount.begin(), colorCount.end(), 0);
    }
    return;
}

void UncertainGraph::toDAG(const vector<int> &order)
{
    vector<bool> deleted(V, false);
    for (auto v : order)
    {
        deleted[v] = true;
        for (auto it = edges[v].begin(); it != edges[v].end(); it++)
        {
            if (deleted[it->v])
                deleteEdge(v, it);
        }
    }
}