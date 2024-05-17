#include "UncertainGraph.hpp"

#include <stdio.h>
#include <iostream>

#include <set>

#include <algorithm>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

using std::set;
using std::vector;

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

int UncertainGraph::toptauTriangle(int u, int v, double tau)
{
    auto tempit = isNeighbor(u, v);
    if (tempit == edges[u].end())
        return 0;
    auto commonNeighbours = getCommomNeighbors(u, v);
    sort(commonNeighbours.begin(), commonNeighbours.end());
    return toptauTriangle(commonNeighbours, tempit->p, tau);
}

void UncertainGraph::topKtauTruss(size_t k, double tau)
{
    vector<std::pair<int, int>> redoqueue;

    // auto tt1 = clock();
    if (sortFlag == SortBy::sortByProbability)
    {
        // for (auto &e : edges)
        for (auto v : vertices)
        {
            auto &e = edges[v];
            std::sort(e.begin(), e.end(),
                      [](edgeEle a, edgeEle b) { return a.v < b.v; });
        }
    }
    sortFlag = SortBy::sortByVertexID;

    // auto tt2 = clock();
    // 大部分的边在这一轮就被删掉了
    // time_t timeCN = 0; // commonNeighbors
    // time_t timeSR = 0; // sort
    // time_t timeTT = 0; // toptauTriangle
    // time_t timeDL = 0; // deleteEdge
    // time_t timeQP = 0; // queuePush
    vector<double> vEdges(V);
    for (auto v : vertices)
    {
        // for (auto [u, p] : edges[v])
        std::fill(vEdges.begin(), vEdges.end(), 0.0);
        for (auto [u, p] : edges[v])
            vEdges[u] = p;
        for (auto it = edges[v].begin(); it != edges[v].end(); it++)
        {
            auto [u, p] = *it;
            if (u < v)
                continue;

            // auto            ttt1 = clock();
            vector<edgeEle> cn;
            for (auto [w, q] : edges[u])
            {
                if (vEdges[w] > 0)
                {
                    cn.emplace_back(w, q * vEdges[w]);
                }
            }
            // auto cn   = getCommomNeighbors(v, u);
            // auto ttt2 = clock();
            std::sort(cn.begin(), cn.end());
            // auto           ttt3 = clock();
            auto b = cn.size() < k || toptauTriangle(cn, p, tau) < k;
            // auto           ttt4 = clock();
            // decltype(ttt1) ttt5 = 0, ttt6 = 0, ttt7 = 0;
            if (b)
            {
                // ttt5 = clock();
                deleteEdge(v, it);
                deleteEdge(u, v);
                vEdges[u] = -p;

                // ttt6 = clock();
                for (auto [w, _] : cn)
                {
                    // 已知v<u
                    if (w < v)
                    {
                        redoqueue.emplace_back(w, v);
                        redoqueue.emplace_back(w, u);
                    }
                    else if (w < u)
                    {
                        redoqueue.emplace_back(v, w);
                        // redoqueue.emplace_back(w, u); //这条边还没被遍历
                    }
                    // 这两条条边还没被遍历
                    // else
                    // {
                    //     redoqueue.emplace_back(v, w);
                    //     redoqueue.emplace_back(u, w);
                    // }
                }
                // ttt7 = clock();
            }

            // timeCN += ttt2 - ttt1;
            // timeSR += ttt3 - ttt2;
            // timeTT += ttt4 - ttt3;
            // timeDL += ttt6 - ttt5;
            // timeQP += ttt7 - ttt6;
        }
    }
    // cout << "comNeigh:\t" << timeCN << "\n";
    // cout << "sort time:\t" << timeSR << "\n";
    // cout << "topTriangle:\t" << timeTT << "\n";
    // cout << "deleteEdge:\t" << timeDL << "\n";
    // cout << "queuePush:\t" << timeQP << "\n";

    // auto tt3 = clock();
    // for (auto &e : edges)
    for (auto v : vertices)
    {
        auto &e    = edges[v];
        auto  size = 0;
        for (auto &ele : e)
        {
            if (ele.p > 0)
            {
                e[size++] = std::move(ele);
            }
        }
        e.resize(size);
    }

    // auto tt4 = clock();
    while (!redoqueue.empty())
    {
        auto [u, v] = redoqueue.back();
        redoqueue.pop_back();
        auto it = isNeighbor(u, v);
        if (it == edges[u].end() || it->p < 0)
            continue;
        auto cn = getCommomNeighbors(u, v);
        std::sort(cn.begin(), cn.end());
        if (cn.size() < k || toptauTriangle(cn, it->p, tau) < k)
        {
            deleteEdge(u, it);
            deleteEdge(v, u);
            for (auto [w, _] : cn)
            {
                // 已知v<u
                if (w < v)
                {
                    redoqueue.emplace_back(w, v);
                    redoqueue.emplace_back(w, u);
                }
                else if (w > u)
                {
                    redoqueue.emplace_back(v, w);
                    redoqueue.emplace_back(u, w);
                }
                else
                {
                    redoqueue.emplace_back(v, w);
                    redoqueue.emplace_back(w, u);
                }
            }
        }
    }

    // auto        tt5 = clock();
    vector<int> newVertices;
    for (auto v : vertices)
    {
        auto &e = edges[v];
        std::sort(e.begin(), e.end());
        if (!e.empty() && e.back().p < 0)
        {
            size_t size = 0;
            while (size < e.size() && e[size].p > 0)
                size++;
            e.resize(size);
        }

        if (e.size() > k)
            newVertices.push_back(v);
    }

    // auto tt6 = clock();
    inducedByVertice(std::move(newVertices));
    // auto tt7 = clock();

    // using std::cout;
    // using std::endl;

    // cout << std::scientific;
    // cout << "sort edges: " << (tt2 - tt1) * 1.0 / CLOCKS_PER_SEC << "\n";
    // cout << "sign edges I: " << (tt3 - tt2) * 1.0 / CLOCKS_PER_SEC << "\n";
    // cout << "delt edges I: " << (tt4 - tt3) * 1.0 / CLOCKS_PER_SEC << "\n";
    // cout << "sign edges II: " << (tt5 - tt4) * 1.0 / CLOCKS_PER_SEC << "\n";
    // cout << "sort and delete: " << (tt6 - tt5) * 1.0 / CLOCKS_PER_SEC <<
    // "\n"; cout << "induce: " << (tt7 - tt6) * 1.0 / CLOCKS_PER_SEC << "\n";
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