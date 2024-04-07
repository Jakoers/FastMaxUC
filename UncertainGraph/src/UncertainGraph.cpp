#include "UncertainGraph.hpp"

#include <stdio.h>
#include <iostream>

#include <algorithm>

using namespace GraphNameSpace;

using std::cerr;
using std::cout;
using std::endl;

using std::vector;

UncertainGraph GraphNameSpace::readFromFile(std::string_view fileName)
{
    auto f = fopen(fileName.data(), "r");
    if (f == NULL)
    {
        std::cerr << "Could not open file: " << fileName << std::endl;
        exit(1);
    }

    char buffer[128];
    fgets(buffer, 128, f);
    int  maximumVertexID, V, E, answerSize;
    auto readCount =
        sscanf(buffer, "%d %d %d", &maximumVertexID, &E, &answerSize);
    if (readCount == 2)
        answerSize = -1;
    V = maximumVertexID + 1;
    vector<int>             degrees(V);
    vector<vector<edgeEle>> edges(V);

    for (auto i = 0; i < E; i++)
    {
        int    u, v;
        double p;
        fgets(buffer, 128, f);
        sscanf(buffer, "%d %d %lf", &u, &v, &p);
        if (u == v)
            continue;
        edges[u].emplace_back(v, p);
        edges[v].emplace_back(u, p);
        ++degrees[u];
        ++degrees[v];
    }
    fclose(f);

    auto maxDegree = *std::max_element(degrees.begin(), degrees.end());

    for (auto &row : edges)
    {
        std::sort(row.begin(), row.end());
    }

    return UncertainGraph(V, maxDegree, std::move(edges), answerSize);
}

vector<int> UncertainGraph::topKTauCore(int k, double tau)
{
    vector<bool> deleted(V, false);
    topkTauDegree = vector<int>(V, 0);

    // 筛掉小于tau的边和数量不够的点
    for (auto i = 1; i < V; ++i)
    {
        int left  = 0;
        int right = edges[i].size();
        if (left != right && edges[i].back().p < tau)
        {
            while (left != right)
            {
                int mid = (left + right) / 2;
                if (edges[i][mid].p < tau)
                    right = mid;
                else
                    left = mid + 1;
            }
            edges[i].resize(right);
        }

        if (edges[i].size() < k)
            deleted[i] = true;
    }

    vector<int> deleteq;
    for (auto i = 1; i < V; i++)
    {
        if (deleted[i])
            continue;
        auto d = topTauDegree(i, tau, deleted);
        if (d < k)
        {
            deleted[i] = true;
            deleteq.push_back(i);
        }
        else
        {
            topkTauDegree[i] = d;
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

            int d = topTauDegree(e.v, tau, deleted);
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
    for (auto i = 1; i < V; ++i)
    {
        if (!deleted[i])
            newVertices.push_back(i);
    }
    inducedByVertice(newVertices);
    return newVertices;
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
        for (auto i = 0; i != decompositionOrder[coreNum].size(); ++i)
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
                auto newdegree =
                    std::max(coreNum, topTauDegree(u, tau, deleted));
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
        for (auto it = edges[v].begin(); it != edges[v].end();)
        {
            if (deleted[it->v])
                it = deleteEdge(v, it);
            else
                ++it;
        }
    }
}