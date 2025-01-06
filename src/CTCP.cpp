#include "UncertainGraph.hpp"

#include <queue>

#include <algorithm>

#include <ctime>
#include <iostream>
#include <unordered_map>

using namespace GraphNameSpace;

using std::queue;
using std::vector;
using std::unordered_map;

using std::sort;

struct commonNeighbor
{
    unsigned int index1;
    unsigned int index2;
    double       prob;
};

unsigned int inline topTauProduct(const vector<commonNeighbor> &cmnnbr,
                                  double p, double tau)
{
    unsigned int count = 0;
    for (auto [_1, _2, prob] : cmnnbr)
    {
        p *= prob;
        if (p < tau)
            break;
        count++;
    }
    return count;
}

void UncertainGraph::CTCP(const unsigned int k, const double tau)
{
    const unsigned int coreBound  = k - 1;
    const unsigned int trussBound = k - 2;

    vector<unsigned int> curDegree(V, 0);

    // positionIndex[v][i]表示edges[v的第i个邻居]中v的下标
    vector<vector<unsigned int>> positionIndex(V);

    /*
     * 所有边的共同邻居，按概率降序排序
     * cmnnbru[u][i]是u的第i条边的共同邻居
     * cmnnbru[u][i]的每一个值是共同邻居在edges[u]中的下标和edges[edges[u][i].v]中的下标
     */
    vector<vector<vector<std::pair<int, int>>>> cmnnbru(V);

    queue<unsigned int> qv;

    queue<std::pair<unsigned int, unsigned int>> qe;

    // std::cout << std::scientific;
    // auto prepareBegin = clock();
    for (auto v : vertices)
    {
        positionIndex[v].reserve(edges[v].size());
        cmnnbru[v].resize(edges[v].size());
        sort(edges[v].begin(), edges[v].end(),
             [](auto a, auto b) { return a.v < b.v; });
    }

    for (auto v : vertices)
    {
        for (auto [u, _] : edges[v])
        {
            if (u < v)
                continue;
            positionIndex[v].emplace_back(curDegree[u]++);
            positionIndex[u].emplace_back(curDegree[v]++);
        }
    }
    // std::cout << "prepare time: "
    //           << (clock() - prepareBegin) * 1.0 / CLOCKS_PER_SEC << "s\n";

    auto signEdge = [&](int v, int vindex)
    {
        auto [u, _] = edges[v][vindex];
        auto uindex = positionIndex[v][vindex];
        // prob           = -prob;

        edges[v][vindex].p = 0.0;
        edges[u][uindex].p = 0.0;
        curDegree[v]--;
        curDegree[u]--;
    };

    auto checkEdge = [&](int v, int index)
    {
        auto [u, p] = edges[v][index];

        if (curDegree[v] < coreBound || curDegree[u] < coreBound)
        {
            qe.emplace(v, index);
            signEdge(v, index);
            return;
        }

        vector<commonNeighbor> cmnnbr;
        for (auto [vCnIndex, uCnIndex] : cmnnbru[v][index])
        {
            if (auto pv = edges[v][vCnIndex].p, pu = edges[u][uCnIndex].p;
                pv * pu >= tau)
                cmnnbr.emplace_back(vCnIndex, uCnIndex, pv * pu);
        }

        cmnnbru[v][index].clear();
        for (auto [index1, index2, _] : cmnnbr)
            cmnnbru[v][index].emplace_back(index1, index2);

        if (cmnnbr.size() < trussBound)
        {
            qe.emplace(v, index);
            signEdge(v, index);
        }
        else
        {
            if (topTauProduct(cmnnbr, p, tau) < trussBound)
            {
                qe.emplace(v, index);
                signEdge(v, index);
            }
        }
    };

    // clock_t findTruss   = 0;
    // clock_t checkDegree = 0;
    // auto    stageI      = clock();
    // stage I: 遍历所有边，删除共同邻居不够的边
    vector<vID_t> newVertices;
    for (auto v : vertices)
    {
        // vector<int> neighborCache(V, -1);
        unordered_map<vID_t,unsigned int> neighborCache;
        auto        maxNeighbor = edges[v].back().v;

        for (unsigned int i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (p > 0)
                neighborCache[u] = i;
        }

        for (unsigned int i = 0; i < edges[v].size(); ++i)
        {
            auto [u, p] = edges[v][i];
            if (u < v)
                continue;

            if (curDegree[v] < coreBound || curDegree[u] < coreBound)
            {
                qe.emplace(v, i);
                signEdge(v, i);
                // neighborCache[u] = -1;
                neighborCache.erase(u);
                continue;
            }

            // auto                   findTrussBegin = clock();
            vector<commonNeighbor> cmnnbr;
            for (unsigned int j = 0; j < edges[u].size(); ++j)
            {
                auto [w, q] = edges[u][j];
                if (w > maxNeighbor)
                    break;

                // 只要有一条边被删除，那么所有相关的边都会重新计算
                // if (neighborCache[w] == -1 || q == 0.0)
                if(neighborCache.find(w) == neighborCache.end() || q == 0.0)
                    continue;

                if (auto prob = edges[v][neighborCache[w]].p * q; prob >= tau)
                    cmnnbr.emplace_back(neighborCache[w], j, prob);
            }

            if (cmnnbr.size() < trussBound)
            {
                qe.emplace(v, i);
                signEdge(v, i);
                // neighborCache[u] = -1;
                neighborCache.erase(u);
            }
            else
            {
                sort(cmnnbr.begin(), cmnnbr.end(),
                     [](auto &a, auto &b) { return a.prob > b.prob; });
                if (topTauProduct(cmnnbr, p, tau) < trussBound)
                {
                    qe.emplace(v, i);
                    signEdge(v, i);
                    // neighborCache[u] = -1;
                    neighborCache.erase(u);
                }
            }

            for (auto [index1, index2, _] : cmnnbr)
                cmnnbru[v][i].emplace_back(index1, index2);
            // findTruss += clock() - findTrussBegin;
        }

        // auto checkDegreeBegin = clock();
        if (curDegree[v] >= coreBound)
            newVertices.emplace_back(v);
        else
        {
            for (auto [_,index] : neighborCache)
            {
                // if (index != -1)
                {
                    // 确保qe中是序号小的点指向序号大的点
                    if (auto u = edges[v][index].v; u < v)
                        qe.emplace(u, positionIndex[v][index]);
                    else
                        qe.emplace(v, index);
                    signEdge(v, index);
                }
            }
        }
        // checkDegree += clock() - checkDegreeBegin;
    }
    // std::cout << "stageI time: " << (clock() - stageI) * 1.0 / CLOCKS_PER_SEC
    //           << "s\n";
    // std::cout << "find Truss: " << findTruss * 1.0 / CLOCKS_PER_SEC << "s\n";
    // std::cout << "check degree: " << checkDegree * 1.0 / CLOCKS_PER_SEC
    //           << "s\n";

    // auto stageII = clock();
    // stage II: 检查Qe中的边的共同邻居相关边
    // clock_t trussTime = 0, coreTime = 0;
    while (!qe.empty())
    {
        // auto trussBegin = clock();
        while (!qe.empty())
        {
            auto [x, xindex] = qe.front();
            auto y           = edges[x][xindex].v;
            qe.pop();

            for (auto [xCnIndex, yCnIndex] : cmnnbru[x][xindex])
            {
                if (edges[x][xCnIndex].p > 0)
                {
                    if (edges[x][xCnIndex].v < x)
                        checkEdge(edges[x][xCnIndex].v,
                                  positionIndex[x][xCnIndex]);
                    else
                        checkEdge(x, xCnIndex);
                }

                if (edges[y][yCnIndex].p > 0)
                {
                    if (edges[y][yCnIndex].v < y)
                        checkEdge(edges[y][yCnIndex].v,
                                  positionIndex[y][yCnIndex]);
                    else
                        checkEdge(y, yCnIndex);
                }
            }

            // 避免重复计算
            cmnnbru[x][xindex].clear();
        }
        // trussTime      += (clock() - trussBegin);
        // auto coreBegin  = clock();

        vector<vID_t> tempVertices;
        for (auto v : newVertices)
        {
            if (curDegree[v] >= coreBound)
                tempVertices.push_back(v);
            else
            {
                auto vedgeSize = edges[v].size();
                for (unsigned int i = 0; i < vedgeSize; ++i)
                {
                    auto [u, p] = edges[v][i];
                    if (p == 0)
                        continue;
                    signEdge(v, i);
                    if (u < v)
                        qe.emplace(u, positionIndex[v][i]);
                    else
                        qe.emplace(v, i);
                }
            }
        }
        newVertices = std::move(tempVertices);

        // coreTime += (clock() - coreBegin);
    }

    // std::cout << "stageII time: " << (clock() - stageII) * 1.0 / CLOCKS_PER_SEC
    //           << "s\n";
    // std::cout << "truss time: " << (trussTime) * 1.0 / CLOCKS_PER_SEC << "s\n";
    // std::cout << "core time: " << (coreTime) * 1.0 / CLOCKS_PER_SEC << "s\n";

    // auto stageIII  = clock();
    this->vertices = std::move(newVertices);
    for (auto v : vertices)
    {
        unsigned int d = 0;
        for (auto &e : edges[v])
        {
            if (e.p > 0)
                edges[v][d++] = std::move(e);
        }
        edges[v].resize(d);
        // sort(edges[v].begin(), edges[v].end());
    }

    // std::cout << "stageIII time: "
    //           << (clock() - stageIII) * 1.0 / CLOCKS_PER_SEC << "s\n";
    // std::cout<<std::fixed;
    return;
}