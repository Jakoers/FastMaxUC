#include "algo.hpp"

// #include <algorithm>
#include "utils.hpp"
#include <unordered_set>

using std::copy_if;
using std::pair;
using std::unordered_set;
using std::vector;

#include <iostream>

namespace GraphNameSpace
{
std::clock_t preStartTime;
std::clock_t degenStartTime;
std::clock_t DAGStartTime;
std::clock_t colorStartTime;
std::clock_t HeurStartTime;
std::clock_t BBStartTime;
std::clock_t BBEndTime;
size_t       HeuristicSize;
size_t       verticeSize_reduced;

struct CanSetEle
{
    int    vertex;
    double prob;
};

using CanSet_t     = std::vector<CanSetEle>;
using verticeSet_t = std::unordered_set<int>;

/**
 * @brief
 *
 * @param v 新加入的点
 * @param target 最小的概率
 * @param set 原可选集
 * @param partial 已选集
 * @param g
 * @return CanSet_t
 */
static CanSet_t genSet(const int v, double target, CanSet_t &set,
                       const verticeSet_t &partial, const UncertainGraph &g)
{
    CanSet_t newSet;
    for (auto [u, p] : set)
    {
        if (u == v || partial.find(u) != partial.end())
            continue;
        const auto it = g.isNeighbor(v, u);
        if (it != g.edges[v].end())
        {
            auto newProb = p * it->p;
            if (newProb >= target)
            {
                newSet.emplace_back(u, newProb);
            }
        }
    }
    return newSet;
}

/**
 * @brief
 *
 * @param partial 当前集
 * @param p 当前集的概率
 * @param candidate 可选集
 * @param tau
 * @param lowerBound 可选集中选出的clique的最小顶点数
 * @param colors
 * @param g
 * @return verticeSet_t
 */
static verticeSet_t branch(const verticeSet_t &&partial, double p,
                           CanSet_t candidate, double tau, int lowerBound,
                           const vector<int> &colors, const UncertainGraph &g)
{
    if (candidate.empty())
    {
        return partial.size() >= lowerBound ? partial : verticeSet_t{};
    }

    auto         requestLB = lowerBound - partial.size();
    verticeSet_t curMax    = verticeSet_t{};
    for (auto it = candidate.begin(); it != candidate.end();)
    {
        auto [u, q] = *it;
        it          = candidate.erase(it);
        if (std::min(g.topkCoreNumber[u] + 1, colors[u]) < requestLB ||
            p * q < tau)
        {
            continue;
        }

        auto newPart = partial;
        newPart.insert(u);
        auto newProb = p * q;
        auto newCand = genSet(u, tau / newProb, candidate, newPart, g);
        auto newMax  = branch(std::move(newPart), newProb, newCand, tau,
                              lowerBound, colors, g);
        if (newMax.size() > curMax.size())
        {
            curMax     = newMax;
            lowerBound = curMax.size() - partial.size();
        }
    }
    return curMax;
}

static verticeSet_t generateHeuristicSoltion(UncertainGraph &g, double tau,
                                             CanSet_t candidate)
{
    auto         maxColor = g.color[candidate.front().vertex];
    verticeSet_t heuristicSoltion;

    while (g.color[candidate.front().vertex] == maxColor &&
           heuristicSoltion.size() < maxColor)
    {
        auto         start = candidate.front().vertex;
        verticeSet_t cur{start};
        candidate.erase(candidate.begin());

        auto newCandidate = genSet(start, tau, candidate, cur, g);
        auto curProb      = 1.0;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
                      [&g](CanSetEle a, CanSetEle b)
                      {
                          return a.prob != b.prob
                                     ? a.prob > b.prob
                                     : std::min(g.topkCoreNumber[a.vertex],
                                                g.color[a.vertex]) >
                                           std::min(g.topkCoreNumber[b.vertex],
                                                    g.color[b.vertex]);
                      });
            auto it  = newCandidate.begin();
            auto v   = it->vertex;
            curProb *= it->prob;
            cur.emplace(v);
            newCandidate.erase(it);
            auto t       = genSet(v, tau / curProb, newCandidate, cur, g);
            newCandidate = std::move(t);
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
        }
    }
    return heuristicSoltion;
}

vector<int> searchMaximumKTauClique(UncertainGraph &g, int k, double tau)
{
    preStartTime = clock();

    auto vertices       = g.topKTauCore(k - 1, tau);
    verticeSize_reduced = vertices.size();
    degenStartTime      = clock();
    auto degenOrder     = g.topKCoreDecomposition(k, tau, vertices);
    DAGStartTime        = clock();
    // g.toDAG(degenOrder);
    colorStartTime = clock();
    g.coloring(degenOrder);
    // auto colorOrder = argmax(g.color);

    // vector<int> tempVectorForDebug{90, 1659, 8, 1712, 1597, 927, 1655};
    // for(auto v:tempVectorForDebug)
    // {
    //     std::cout<<v<<": ";
    //     for(auto [u,_]:g.edges[v])
    //     {
    //         std::cout<<u<<"\t";
    //     }
    //     std::cout<<"\n";
    // }

    // // TODO: 兼容编号从0开始的情况
    // colorOrder.pop_back(); // 删除零号元素

    CanSet_t candidate;
    for (auto v : degenOrder)
    {
        candidate.emplace_back(v, 1);
    }

    HeurStartTime = clock();
    auto h        = generateHeuristicSoltion(g, tau, candidate);
    // std::cout << "heuristic solution size: " << h.size() << std::endl;

    if (false)
    {
        using std::cout;
        cout << "heuristic solution:\t";
        for (auto v : h)
            cout << v << "\t";
        cout << "\nheuristic colors:\t";
        for (auto v : h)
            cout << g.color[v] << "\t";
        cout << "\n";
    }

    HeuristicSize = h.size();

    verticeSet_t maximumKTauClique{};
    auto         lowebound = k;
    if (HeuristicSize >= lowebound)
    {
        maximumKTauClique = h;
        lowebound         = HeuristicSize + 1;
        g.topKTauCore(lowebound - 1, tau);
    }
    std::sort(candidate.begin(), candidate.end(),
              [&g](const CanSetEle a, const CanSetEle b)
              { return g.color[a.vertex] > g.color[b.vertex]; });

    BBStartTime = clock();
    for (auto it = candidate.begin(); it != candidate.end();)
    {
        auto u = it->vertex;
        it     = candidate.erase(it);
        if (std::min(g.topkCoreNumber[u] + 1, g.color[u]) >= lowebound)
        {
            verticeSet_t partial              = {u};
            auto         curMaximumKTauClique = branch(
                std::move(partial), 1, genSet(u, tau, candidate, partial, g),
                tau, lowebound, g.color, g);
            if (curMaximumKTauClique.size() > maximumKTauClique.size())
            {
                maximumKTauClique = curMaximumKTauClique;
                lowebound         = maximumKTauClique.size() + 1;
            }
        }
    }
    BBEndTime = clock();
    return vector<int>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace