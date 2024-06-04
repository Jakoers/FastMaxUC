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
std::clock_t colorStartTime;
std::clock_t HeurStartTime1;
std::clock_t HeurStartTime2;
std::clock_t trussStartTime;
std::clock_t BBStartTime;
std::clock_t BBEndTime;
size_t       HeuristicSize;
size_t       verticeSize_reduced;
size_t       verticeSize_beforeBB;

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
 * @param lowerBound 返回的clique的最小顶点数
 * @param requestLB 从可选集中选出的clique的最小顶点数
 * @param g
 * @return verticeSet_t
 */
static verticeSet_t branch(const verticeSet_t &&partial, double p,
                           CanSet_t candidate, double tau, size_t lowerBound,
                           size_t requestLB, const UncertainGraph &g)
{
    if (candidate.size() < requestLB)
        return {};
    if (candidate.empty())
    {
        return partial.size() >= lowerBound ? partial : verticeSet_t{};
    }

    verticeSet_t curMax;
    for (auto it = candidate.begin(); it != candidate.end();)
    {
        auto [u, q] = *it;
        it          = candidate.erase(it);
        if (static_cast<size_t>(std::min(g.topkCoreNumber[u] + 1, g.color[u])) <
            requestLB)
        {
            continue;
        }

        auto newPart = partial;
        newPart.insert(u);
        auto newProb = p * q;
        auto newCand = genSet(u, tau / newProb, candidate, newPart, g);
        auto newMax  = branch(std::move(newPart), newProb, newCand, tau,
                              lowerBound, requestLB - 1, g);
        if (newMax.size() >= lowerBound)
        {
            curMax     = newMax;
            lowerBound = curMax.size() + 1;
            requestLB  = curMax.size() - partial.size() + 1;
        }
        else if (newMax.size() > curMax.size())
        {
            curMax    = newMax;
            requestLB = curMax.size() - partial.size() + 1;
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
           heuristicSoltion.size() < static_cast<size_t>(maxColor))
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

    g.topKTauCore(k - 1, tau);
    verticeSize_reduced = g.vertices.size();
    degenStartTime      = clock();
    auto degenOrder     = g.topKCoreDecomposition(k - 1, tau, g.vertices);
    colorStartTime      = clock();
    g.coloring(degenOrder);

    HeurStartTime1 = clock();
    // TODO: 每次core、truss生成后重新计算candidate
    CanSet_t candidate;
    for (auto v : degenOrder)
    {
        candidate.emplace_back(v, 1);
    }
    auto h        = generateHeuristicSoltion(g, tau, candidate);
    HeuristicSize = h.size();

    verticeSet_t maximumKTauClique;
    size_t       lowerbound = k;
    if (HeuristicSize >= lowerbound)
    {
        maximumKTauClique = std::move(h);
        lowerbound        = HeuristicSize + 1;
        g.topKTauCore_fast(lowerbound - 1);
    }

    HeurStartTime2 = clock();
    std::sort(candidate.begin(), candidate.end(),
              [&g](const CanSetEle a, const CanSetEle b)
              { return g.color[a.vertex] > g.color[b.vertex]; });

    h = generateHeuristicSoltion(g, tau, candidate);
    if (h.size() >= lowerbound)
    {
        HeuristicSize     = h.size();
        lowerbound        = h.size() + 1;
        maximumKTauClique = std::move(h);
        g.topKTauCore_fast(lowerbound - 1);
    }

    trussStartTime = clock();

    g.topKtauTruss(lowerbound - 2, tau);
    verticeSize_beforeBB = g.vertices.size();

    BBStartTime = clock();
    candidate.clear();
    for (auto v : g.vertices)
    {
        candidate.emplace_back(v, 1);
    }

    // TODO: 测试不同的order，找效果最好的
    std::sort(candidate.begin(), candidate.end(),
              [&g](const CanSetEle a, const CanSetEle b)
              { return g.color[a.vertex] > g.color[b.vertex]; });

    for (auto it = candidate.begin(); it != candidate.end();)
    {
        if (candidate.size() < lowerbound)
            break;
        auto u = it->vertex;
        it     = candidate.erase(it);
        if (static_cast<size_t>(
                std::min(g.topkCoreNumber[u] + 1, g.color[u])) >= lowerbound)
        {
            verticeSet_t partial              = {u};
            auto         curMaximumKTauClique = branch(
                std::move(partial), 1, genSet(u, tau, candidate, partial, g),
                tau, lowerbound, lowerbound - 1, g);
            if (curMaximumKTauClique.size() > maximumKTauClique.size())
            {
                maximumKTauClique = curMaximumKTauClique;
                lowerbound        = maximumKTauClique.size() + 1;
            }
        }
    }
    BBEndTime = clock();
    return vector<int>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace