#include "algo.hpp"

#include <algorithm>
#include "utils.hpp"

using std::vector;
using std::unordered_set;
using std::pair;
using std::copy_if;

namespace GraphNameSpace
{

struct CanSetEle
{
    id_t   vertex;
    double prob;
};

using CanSet_t = vector<CanSetEle>;

/**
 * @brief
 *
 * @param v 新加入的点
 * @param target 最小的概率
 * @param set 原可选集
 * @param g
 * @return CanSet_t
 */
static CanSet_t genSet(const id_t v, double target, CanSet_t &set,
                       const UncertainGraph &g)
{
    CanSet_t newSet;
    auto     neighbors = g.getVertexNeighbors(v);
    for (auto [u, p] : set)
    {
        auto newProb = p * g.getEdgeProbability(u, v);
        if (neighbors.find(u) != neighbors.end() && newProb >= target)
        {
            newSet.push_back({u, newProb});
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
static verticeSet_t branch(verticeSet_t partial, double p, CanSet_t candidate,
                           double tau, int lowerBound,
                           const vector<int> &colors, const UncertainGraph &g)
{
    if (candidate.empty())
    {
        return lowerBound <= 0 ? partial : verticeSet_t{};
    }

    --lowerBound;
    verticeSet_t curMax = verticeSet_t{};
    for (auto [u, q] : candidate)
    {
        if (colors[u] < lowerBound || p * q < tau)
        {
            continue;
        }

        auto newPart = partial;
        newPart.insert(u);
        auto newProb = p * q;
        auto newCand = genSet(u, tau / newProb, candidate, g);
        auto newMax =
            branch(newPart, newProb, newCand, tau, lowerBound, colors, g);
        if (newMax.size() > curMax.size())
        {
            curMax     = newMax;
            lowerBound = curMax.size() - partial.size();
        }
    }
    return curMax;
}

verticeSet_t searchMaximumKTauClique(UncertainGraph &g, int k, double tau)
{
    g.toTopkTauCore(k, tau);
    auto degenOrder = getDegeneracyOrder(g, tau);
    auto colors     = getColor(g, degenOrder);
    auto colorOrder = argmax(colors);

    // TODO: 兼容编号从0开始的情况
    colorOrder.pop_back(); // 删除零号元素

    CanSet_t candidate{};
    for (auto v : colorOrder)
    {
        candidate.push_back({v, 1});
    }

    verticeSet_t maximumKTauClique{};
    auto         lowebound = k;
    for (auto it = candidate.begin(); it != candidate.end();)
    {
        auto u = it->vertex;
        it     = candidate.erase(it);
        if (colors[u] >= lowebound)
        {
            auto curMaximumKTauClique =
                branch({u}, 1, genSet(u, tau, candidate, g), tau, lowebound,
                       colors, g);
            if (curMaximumKTauClique.size() > maximumKTauClique.size())
            {
                maximumKTauClique = curMaximumKTauClique;
                lowebound         = maximumKTauClique.size() + 1;
            }
        }
    }
    return maximumKTauClique;
}
} // namespace GraphNameSpace