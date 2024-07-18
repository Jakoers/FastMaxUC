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
    unsigned int vertex;
    double       prob;
};

using CanSet_t     = std::vector<CanSetEle>;
using verticeSet_t = std::unordered_set<unsigned int>;

/**
 * @brief 更新可选集。保留可选集中v的邻居。
 *
 * @param can
 * @param v
 * @param target
 * @param g
 * @return CanSet_t
 */
CanSet_t updateCandidate(const CanSet_t &can, const unsigned int v,
                         const double target, const UncertainGraph &g)
{
    CanSet_t newCan;
    for (auto [u, p] : can)
    {
        const auto it = g.isNeighbor(v, u);
        if (it != g.edges[v].end())
        {
            if (auto prob = it->p * p; prob >= target)
                newCan.emplace_back(u, prob);
        }
    }
    return newCan;
}

verticeSet_t branch(verticeSet_t partial, double curProb, CanSet_t candidate,
                    size_t lowerbound, double tau, UncertainGraph &g)
{
    if (candidate.empty())
        return partial.size() >= lowerbound ? partial : verticeSet_t{};
    if (candidate.size() < lowerbound - partial.size())
        return {};

    verticeSet_t maximumClique;
    auto         sizeUpperBound = partial.size() + candidate.size();
    while (sizeUpperBound >= lowerbound)
    {
        auto [v, p] = candidate.back();
        candidate.pop_back();
        sizeUpperBound--;
        if (g.vertexUpperBound(v) < lowerbound - partial.size())
            continue;

        auto newPartial = partial;
        newPartial.insert(v);
        auto newProb      = curProb * p;
        auto newCandidate = updateCandidate(candidate, v, tau / newProb, g);
        auto newClique    = branch(std::move(newPartial), newProb,
                                   std::move(newCandidate), lowerbound, tau, g);
        if (newClique.size() >= lowerbound)
        {
            lowerbound    = newClique.size() + 1;
            maximumClique = std::move(newClique);

            // g.topKTauCore_fast(lowerbound - 1);
        }
    }

    return maximumClique;
}

static verticeSet_t generateHeuristicSoltion(UncertainGraph &g, double tau,
                                             CanSet_t candidate)
{
    auto         maxColor = g.color[candidate.back().vertex];
    verticeSet_t heuristicSoltion;

    auto HeurCmp = [&g](CanSetEle a, CanSetEle b)
    {
        if (a.prob == b.prob)
            return g.vertexUpperBound(a.vertex) < g.vertexUpperBound(b.vertex);
        else
            return a.prob < b.prob;
    };

    while (!candidate.empty() && g.color[candidate.back().vertex] == maxColor &&
           heuristicSoltion.size() < maxColor)
    {
        auto         start = candidate.back().vertex;
        verticeSet_t cur{start};
        candidate.pop_back();
        // candidate.erase(candidate.begin());

        auto newCandidate = updateCandidate(candidate, start, tau, g);
        auto curProb      = 1.0;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(), HeurCmp);
            auto [v, p] = newCandidate.back();
            // auto v       = it->vertex;
            curProb *= p;
            cur.emplace(v);
            // newCandidate.erase(it);
            newCandidate.pop_back();
            newCandidate = updateCandidate(newCandidate, v, tau / curProb, g);
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
        }
    }
    return heuristicSoltion;
}

vector<vID_t> searchMaximumKTauClique(UncertainGraph &g,
                                      unsigned int lowerbound, double tau,
                                      algoType algotype)
{
    preStartTime = clock();

    g.topKTauCore(lowerbound - 1, tau);
    verticeSize_reduced = g.vertices.size();
    if (verticeSize_reduced < lowerbound)
    {
        BBEndTime = clock();
        return {g.V};
    }
    degenStartTime  = clock();
    auto degenOrder = g.topKCoreDecomposition(lowerbound - 1, tau, g.vertices);
    colorStartTime  = clock();
    g.coloring(degenOrder);

    HeurStartTime1 = clock();
    // TODO: 每次core、truss生成后重新计算candidate
    CanSet_t candidate;
    // for (auto v : degenOrder)
    for (auto it = degenOrder.rbegin(); it != degenOrder.rend(); ++it)
    {
        candidate.emplace_back(*it, 1);
    }
    auto h        = generateHeuristicSoltion(g, tau, candidate);
    HeuristicSize = h.size();

    verticeSet_t maximumKTauClique;

    if (HeuristicSize >= lowerbound)
    {
        maximumKTauClique = std::move(h);
        lowerbound        = HeuristicSize + 1;
        g.topKTauCore_fast(lowerbound - 1);
    }

    HeurStartTime2 = clock();
    std::sort(candidate.begin(), candidate.end(),
              [&g](const CanSetEle a, const CanSetEle b)
              { return g.color[a.vertex] < g.color[b.vertex]; });

    h = generateHeuristicSoltion(g, tau, candidate);
    if (h.size() >= lowerbound)
    {
        HeuristicSize     = h.size();
        lowerbound        = h.size() + 1;
        maximumKTauClique = std::move(h);
        g.topKTauCore_fast(lowerbound - 1);
    }

    trussStartTime = clock();

    if (algotype == algoType::truss)
    {
        // g.topKtauTruss(lowerbound - 2, tau);
        g.CTCP(lowerbound, tau);
    }
    verticeSize_beforeBB = g.vertices.size();

    BBStartTime = clock();
    // saveToFile(g, "reduced.bin");
    // for (auto v : g.vertices)
    //     std::cout << v << " ";
    // std::cout << std::endl;

    candidate.clear();
    for (auto v : g.vertices)
        candidate.emplace_back(v, 1);

    if (g.vertices.size() > 0)
    {
        degenOrder = g.topKCoreDecomposition(lowerbound - 1, tau, g.vertices);
        g.coloring(degenOrder);

        // TODO: 测试不同的order，找效果最好的
        std::sort(candidate.begin(), candidate.end(),
                  [&g](const CanSetEle a, const CanSetEle b)
                  { return g.color[a.vertex] < g.color[b.vertex]; });
        auto bClique = branch({}, 1, std::move(candidate), lowerbound, tau, g);
        if (bClique.size() > maximumKTauClique.size())
            maximumKTauClique = std::move(bClique);
    }

    BBEndTime = clock();
    return vector<vID_t>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace