#include "config.h"
#include "algo.hpp"

// #include <algorithm>
#include "utils.hpp"
#include <unordered_set>
#include <bitset>
#include <limits>

using std::copy_if;
using std::pair;
using std::unordered_set;
using std::vector;

#include <iostream>

namespace GraphNameSpace
{
Timer PreProTime;
Timer calDgreeTime;
Timer heurDgrTime;
Timer decompTime;
Timer heurDgnTime;
Timer coloringTime;
Timer heurColorTime;
Timer edgeSortTime;
Timer trussTime;
Timer brchBndTime;
Timer updateTime;

Timer fastCoreTime;

size_t HeurSize;
size_t verticeSize_reduced;
size_t verticeSize_beforeBB;

size_t BranchmaxDegree = 0;
size_t iteration       = 0;

using UG = UncertainGraph;

/**
 * @brief 更新可选集。保留可选集中v的邻居。
 *
 * @param can
 * @param v
 * @param target
 * @param g
 * @return CanSet_t
 */
CanSet_t updateCandidate(
CanSet_t const &can, vID_t const v, double const target, UG const &g)
{
    // auto     tbegin = clock();
    CanSet_t newCan;
    for (auto [u, p] : can)
    {
        auto it = g.isNeighbor(v, u);
        if (it)
        {
            if (auto prob = pbMul((*it)->p, p); prob >= target)
                newCan.emplace_back(u, prob);
        }
    }
    // updateTime += clock() - tbegin;
    return newCan;
}

void updateCandidate_linary(CanSet_t const &can, CanSet_t &newCan, vID_t v,
double target, size_t remain, subUG const &g)
{
    newCan.clear();

    auto et    = g.edges.begin() + g.begins[v];
    auto etend = et + g.degrees[v];
    assert(remain < g.probCoff.size());
    target -= g.probCoff[remain - 1];

    for (auto ct = can.begin(); ct != can.end() && et != etend;)
    {
        // assert(et->p <= 0.0);
        if (et->v < ct->vertex) et++;
        else if (et->v > ct->vertex) ct++;
        else
        {
            if (auto prob = pbMul(et->p, ct->prob);
            pbMul(prob, pbPow(g.maxProb[et->v], remain - 1)) >= target)
                newCan.emplace_back(ct->vertex, prob);
            et++;
            ct++;
        }
    }
    return;
}

static inline void CandCorePrun(
CanSet_t &can, UG const &g, unsigned int const coreNum)
{
    std::erase_if(
    can, [&](CanSetEle c) { return g.topCoreNumber[c.vertex] < coreNum; });
    return;
}

static inline void CandCorePrun(
CanSet_t &can, subUG const &g, unsigned int const coreNum)
{
    std::erase_if(
    can, [&](CanSetEle &c) { return g.coreNum[c.vertex] < coreNum; });
    return;
}

unsigned int colorUpperBound(
CanSet_t const &candidate, double const tau, subUG &g)
{
    // TODO: 记录颜色间的最大概率
    auto           n = g.maxColor + 1;
    vector<prob_t> colorMaxProb(n, PROB0);
    // vector<vector<vID_t>> colorGroups(n);
    for (auto [u, p] : candidate)
    {
        auto c          = g.colorNum[u];
        colorMaxProb[c] = std::max(colorMaxProb[c], p);
    }
    sort(colorMaxProb.begin(), colorMaxProb.end(), std::greater<double>());
    auto ub1     = 0U;
    auto curProb = colorMaxProb[0];
    while (ub1 < n && pbMul(curProb, g.probCoff[ub1 + 1]) >= tau)
    {
        ub1++;
        curProb = pbMul(curProb, colorMaxProb[ub1]);
    }
    return ub1;
}

bool colorUpperBound(
CanSet_t const &candidate, double const tau, subUG &g, unsigned long expected)
{
    auto           n = g.maxColor + 1;
    vector<prob_t> colorMaxProb(n, PROB0);
    for (auto [u, p] : candidate)
    {
        auto c          = g.colorNum[u];
        colorMaxProb[c] = std::max(colorMaxProb[c], p);
    }
    std::nth_element(colorMaxProb.begin(), colorMaxProb.begin() + expected,
    colorMaxProb.end(), [](double a, double b) { return a > b; });
    if (colorMaxProb[expected - 1] < tau) return false;

    auto curProb = colorMaxProb[0];
    for (auto i = 1U; i < expected; i++)
        curProb = pbMul(curProb, colorMaxProb[i]);

    return pbMul(curProb, g.probCoff[expected]) >= tau;
}

static verticeSet_t genHeurDgre(UG &g, double tau)
{
    auto const heurDgrTimes = std::min(10, static_cast<int>(g.vertices.size()));

    auto vcp = g.vertices;
    std::nth_element(vcp.begin(), vcp.begin() + heurDgrTimes, vcp.end(),
    [&g](auto a, auto b) { return g.topTauDegree[a] > g.topTauDegree[b]; });

    CanSet_t     newCandidate;
    verticeSet_t heuristicSoltion;
    verticeSet_t cur;
    double       curProb;

    for (int t = 0; t < heurDgrTimes; t++)
    {
        auto v = vcp[t];
        for (auto &e : g.getEdgesOf(v)) newCandidate.emplace_back(e.v, e.p);
        cur.emplace(v);
        curProb = PROB1;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
            [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [u, p] = newCandidate.back();
            cur.emplace(u);
            curProb = pbMul(curProb, p);
            newCandidate
            = updateCandidate(newCandidate, u, pbDiv(tau, curProb), g);
        }

        if (cur.size() > heuristicSoltion.size())
            heuristicSoltion = std::move(cur);
        cur.clear();
    }
    // std::cout << "Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t genHeurDegen(
UG &g, double tau, CanSet_t candidate, unsigned int &lb)
{
    verticeSet_t heuristicSoltion;

    int curHTimes = 0;
    while (!candidate.empty() && curHTimes < 5)
    {
        curHTimes++;
        auto         start = candidate.back().vertex;
        verticeSet_t cur{start};
        candidate.pop_back();

        auto newCandidate = updateCandidate(candidate, start, tau, g);
        auto curProb      = PROB1;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
            [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [v, p] = newCandidate.back();
            newCandidate.pop_back();
            cur.emplace(v);
            curProb = pbMul(curProb, p);
            newCandidate
            = updateCandidate(newCandidate, v, pbDiv(tau, curProb), g);
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
            if (auto s = heuristicSoltion.size(); s >= lb)
            {
                lb = s + 1;
                g.toTopKTauCore_fast(s);
                CandCorePrun(candidate, g, s);
                curHTimes = 0;
            }
        }
    }
    return heuristicSoltion;
}

static verticeSet_t genHeurColor(
UG &g, double tau, CanSet_t candidate, unsigned int &lowerbound)
{
    verticeSet_t heuristicSoltion;

    auto gambleCand = candidate;

    int curHTimes = 0;
    while (!candidate.empty() && curHTimes < 3)
    /*&& heuristicSoltion.size() < maxColor)*/
    {
        curHTimes++;
        auto         start = candidate.back().vertex;
        verticeSet_t cur{start};
        candidate.pop_back();
        // candidate.erase(candidate.begin());

        auto newCandidate = updateCandidate(candidate, start, tau, g);
        auto curProb      = PROB1;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
            [&g](CanSetEle a, CanSetEle b)
            {
                if (g.color[a.vertex] == g.color[b.vertex])
                    return a.prob < b.prob;
                else return g.color[a.vertex] > g.color[b.vertex];
            });
            auto [v, p] = newCandidate.back();
            cur.emplace(v);
            newCandidate.pop_back();
            curProb = pbMul(curProb, p);
            newCandidate
            = updateCandidate(newCandidate, v, pbDiv(tau, curProb), g);
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
            if (auto s = heuristicSoltion.size(); s >= lowerbound)
            {
                lowerbound = s + 1;
                g.toTopKTauCore_fast(s);
                CandCorePrun(candidate, g, s);
                curHTimes = 0;
            }
        }
    }

    // gamble
    CandCorePrun(gambleCand, g, lowerbound - 1);
    if (gambleCand.size() < lowerbound) return heuristicSoltion;
    auto start = gambleCand.back().vertex;
    auto cur   = verticeSet_t{start};
    gambleCand.pop_back();

    gambleCand   = updateCandidate(gambleCand, start, tau, g);
    auto curProb = PROB1;
    while (!gambleCand.empty())
    {
        std::sort(gambleCand.begin(), gambleCand.end(),
        [&g](CanSetEle a, CanSetEle b)
        {
            if (g.color[a.vertex] == g.color[b.vertex]) return a.prob < b.prob;
            else return g.color[a.vertex] < g.color[b.vertex];
        });
        auto [v, p] = gambleCand.back();
        cur.insert(v);
        gambleCand.pop_back();
        curProb    = pbMul(curProb, p);
        gambleCand = updateCandidate(gambleCand, v, pbDiv(tau, curProb), g);
    }

    if (cur.size() > heuristicSoltion.size())
    {
        heuristicSoltion = std::move(cur);
        if (auto s = heuristicSoltion.size(); s >= lowerbound)
        {
            lowerbound = s + 1;
            g.toTopKTauCore_fast(s);
            CandCorePrun(candidate, g, s);
        }
    }

    return heuristicSoltion;
}

Timer brchOrder;
Timer brchUpdate;
Timer brchNewAns;
Timer brchBound;

verticeSet_t branch(verticeSet_t &partial, double curProb, CanSet_t &candidate,
size_t lowerbound, double tau, subUG &g, unsigned int ub)
{
    ++iteration;
    CanSet_t     newCand;
    verticeSet_t maximumClique;

    // auto sizeUpperBound = partial.size() + candidate.size();
    auto sizeLowerBound = lowerbound - std::min(partial.size(), lowerbound - 1);
    brchOrder.start();
    vector<size_t> order(candidate.size());
    std::iota(order.begin(), order.end(), 0UL);
    std::sort(order.begin(), order.end(), [&candidate, &g](size_t a, size_t b)
    {
        return g.degrees[candidate[a].vertex] > g.degrees[candidate[b].vertex];
    });
    brchOrder.stop();

    // while (!candidate.empty() && sizeUpperBound >= lowerbound)
    auto newPariSize = partial.size() + 1;
    while (order.size() >= sizeLowerBound)
    {
        brchUpdate.start();
        auto [v, p]                  = candidate[order.back()];
        candidate[order.back()].prob = -std::numeric_limits<double>::infinity();
        order.pop_back();

        verticeSet_t nc;
        auto         newProb = pbMul(curProb, p);
        updateCandidate_linary(candidate, newCand, v, pbDiv(tau, newProb),
        lowerbound - std::min(lowerbound - 1, partial.size() + 1), g);
        brchUpdate.stop();
        if (newCand.size() == 0)
        {
            if (partial.size() + 1 < lowerbound) continue;
            brchNewAns.start();
            nc = partial;
            nc.insert(v);
            g.toTopKTauCore_fast(nc.size());
            brchNewAns.stop();
        }
        else
        {
            brchBound.start();
            auto hasEnoughColor = colorUpperBound(newCand, tau, g,
            lowerbound - std::min(lowerbound - 1, newPariSize));
            brchBound.stop();
            if (!hasEnoughColor) continue;
            partial.insert(v);
            nc = branch(partial, newProb, newCand, lowerbound, tau, g, ub);
            partial.erase(v);
        }

        if (auto s = nc.size(); s >= lowerbound)
        {
            brchNewAns.start();
            lowerbound    = s + 1;
            maximumClique = std::move(nc);
            brchNewAns.stop();
            if (lowerbound > ub) break;

            brchNewAns.start();
            // 如果paritial 中有个点被在toCore的过程中被删去
            // 则这个点不需要搜索了
            for (auto v : partial)
                if (g.coreNum[v] < s) break;

            std::erase_if(order, [&g, &candidate, s](auto v)
            { return g.coreNum[candidate[v].vertex] < s; });
            for (auto &[v, p] : candidate)
            {
                if (g.coreNum[v] < s)
                    candidate[v].prob
                    = -std::numeric_limits<double>::infinity();
            }
            brchNewAns.stop();
        }
    }

    return maximumClique;
}

Timer helperInit;
Timer helperCore;
Timer helperVert;
Timer helperclUB;
Timer Helperbrch;
Timer helperCand;

void branchHelper(size_t lb, double tau, UG &g, verticeSet_t &maxClique)
{
    iteration++;
    // verticeSet_t maximumClique;

    helperInit.start();
    vector<double> probCoff(g.maxCoreNumber + 2);
    probCoff[0] = PROB1;
    probCoff[1] = PROB1;
    // size_t maxDegree = 0;
    auto &maxDegree = BranchmaxDegree;
    for (auto v : g.vertices) maxDegree = std::max(maxDegree, g.degrees[v]);
    subUG subg(maxDegree + 1, g.V, std::move(probCoff));

    auto periphery = maxClique;
    periphery.erase(std::min_element(periphery.begin(), periphery.end(),
    [&g](vID_t a, vID_t b) { return g.degrees[a] < g.degrees[b]; }));
    /*{ return g.topCoreNumber[a] < g.topCoreNumber[b]; }));*/

    // assert(std::find(g.vertices.begin(), g.vertices.end(), 4328) ==
    // g.vertices.end());

    vector<vID_t> order;
    std::copy_if(g.vertices.begin(), g.vertices.end(),
    std::back_inserter(order),
    [&periphery](vID_t v) { return !periphery.contains(v); });
    // std::sort(order.begin(), order.end(), [&g](vID_t a, vID_t b)
    // { return g.topCoreNumber[a] < g.topCoreNumber[b]; });
    vector<bool> visited(g.V, false);
    vector<bool> buff(g.V, false);
    verticeSet_t partial;
    CanSet_t     newCan;
    helperInit.stop();
    while (!order.empty())
    {
        helperVert.start();
        auto u = order.back();
        order.pop_back();
        visited[u] = true;
        helperVert.stop();
        auto ub = subg.getSubGraph(u, g, tau, lb, visited);
        if (ub < lb) continue;
        helperCand.start();
        newCan.clear();
        for (auto [v, p] : subg.getEdgesOf(0)) newCan.emplace_back(v, p);
        helperCand.stop();
        helperclUB.start();
        auto cub = colorUpperBound(newCan, tau, subg);
        helperclUB.stop();
        if (cub + 1 < lb) continue;
        Helperbrch.start();
        partial.insert(0);
        auto &&ans = branch(partial, PROB1, newCan, lb, tau, subg, ub);
        partial.clear();
        Helperbrch.stop();

        helperCore.start();
        if (auto s = ans.size(); s >= lb)
        {
            fastCoreTime.start();
            lb = s + 1;
            for (auto v : maxClique)
            {
                if (!visited[v] && !ans.contains(v)) order.push_back(v);
            }
            maxClique.clear();
            for (auto v : ans) maxClique.insert(subg.backward[v]);
            g.toTopKTauCore_fast(s);
            std::erase_if(order, [&g, &maxClique, s](vID_t v)
            { return (g.topCoreNumber[v] < s) || maxClique.contains(v); });
            sort(order.begin(), order.end());
            fastCoreTime.stop();
        }
        helperCore.stop();
    }

    return;
}

vector<vID_t> searchMaximumKTauClique(UG &g, double tau, algoType algotype)
{
    PreProTime.start();
    calDgreeTime.start();
    g.calTopDgrAndrmvLowProb(tau);
    calDgreeTime.stop();

    CanSet_t     candidate;
    verticeSet_t maximumKTauClique;

    heurDgrTime.start();
    maximumKTauClique       = genHeurDgre(g, tau);
    HeurSize                = maximumKTauClique.size();
    unsigned int lowerbound = maximumKTauClique.size() + 1;
    heurDgrTime.stop();

    decompTime.start();
    g.toTopKTauCore(lowerbound - 1, tau);
    verticeSize_reduced = g.vertices.size();
    if (verticeSize_reduced < lowerbound)
    {
        decompTime.stop();
        PreProTime.stop();
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());
    }

    auto degenOrder = g.topKCoreDecompose(lowerbound - 1, tau, g.vertices);
    decompTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());
    }

    heurDgnTime.start();
    // TODO: 每次core、truss生成后重新计算candidate
    for (auto it = degenOrder.rbegin();
    it != degenOrder.rend() && g.topCoreNumber[*it] == g.maxCoreNumber; ++it)
    {
        candidate.emplace_back(*it, PROB1);
    }
    auto h = genHeurDegen(g, tau, candidate, lowerbound);
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurDgnTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());
    }

    coloringTime.start();
    g.colorize(degenOrder, lowerbound - 1);
    coloringTime.stop();

    heurColorTime.start();
    h = genHeurColor(g, tau, candidate, lowerbound);
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurColorTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());
    }

    edgeSortTime.start();
    g.sortEdges(UncertainGraph::SortBy::VertexID);
    edgeSortTime.stop();

    trussTime.start();
    if (algotype == algoType::truss)
    {
        // g.toTopKtauTruss(lowerbound - 2, tau);
        g.CTCP(lowerbound, tau);
    }
    trussTime.stop();
    verticeSize_beforeBB = g.vertices.size();

    PreProTime.stop();
    brchBndTime.start();
    if (g.vertices.size() < lowerbound)
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());

    branchHelper(lowerbound, tau, g, maximumKTauClique);

    brchBndTime.stop();
    return vector<vID_t>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace
