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
size_t HeurDegreSize;
size_t HeurDegenSize;
size_t HeurColorSize;
size_t verticeSize_reduced;
size_t verticeSize_beforeBB;

size_t BranchmaxDegree = 0;
size_t iteration       = 0;

using UG = UncertainGraph;

vector<prob_t> colorMaxProb;

/**
 * @brief
 *
 * @param can the candidate set
 * @param v the vertex to be added to the partial set
 * @param target the minimum candidate probability in the new candidate set
 * @param g
 * @return CanSet_t
 */
CanSet_t updateCandidate(CanSet_t const &can, vID_t const v,
    prob_t const target, UG const &g)
{
    CanSet_t newCan;
    for (auto [u, p] : can)
    {
        auto it = g.isNeighbor(v, u);
        if (it)
        {
            if (auto prob = p * ((*it)->p); prob >= target)
                newCan.emplace_back(u, prob);
        }
    }
    return newCan;
}

static inline void CandCorePrun(CanSet_t &can, UG const &g,
    unsigned int const coreNum)
{
    std::erase_if(can,
        [&](CanSetEle c) { return g.topCoreNumber[c.vertex] < coreNum; });
    return;
}

/**
 * @brief Estimate whether the upper bound of the candidate set reaches
 * `expected` based on the color.
 * @details The clique probability of a clique with `expected` vertices selected
 * from the candidate set must satisfy: clique_probability × (p_blue × p_red) ≥
 * τ.
 *
 * @param pc
 * @param tau
 * @param g
 * @param expected
 * @return true the upper bound of the candidate set reaches expected
 * @return false
 */
bool colorUpperBound(PartCand const &pc, prob_t tau, subUG &g,
    unsigned long expected)
{
    std::fill(colorMaxProb.begin(), colorMaxProb.end(), PROB0);
    // Only one vertex of each color can be selected to form a clique.
    for (auto [u, p] : pc.getCandidate())
    {
        auto c          = g.colorNum[u];
        colorMaxProb[c] = std::max(colorMaxProb[c], p);
    }
    std::nth_element(colorMaxProb.begin(), colorMaxProb.begin() + expected,
        colorMaxProb.end(), [](prob_t a, prob_t b) { return a > b; });
    if (colorMaxProb[expected - 1] < tau) return false;

    auto curProb = colorMaxProb[0];
    for (auto i = 1U; i < expected; i++) curProb *= colorMaxProb[i];

    return (curProb * g.probTable[expected]) >= tau;
}

static verticeSet_t genHeurDgre(UG &g, prob_t tau)
{
    auto const heurDgrTimes = std::min(10, static_cast<int>(g.vertices.size()));

    auto vcp = g.vertices;
    std::nth_element(vcp.begin(), vcp.begin() + heurDgrTimes, vcp.end(),
        [&g](auto a, auto b) { return g.topTauDegree[a] > g.topTauDegree[b]; });

    CanSet_t     newCandidate;
    verticeSet_t heuristicSoltion;
    verticeSet_t cur;

    for (int t = 0; t < heurDgrTimes; t++)
    {
        auto v = vcp[t];
        for (auto &e : g.getEdgesOf(v)) newCandidate.emplace_back(e.v, e.p);
        cur.emplace(v);
        prob_t curProb = PROB1;
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
                [](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [u, p] = newCandidate.back();
            cur.emplace(u);
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, u, tau / curProb, g);
        }

        if (cur.size() > heuristicSoltion.size())
            heuristicSoltion = std::move(cur);
        cur.clear();
    }
    return heuristicSoltion;
}

static verticeSet_t genHeurDegen(UG &g, prob_t tau, CanSet_t candidate,
    unsigned int &lb)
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
                [](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [v, p] = newCandidate.back();
            newCandidate.pop_back();
            cur.emplace(v);
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, v, tau / curProb, g);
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

static verticeSet_t genHeurColor(UG &g, prob_t tau, CanSet_t candidate,
    unsigned int &lowerbound)
{
    verticeSet_t heuristicSoltion;

    auto gambleCand = candidate;

    int curHTimes = 0;
    while (!candidate.empty() && curHTimes < 3)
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
                [&g](CanSetEle a, CanSetEle b)
                {
                    if (g.color[a.vertex] == g.color[b.vertex])
                        return a.prob < b.prob;
                    else return g.color[a.vertex] > g.color[b.vertex];
                });
            auto [v, p] = newCandidate.back();
            cur.emplace(v);
            newCandidate.pop_back();
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, v, tau / curProb, g);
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
                if (g.color[a.vertex] == g.color[b.vertex])
                    return a.prob < b.prob;
                else return g.color[a.vertex] < g.color[b.vertex];
            });
        auto [v, p] = gambleCand.back();
        cur.insert(v);
        gambleCand.pop_back();
        curProb    *= p;
        gambleCand  = updateCandidate(gambleCand, v, tau / curProb, g);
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

verticeSet_t branch(PartCand &pc, prob_t curProb, unsigned int lb, prob_t tau,
    subUG &g, unsigned int ub)
{
    ++iteration;
    verticeSet_t maximumClique;

    auto sizeLowerBound = lb - std::min(pc.getPartialSize(), lb - 1);
    brchOrder.start();
    auto order = pc.getCandVert();
    std::sort(order.begin(), order.end(),
        [&g](vID_t a, vID_t b)
        {
            auto da = g.degrees[a];
            auto db = g.degrees[b];
            if (da == db) return a > b;
            else return g.degrees[a] > g.degrees[b];
        });
    brchOrder.stop();
    auto upperState = pc.saveState();

    // The number of vertices that still need to be selected from the candidate
    // set after selecting one vertex from it.
    auto remain = lb - std::min(lb - 1, pc.getPartialSize() + 1);
    while (order.size() >= sizeLowerBound)
    {
        brchUpdate.start();
        auto v = order.back();
        order.pop_back();
        assert(g.coreNum[v] + 1 >= lb);

        verticeSet_t nc;

        auto newProb  = curProb * pc.getVertProb(v);
        auto oldState = pc.saveState();

        pc.addToPart(v, g.getEdgesOf(v), tau / newProb);
        if (pc.getCandidateSize() >= remain)
        {
            // max candidate probability, which is p_blue
            auto mcp = pc.getMaxCandProb(remain - 1);

            // At least `remain` vertices need to be selected from the candidate
            // set. Therefore, the lower bound of the candidate probability
            // for the vertices retained in the candidate set is tau / newProb /
            // probTable[remain - 1] / mcp.
            auto redGreenProb  = newProb * g.probTable[remain - 1];
            redGreenProb      *= mcp;
            redGreenProb       = tau / redGreenProb;
            pc.prunByProb(redGreenProb, g.maxProb, remain);
        }
        brchUpdate.stop();
        if (pc.getCandidateSize() < remain)
        {
            if (pc.getPartialSize() < lb)
            {
                pc.delFromPart(oldState);
                continue;
            }
            brchNewAns.start();
            nc = pc.getPartVert();
            g.toTopKTauCore_fast(nc.size());
            brchNewAns.stop();
        }
        else
        {
            brchBound.start();
            auto cub = colorUpperBound(pc, tau / newProb, g, remain);
            brchBound.stop();
            if (!cub)
            {
                pc.delFromPart(oldState);
                continue;
            }
            nc = branch(pc, newProb, lb, tau, g, ub);
        }

        pc.delFromPart(oldState);

        if (auto s = nc.size(); s >= lb)
        {
            brchNewAns.start();
            lb            = s + 1;
            remain        = lb - std::min(lb - 1, pc.getPartialSize() + 1);
            maximumClique = std::move(nc);
            brchNewAns.stop();
            if (lb > ub) break;

            brchNewAns.start();
            // If a vertex in the partial set is deleted during the `toCore`
            // process, then there is no better solution in this branch.
            if (pc.checkByCoreNum(s, g.coreNum)) break;

            std::erase_if(order, [&g, s](auto v) { return g.coreNum[v] < s; });

            pc.prunByCoreNum(s, g.coreNum);
            assert(pc.getCandidateSize() == order.size());
            brchNewAns.stop();
        }
    }

    pc.restore(upperState);
    return maximumClique;
}

Timer helperInit;
Timer helperCore;
Timer helperVert;
Timer helperclUB;
Timer Helperbrch;
Timer helperCand;

void branchHelper(size_t lb, prob_t tau, UG &g, verticeSet_t &maxClique)
{
    iteration++;

    helperInit.start();
    vector<prob_t> probTable(g.maxCoreNumber + 2, PROB0);
    probTable[0] = PROB1;
    probTable[1] = PROB1;

    auto &maxDegree = BranchmaxDegree;
    for (auto v : g.vertices) maxDegree = std::max(maxDegree, g.degrees[v]);
    subUG    subg(maxDegree + 1, g.V, std::move(probTable));
    PartCand pc(maxDegree + 1);

    auto periphery = maxClique;
    periphery.erase(std::min_element(periphery.begin(), periphery.end(),
        [&g](vID_t a, vID_t b) { return g.degrees[a] < g.degrees[b]; }));

    vector<vID_t> order;
    std::copy_if(g.vertices.begin(), g.vertices.end(),
        std::back_inserter(order),
        [&periphery](vID_t v) { return !periphery.contains(v); });
    vector<bool> visited(g.V, false);
    vector<bool> buff(g.V, false);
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
        pc.setPartCand(subg.getEdgesOf(0));
        helperCand.stop();
        helperclUB.start();
        colorMaxProb.resize(subg.maxColor + 1, PROB0);
        auto cub = colorUpperBound(pc, tau, subg, lb - 1);
        helperclUB.stop();
        if (!cub) continue;
        Helperbrch.start();
        auto &&ans = branch(pc, PROB1, lb, tau, subg, ub);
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

vector<vID_t> searchMaximumKTauClique(UG &g, prob_t tau, algoType algotype)
{
    PreProTime.start();
    calDgreeTime.start();
    g.calTopDgrAndrmvLowProb(tau);
    calDgreeTime.stop();

    CanSet_t     candidate;
    verticeSet_t maximumKTauClique;

    heurDgrTime.start();
    maximumKTauClique       = genHeurDgre(g, tau);
    HeurDegreSize           = maximumKTauClique.size();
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
        return vector<vID_t>(maximumKTauClique.begin(),
            maximumKTauClique.end());
    }

    auto degenOrder = g.topKCoreDecompose(lowerbound - 1, tau, g.vertices);
    decompTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(maximumKTauClique.begin(),
            maximumKTauClique.end());
    }

    heurDgnTime.start();
    for (auto it = degenOrder.rbegin();
        it != degenOrder.rend() && g.topCoreNumber[*it] == g.maxCoreNumber;
        ++it)
    {
        candidate.emplace_back(*it, PROB1);
    }
    auto h        = genHeurDegen(g, tau, candidate, lowerbound);
    HeurDegenSize = h.size();
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurDgnTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(maximumKTauClique.begin(),
            maximumKTauClique.end());
    }

    coloringTime.start();
    g.colorize(degenOrder, lowerbound - 1);
    coloringTime.stop();

    heurColorTime.start();
    h             = genHeurColor(g, tau, candidate, lowerbound);
    HeurColorSize = h.size();
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurColorTime.stop();

    if (g.maxCoreNumber + 1 == HeurSize)
    {
        PreProTime.stop();
        return vector<vID_t>(maximumKTauClique.begin(),
            maximumKTauClique.end());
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
        return vector<vID_t>(maximumKTauClique.begin(),
            maximumKTauClique.end());

    branchHelper(lowerbound, tau, g, maximumKTauClique);

    brchBndTime.stop();
    return vector<vID_t>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace
