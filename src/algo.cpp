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
Timer calDgreeTime;
Timer heurDgrTime;
Timer decompTime;
Timer heurDgnTime;
Timer coloringTime;
Timer heurColorTime;
Timer trussTime;
Timer brchBndTime;
Timer updateTime;

size_t HeurSize;
size_t verticeSize_reduced;
size_t verticeSize_beforeBB;

size_t iteration = 0;

/**
 * @brief 更新可选集。保留可选集中v的邻居。
 *
 * @param can
 * @param v
 * @param target
 * @param g
 * @return CanSet_t
 */
CanSet_t updateCandidate(CanSet_t const &can, unsigned int const v,
double const target, UncertainGraph const &g)
{
    // auto     tbegin = clock();
    CanSet_t newCan;
    for (auto [u, p] : can)
    {
        auto it = g.isNeighbor(v, u);
        if (it != g.edges[v].end())
        {
#ifdef LOGPROB
            if (auto prob = it->p + p; prob >= target)
#else
            if (auto prob = it->p * p; prob >= target)
#endif
                newCan.emplace_back(u, prob);
        }
    }
    // updateTime += clock() - tbegin;
    return newCan;
}

void updateCandidate_linary(CanSet_t const &can, CanSet_t &newCan,
unsigned int const v, double const target, UncertainGraph const &g)
{
    updateTime.start();
    // CanSet_t newCan;
    // newCan.reserve(can.size());
    newCan.clear();

    auto et    = g.edges[v].begin();
    auto etend = g.edges[v].end();
    // subgraph里et->v一定小于v
    // for (auto ct = can.begin(); ct != can.end() && et != etend && et->v < v;)
    for (auto ct = can.begin(); ct != can.end() && et != etend;)
    {
        if (et->v < ct->vertex) et++;
        else if (et->v > ct->vertex) ct++;
        else
        {
#ifdef LOGPROB
            if (auto prob = et->p + ct->prob; prob >= target)
#else
            if (auto prob = et->p * ct->prob; prob >= target)
#endif
                newCan.emplace_back(ct->vertex, prob);
            et++;
            ct++;
        }
    }
    updateTime.stop();
    // return newCan;
    return;
}

static inline void CandCorePrun(
CanSet_t &can, UncertainGraph const &g, unsigned int const coreNum)
{
    std::erase_if(
    can, [&](CanSetEle c) { return g.topkCoreNumber[c.vertex] < coreNum; });
    return;
}

unsigned int colorUpperBound(
CanSet_t const &candidate, double const tau, UncertainGraph &g)
{
    // TODO: 记录颜色间的最大概率
    auto n = g.maxColor + 1;
#ifdef LOGPROB
    vector<double> colorMaxProb(n, -std::numeric_limits<double>::infinity());
#else
    vector<double> colorMaxProb(n, 0.0);
#endif
    // vector<vector<vID_t>> colorGroups(n);
    for (auto [u, p] : candidate)
    {
        auto c          = g.color[u];
        colorMaxProb[c] = std::max(colorMaxProb[c], p);
    }
    sort(colorMaxProb.begin(), colorMaxProb.end(),
    [](double a, double b) { return a > b; });
    auto ub1     = 0U;
    auto curProb = colorMaxProb[0];
#ifdef LOGPROB
    while (ub1 < n && curProb + g.probCoff[ub1] > tau)
#else
    while (ub1 < n && curProb * g.probCoff[ub1] > tau)
#endif
    {
        ub1++;
#ifdef LOGPROB
        curProb += colorMaxProb[ub1];
#else
        curProb *= colorMaxProb[ub1];
#endif
    }
    return ub1;
}

static verticeSet_t genHeurDgre(UncertainGraph &g, double tau)
{
    auto const heurDgrTimes = std::min(10, static_cast<int>(g.vertices.size()));

    auto vcp = g.vertices;
    std::nth_element(vcp.begin(), vcp.begin() + heurDgrTimes, vcp.end(),
    [&g](auto a, auto b) { return g.topkTauDegree[a] > g.topkTauDegree[b]; });

    CanSet_t     newCandidate;
    verticeSet_t heuristicSoltion;
    verticeSet_t cur;
    double       curProb;

    for (int t = 0; t < heurDgrTimes; t++)
    {
        auto v = vcp[t];
        for (auto &e : g.getVertexNeighbors(v))
            newCandidate.emplace_back(e.v, e.p);
        cur.emplace(v);
#ifdef LOGPROB
        curProb = 0.0;
#else
        curProb = 1.0;
#endif
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
            [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [u, p] = newCandidate.back();
            cur.emplace(u);
#ifdef LOGPROB
            curProb      += p;
            newCandidate  = updateCandidate(newCandidate, u, tau - curProb, g);
#else
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, u, tau / curProb, g);
#endif
        }

        if (cur.size() > heuristicSoltion.size())
            heuristicSoltion = std::move(cur);
        cur.clear();
    }
    // std::cout << "Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t genHeurDegen(
UncertainGraph &g, double tau, CanSet_t candidate, unsigned int &lowerbound)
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
#ifdef LOGPROB
        auto curProb = 0.0;
#else
        auto curProb = 1.0;
#endif
        while (!newCandidate.empty())
        {
            std::sort(newCandidate.begin(), newCandidate.end(),
            [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; });
            auto [v, p] = newCandidate.back();
            newCandidate.pop_back();
            cur.emplace(v);
#ifdef LOGPROB
            curProb      += p;
            newCandidate  = updateCandidate(newCandidate, v, tau - curProb, g);
#else
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, v, tau / curProb, g);
#endif
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
        }
        if (auto s = heuristicSoltion.size(); s > lowerbound)
        {
            lowerbound = s + 1;
            g.topKTauCore_fast(s);
            CandCorePrun(candidate, g, s);
            curHTimes = 0;
        }
    }
    // std::cout << "Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t genHeurColor(
UncertainGraph &g, double tau, CanSet_t candidate, unsigned int &lowerbound)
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
#ifdef LOGPROB
        auto curProb = 0.0;
#else
        auto curProb = 1.0;
#endif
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
#ifdef LOGPROB
            curProb      += p;
            newCandidate  = updateCandidate(newCandidate, v, tau - curProb, g);
#else
            curProb      *= p;
            newCandidate  = updateCandidate(newCandidate, v, tau / curProb, g);
#endif
        }

        if (cur.size() > heuristicSoltion.size())
        {
            heuristicSoltion = std::move(cur);
        }
        if (auto s = heuristicSoltion.size(); s > lowerbound)
        {
            lowerbound = s + 1;
            g.topKTauCore_fast(s);
            CandCorePrun(candidate, g, s);
            curHTimes = 0;
        }
    }

    // gamble
    CandCorePrun(gambleCand, g, lowerbound - 1);
    if (gambleCand.size() < lowerbound) return heuristicSoltion;
    auto start = gambleCand.back().vertex;
    auto cur   = verticeSet_t{start};
    gambleCand.pop_back();

    gambleCand = updateCandidate(gambleCand, start, tau, g);
#ifdef LOGPROB
    auto curProb = 0.0;
#else
    auto curProb = 1.0;
#endif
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
#ifdef LOGPROB
        curProb    += p;
        gambleCand  = updateCandidate(gambleCand, v, tau - curProb, g);
#else
        curProb    *= p;
        gambleCand  = updateCandidate(gambleCand, v, tau / curProb, g);
#endif
    }

    if (cur.size() > heuristicSoltion.size())
    {
        heuristicSoltion = std::move(cur);
    }
    if (auto s = heuristicSoltion.size(); s > lowerbound)
    {
        lowerbound = s + 1;
        g.topKTauCore_fast(s);
        CandCorePrun(candidate, g, s);
    }

    // std::cout << ", Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

verticeSet_t branch(verticeSet_t &partial, double curProb, CanSet_t &candidate,
size_t lowerbound, double tau, UncertainGraph &g, unsigned int ub)
{
    ++iteration;
    CanSet_t     newCand;
    verticeSet_t maximumClique;

    auto sizeUpperBound = partial.size() + candidate.size();
    while (!candidate.empty() && sizeUpperBound >= lowerbound)
    {
        auto [v, p] = candidate.back();
        candidate.pop_back();
        sizeUpperBound--;

        verticeSet_t nc;
#ifdef LOGPROB
        auto newProb = curProb + p;
        updateCandidate_linary(candidate, newCand, v, tau - newProb, g);
#else
        auto newProb = curProb * p;
        updateCandidate_linary(candidate, newCand, v, tau / newProb, g);
#endif
        if (newCand.size() == 0)
        {
            if (partial.size() + 1 < lowerbound) continue;
            nc = partial;
            nc.insert(v);
            g.topKTauCore_fast(nc.size());
        }
        else
        {
            // 只对大clique效果好，大部分时间都是在处理小clique
            auto cub = colorUpperBound(newCand, tau, g);
            if (cub + partial.size() + 1 < lowerbound) continue;
            partial.insert(v);
            nc = branch(partial, newProb, newCand, lowerbound, tau, g, ub);
            partial.erase(v);
        }
        if (auto s = nc.size(); s >= lowerbound)
        {
            lowerbound    = s + 1;
            maximumClique = std::move(nc);
            if (lowerbound > ub) break;

            // 如果paritial 中有个点被在toCore的过程中被删去
            // 则这个点不需要搜索了
            for (auto v : partial)
                if (g.topkCoreNumber[v] < s) break;

            CandCorePrun(candidate, g, s);
            sizeUpperBound = partial.size() + candidate.size();
        }
    }

    return maximumClique;
}

verticeSet_t branch_helper(
CanSet_t candidate, size_t lowerbound, double const tau, UncertainGraph &g)
{
    iteration++;
    verticeSet_t maximumClique;

    UncertainGraph subg(g.V);
    subg.probCoff.resize(g.maxCore + 2); // 会访问到g.maxCore+1
#ifdef LOGPROB
    subg.probCoff[0] = 0.0;
    subg.probCoff[1] = 0.0;
#else
    subg.probCoff[0] = 1.0;
    subg.probCoff[1] = 1.0;
#endif
    vector<bool> buff(g.V, false);
    CanSet_t     newCan;
    verticeSet_t paritial;

    vector<bool> visited(g.V, false);
    auto         order = g.vertices;
    std::sort(order.begin(), order.end(), [&g](vID_t a, vID_t b)
    { return g.topkCoreNumber[a] < g.topkCoreNumber[b]; });

    // while (candidate.size() >= lowerbound)
    while (order.size() >= lowerbound)
    {
        auto u     = order.back();
        visited[u] = true;
        order.pop_back();

        auto ub = g.getEGOGraph(subg, u, tau, lowerbound, buff, visited);
        if (ub < lowerbound) continue;
        newCan.clear();
        for (auto [v, p] : subg.edges[u])
            if (!visited[v]) { newCan.emplace_back(v, p); }
        auto cub = colorUpperBound(newCan, tau, subg);
        if (cub + 1 < lowerbound) continue;
        paritial.insert(u);
#ifdef LOGPROB
        auto ans = branch(paritial, 0.0, newCan, lowerbound, tau, subg, ub);
#else
        auto ans = branch(paritial, 1.0, newCan, lowerbound, tau, subg, ub);
#endif
        paritial.clear();
        if (auto s = ans.size(); s >= lowerbound)
        {
            lowerbound    = s + 1;
            maximumClique = std::move(ans);
            CandCorePrun(candidate, g, s);

            order.resize(candidate.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(),
            [&candidate, &g](size_t a, size_t b)
            {
                return g.topkCoreNumber[candidate[a].vertex]
                     < g.topkCoreNumber[candidate[b].vertex];
            });
        }
    }

    return maximumClique;
}

vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, unsigned int lowerbound, double tau, algoType algotype)
{
    calDgreeTime.start();

    g.topkTauDegree.resize(g.V);
    for (auto v : g.vertices)
    {
        auto d = 0U;
#ifdef LOGPROB
        auto q = 0.0;
#else
        auto q = 1.0;
#endif
        auto  i = 0U;
        auto  s = g.edges[v].size();
        auto &n = g.edges[v];
        for (; i != s; ++i)
        {
            auto p = n[i].p;
#ifdef LOGPROB
            q += p;
#else
            q *= p;
#endif
            if (q < tau) break;
            ++d;
        }
        g.topkTauDegree[v] = d;
        for (; (i != s) && (n[i].p > tau); ++i);
        n.resize(i);
    }
    calDgreeTime.stop();

    CanSet_t     candidate;
    verticeSet_t maximumKTauClique;

    heurDgrTime.start();
    maximumKTauClique = genHeurDgre(g, tau);
    HeurSize          = maximumKTauClique.size();
    lowerbound        = maximumKTauClique.size() + 1;
    heurDgrTime.stop();

    decompTime.start();
    g.topKTauCore(lowerbound - 1, tau);
    verticeSize_reduced = g.vertices.size();
    if (verticeSize_reduced < lowerbound)
    {
        decompTime.stop();
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());
    }

    auto degenOrder = g.topKCoreDecompose(lowerbound - 1, tau, g.vertices);
    decompTime.stop();

    heurDgnTime.start();
    // TODO: 每次core、truss生成后重新计算candidate
    for (auto it = degenOrder.rbegin();
         it != degenOrder.rend() && g.topkCoreNumber[*it] == g.maxCore; ++it)
    {
#ifdef LOGPROB
        candidate.emplace_back(*it, 0.0);
#else
        candidate.emplace_back(*it, 1.0);
#endif
    }
    auto h = genHeurDegen(g, tau, candidate, lowerbound);
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurDgnTime.stop();

    coloringTime.start();
    g.coloring(degenOrder, lowerbound - 1);
    coloringTime.stop();

    heurColorTime.start();
    h = genHeurColor(g, tau, candidate, lowerbound);
    if (auto hsize = h.size(); hsize > maximumKTauClique.size())
    {
        HeurSize          = hsize;
        maximumKTauClique = std::move(h);
    }
    heurColorTime.stop();

    trussTime.start();
    if (algotype == algoType::truss)
    {
        // g.topKtauTruss(lowerbound - 2, tau);
        g.CTCP(lowerbound, tau);
    }
    else
    {
        for (auto v : g.vertices)
            sort(g.edges[v].begin(), g.edges[v].end(),
            [](auto const &a, auto const &b) { return a.v < b.v; });
        g.sortFlag = UncertainGraph::SortBy::sortByVertexID;
    }
    verticeSize_beforeBB = g.vertices.size();
    trussTime.stop();

    brchBndTime.start();
    if (g.vertices.size() < lowerbound)
        return vector<vID_t>(
        maximumKTauClique.begin(), maximumKTauClique.end());

        // candidate.clear();
        // for (auto v : g.vertices)
#ifdef LOGPROB
        // candidate.emplace_back(v, 0.0);
#else
        // candidate.emplace_back(v, 1.0);
#endif

    // TODO: 测试不同的order，找效果最好的
    // std::sort(candidate.begin(), candidate.end(),
    //           [&g](const CanSetEle a, const CanSetEle b)
    //           { return g.color[a.vertex] < g.color[b.vertex]; });

    // branch 中更新candidate的时间占大头，即判断邻居的时间最久
    // 颜色排序虽然可以进行剪枝，但是节省的时间还没有truss最后按概率排序的时间长
    // 因此这里保持按顶点ID排序
    // auto bClique = branch({}, 1, std::move(candidate), lowerbound, tau,
    // g); auto bClique = branch({}, 1, candidate, lowerbound, tau, g);
    auto bClique = branch_helper(std::move(candidate), lowerbound, tau, g);
    if (bClique.size() > maximumKTauClique.size())
        maximumKTauClique = std::move(bClique);

    brchBndTime.stop();
    return vector<vID_t>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace
