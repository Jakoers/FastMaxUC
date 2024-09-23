#include "algo.hpp"

// #include <algorithm>
#include "utils.hpp"
#include <unordered_set>
#include <bitset>

using std::copy_if;
using std::pair;
using std::unordered_set;
using std::vector;

#include <iostream>

namespace GraphNameSpace
{
std::clock_t preStart       = 0;
std::clock_t degenStart     = 0;
std::clock_t colorStart     = 0;
std::clock_t HeurDegenStart = 0;
std::clock_t HeurColorStart = 0;
std::clock_t trussStartTime = 0;
std::clock_t BBStart        = 0;
std::clock_t BBEnd          = 0;
size_t       HeuristicSize;
size_t       verticeSize_reduced;
size_t       verticeSize_beforeBB;
std::clock_t updateTime = 0;

size_t iteration;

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
CanSet_t const &can, unsigned int const v, double const target,
UncertainGraph const &g
)
{
    // auto     tbegin = clock();
    CanSet_t newCan;
    for (auto [u, p] : can)
    {
        auto const it = g.isNeighbor(v, u);
        if (it != g.edges[v].end())
        {
            if (auto prob = it->p * p; prob >= target)
                newCan.emplace_back(u, prob);
        }
    }
    // updateTime += clock() - tbegin;
    return newCan;
}

CanSet_t updateCandidate_linary(
CanSet_t const &can, unsigned int const v, double const target,
UncertainGraph const &g
)
{
    auto     tbegin = clock();
    CanSet_t newCan;
    newCan.reserve(can.size());

    auto et    = g.edges[v].begin();
    auto etend = g.edges[v].end();
    // for (auto [u, p] : can)
    for (auto ct = can.begin(); ct != can.end() && et != etend && et->v < v;)
    {
        if (et->v < ct->vertex) et++;
        else if (et->v > ct->vertex) ct++;
        else
        {
            if (auto prob = et->p * ct->prob; prob >= target)
                newCan.emplace_back(ct->vertex, prob);
            et++;
            ct++;
        }
    }
    updateTime += clock() - tbegin;
    return newCan;
}

CanSet_t
CandCorePrun(CanSet_t can, UncertainGraph const &g, unsigned int const coreNum)
{
    auto cur = can.begin();
    for (auto it = can.begin(); it != can.end(); it++)
    {
        if (g.topkCoreNumber[it->vertex] >= coreNum)
        {
            *cur = std::move(*it);
            cur++;
        }
    }
    can.erase(cur, can.end());
    // std::cout << "[" << ((tag != nullptr) ? tag : " ") << "]" << "up to "
    //           << coreNum << "\n";
    return can;
}

unsigned int colorUpperBound(
CanSet_t const &candidate, verticeSet_t const &partial, double const tau,
UncertainGraph &g
)
{
    unsigned int   n = g.maxColor + 1;
    vector<double> colorMaxProb(n, 0.0);
    // vector<vector<vID_t>> colorGroups(n);
    for (auto [u, p] : candidate)
    {
        auto c          = g.color[u];
        colorMaxProb[c] = std::max(colorMaxProb[c], p);
    }
    sort(colorMaxProb.begin(), colorMaxProb.end(), [](double a, double b) {
        return a > b;
    });
    unsigned int ub1     = 0U;
    auto         curProb = colorMaxProb[0];
    while (curProb > tau && ub1 < n)
    {
        ub1++;
        curProb *= colorMaxProb[ub1];
    }

    /*
        for(auto [u, p] : candidate)
            colorGroups[g.color[u]].push_back(u);

        for(auto v: partial)
        {
            std::fill(colorMaxProb.begin(), colorMaxProb.end(), 0.0);
            for(const auto &cg:colorGroups)
            {
                auto ct = cg.begin();
                auto ctend = cg.end();
                for(auto et = g.edges[v].begin(); ct != ctend; ++ct)
                {

                }
            }
        }
    */
    return ub1;
}

verticeSet_t branch(
verticeSet_t partial, double curProb, CanSet_t candidate, size_t lowerbound,
double tau, UncertainGraph &g
)
{
    ++iteration;
    if (candidate.empty())
    {
        if (partial.size() < lowerbound) return verticeSet_t{};

        auto s = partial.size();
        g.topKTauCore_fast(s);
        return partial;
    }
    if (candidate.size() < lowerbound - partial.size()) return {};

    verticeSet_t maximumClique;
    auto         sizeUpperBound = partial.size() + candidate.size();
    while (sizeUpperBound >= lowerbound)
    {
        auto [v, p] = candidate.back();
        candidate.pop_back();
        sizeUpperBound--;
        // if (g.vertexUpperBound(v) < lowerbound - partial.size())
        //     continue;

        auto newPartial = partial;
        newPartial.insert(v);
        auto newProb = curProb * p;
        auto newCandidate
        = updateCandidate_linary(candidate, v, tau / newProb, g);
        // 只对大clique效果好，大部分时间都是在处理小clique
        auto cub = colorUpperBound(newCandidate, newPartial, tau, g);
        if (cub + newPartial.size() < lowerbound) continue;
        auto newClique = branch(
        std::move(newPartial), newProb, std::move(newCandidate), lowerbound,
        tau, g
        );
        if (newClique.size() >= lowerbound)
        {
            lowerbound    = newClique.size() + 1;
            maximumClique = std::move(newClique);

            // 如果paritial 中有个点被在toCore的过程中被删去
            // 则这个partial 不需要搜索了
            for (auto u : partial)
            {
                if (!std::binary_search(
                    g.vertices.begin(), g.vertices.end(), u
                    ))
                    // break;
                    return maximumClique;
            }

            // 清理candidate中被删去的点
            auto            Csize   = candidate.size();
            decltype(Csize) curSize = 0;
            for (decltype(Csize) i = 0; i < Csize; i++)
            {
                if (std::binary_search(
                    g.vertices.begin(), g.vertices.end(), candidate[i].vertex
                    ))
                {
                    candidate[curSize] = std::move(candidate[i]);
                    curSize++;
                }
            }
            candidate.resize(curSize);
            sizeUpperBound = partial.size() + curSize;
        }
    }

    return maximumClique;
}

static verticeSet_t
generateHeuristicSoltion(UncertainGraph &g, double tau, CanSet_t candidate)
{
    auto         maxColor = g.color[candidate.back().vertex];
    verticeSet_t heuristicSoltion;

    auto HeurCmp = [&g](CanSetEle a, CanSetEle b)
    {
        if (a.prob == b.prob)
            return g.vertexUpperBound(a.vertex) < g.vertexUpperBound(b.vertex);
        else return a.prob < b.prob;
    };

    int hTimes = 0;
    while (!candidate.empty() && g.color[candidate.back().vertex] == maxColor
           && heuristicSoltion.size() < maxColor)
    {
        hTimes++;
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
    std::cout << "Heuristic times:" << hTimes
              << ", Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t
genHeurDgre(UncertainGraph &g, double tau, CanSet_t candidate)
{
    verticeSet_t heuristicSoltion;

    auto HeurCmp = [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; };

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

    std::cout << ", Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t genHeurDegen(
UncertainGraph &g, double tau, CanSet_t candidate, unsigned int &lowerbound
)
{
    // auto         maxColor = g.color[candidate.back().vertex];
    verticeSet_t heuristicSoltion;

    auto HeurCmp = [&g](CanSetEle a, CanSetEle b) { return a.prob < b.prob; };

    int hTimes    = 0;
    int curHTimes = 0;
    while (!candidate.empty() && curHTimes < 5)
    {
        hTimes++;
        curHTimes++;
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
        if (heuristicSoltion.size() > lowerbound)
        {
            lowerbound = heuristicSoltion.size(); // 这里表示k-core的k
            g.topKTauCore_fast(lowerbound);
            CandCorePrun(candidate, g, lowerbound); // 这里才是clique的大小
            lowerbound++;
            curHTimes = 0;
        }
    }
    std::cout << "Heuristic times:" << hTimes
              << ", Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

static verticeSet_t genHeurColor(
UncertainGraph &g, double tau, CanSet_t candidate, unsigned int &lowerbound
)
{
    // auto         maxColor = g.color[candidate.back().vertex];
    verticeSet_t heuristicSoltion;

    auto HeurCmp = [&g](CanSetEle a, CanSetEle b)
    {
        if (g.color[a.vertex] == g.color[b.vertex]) return a.prob < b.prob;
        else return g.color[a.vertex] > g.color[b.vertex];
    };

    auto gambleCand = candidate;

    int hTimes    = 0;
    int curHTimes = 0;
    while (!candidate.empty() && curHTimes < 3)
    /*&& heuristicSoltion.size() < maxColor)*/
    {
        hTimes++;
        curHTimes++;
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
        if (heuristicSoltion.size() > lowerbound)
        {
            std::cout << "[color] heurSize:" << heuristicSoltion.size()
                      << ", lowerbound:" << lowerbound << "\n";
            lowerbound = heuristicSoltion.size(); // 这里表示k-core的k
            g.topKTauCore_fast(lowerbound);
            CandCorePrun(candidate, g, lowerbound);
            lowerbound++; // 这里才是clique的大小
            curHTimes = 0;
        }
    }

    hTimes++;
    // gamble
    auto HeurCmpG = [&g](CanSetEle a, CanSetEle b)
    {
        if (g.color[a.vertex] == g.color[b.vertex]) return a.prob < b.prob;
        else return g.color[a.vertex] < g.color[b.vertex];
    };
    CandCorePrun(gambleCand, g, lowerbound - 1);
    auto start = gambleCand.back().vertex;
    auto cur   = verticeSet_t{start};
    gambleCand.pop_back();

    gambleCand   = updateCandidate(gambleCand, start, tau, g);
    auto curProb = 1.0;
    while (!gambleCand.empty())
    {
        std::sort(gambleCand.begin(), gambleCand.end(), HeurCmpG);
        auto [v, p] = gambleCand.back();
        // auto v       = it->vertex;
        curProb *= p;
        cur.emplace(v);
        // newCandidate.erase(it);
        gambleCand.pop_back();
        gambleCand = updateCandidate(gambleCand, v, tau / curProb, g);
    }

    if (cur.size() > heuristicSoltion.size())
    {
        heuristicSoltion = std::move(cur);
    }
    if (heuristicSoltion.size() > lowerbound)
    {
        lowerbound = heuristicSoltion.size(); // 这里表示k-core的k
        g.topKTauCore_fast(lowerbound);
        CandCorePrun(candidate, g, lowerbound);
        lowerbound++; // 这里才是clique的大小
        curHTimes = 0;
    }

    std::cout << "Heuristic times:" << hTimes
              << ", Heuristic size:" << heuristicSoltion.size() << "\n";
    return heuristicSoltion;
}

vector<vID_t> searchMaximumKTauClique(
UncertainGraph &g, unsigned int lowerbound, double tau, algoType algotype
)
{
    iteration = 0;
    preStart  = clock();

/*     CanSet_t candidate;
    auto     maxDegreeVertex = g.vertices[0];
    for (auto v : g.vertices)
    {
        //TODO: 这里换topK degree ?
        if (g.getVertexDegree(v) > g.getVertexDegree(maxDegreeVertex))
            maxDegreeVertex = v;
    }
    for (auto &e : g.getVertexNeighbors(maxDegreeVertex))
    {
        candidate.emplace_back(e.v, 1);
    }
    candidate.emplace_back(maxDegreeVertex, 1);
    unsigned int hs1 = genHeurDgre(g, tau, candidate).size();
    candidate.clear();
    lowerbound       = std::max(hs1 + 1, lowerbound); */

    g.topKTauCore(lowerbound - 1, tau);
    verticeSize_reduced = g.vertices.size();
    degenStart          = clock();
    if (verticeSize_reduced < lowerbound)
    {
        BBEnd = clock();
        return {g.V};
    }

    auto degenOrder = g.topKCoreDecomposition(lowerbound - 1, tau, g.vertices);

    // g.coloring(degenOrder);

    HeurDegenStart = clock();
    // TODO: 每次core、truss生成后重新计算candidate
    CanSet_t candidate;
    // for (auto v : degenOrder)
    for (auto it = degenOrder.rbegin();
         it != degenOrder.rend() && g.topkCoreNumber[*it] == g.maxCore; ++it)
    {
        candidate.emplace_back(*it, 1);
    }
    verticeSet_t h;
    // auto h = generateHeuristicSoltion(g, tau, candidate);
    h             = genHeurDegen(g, tau, candidate, lowerbound);
    HeuristicSize = h.size();

    verticeSet_t maximumKTauClique;

    if (HeuristicSize >= maximumKTauClique.size())
    {
        maximumKTauClique = std::move(h);
        // lowerbound        = HeuristicSize + 1;
        // g.topKTauCore_fast(lowerbound - 1);
    }

    colorStart = clock();

    // std::sort(
    // candidate.begin(), candidate.end(),
    // [&g](CanSetEle const a, CanSetEle const b)
    // { return g.color[a.vertex] < g.color[b.vertex]; }
    // );

    // h = generateHeuristicSoltion(g, tau, candidate);
    g.coloring(degenOrder, lowerbound - 1);
    HeurColorStart = clock();
    h              = genHeurColor(g, tau, candidate, lowerbound);
    if (h.size() >= maximumKTauClique.size())
    {
        //     HeuristicSize     = h.size();
        //     lowerbound        = h.size() + 1;
        maximumKTauClique = std::move(h);
        //     g.topKTauCore_fast(lowerbound - 1);
    }

    trussStartTime = clock();

    if (algotype == algoType::truss)
    {
        // g.topKtauTruss(lowerbound - 2, tau);
        g.CTCP(lowerbound, tau);
    }
    else
    {
        for (auto v : g.vertices)
            sort(
            g.edges[v].begin(), g.edges[v].end(),
            [](auto const &a, auto const &b) { return a.v < b.v; }
            );
    }
    verticeSize_beforeBB = g.vertices.size();

    BBStart = clock();

    candidate.clear();
    for (auto v : g.vertices) candidate.emplace_back(v, 1);

    if (g.vertices.size() > 0)
    {
        // TODO: 测试不同的order，找效果最好的
        // std::sort(candidate.begin(), candidate.end(),
        //           [&g](const CanSetEle a, const CanSetEle b)
        //           { return g.color[a.vertex] < g.color[b.vertex]; });

        // branch 中更新candidate的时间占大头，即判断邻居的时间最久
        // 颜色排序虽然可以进行剪枝，但是节省的时间还没有truss最后按概率排序的时间长
        // 因此这里保持按顶点ID排序
        auto bClique = branch({}, 1, std::move(candidate), lowerbound, tau, g);
        // auto bClique = branch_mHelper({}, 1, std::move(candidate),
        // lowerbound, tau, g);
        if (bClique.size() > maximumKTauClique.size())
            maximumKTauClique = std::move(bClique);
    }

    BBEnd = clock();
    return vector<vID_t>(maximumKTauClique.begin(), maximumKTauClique.end());
}
} // namespace GraphNameSpace
