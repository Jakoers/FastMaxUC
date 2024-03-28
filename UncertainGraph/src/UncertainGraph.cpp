#include "UncertainGraph.hpp"
#include <algorithm>
#include <numeric>
#include <cmath>

#include <queue>

using std::vector;
using std::unordered_set;
using std::sort;
using std::queue;
using std::copy_if;
using std::max_element;
using std::min;

namespace GraphNameSpace
{
UncertainGraph buildFromFile_uncertain(std::istream &is, bool needGenProb)
{
    std::size_t verticesSize;
    std::size_t edgesSize;
    is >> verticesSize >> edgesSize;
    verticeSet_t vertices;
    vertices.reserve(verticesSize);
    edgeSet_t                        edges(verticesSize + 1);
    std::vector<std::vector<double>> proabilities(
        verticesSize + 1, std::vector<double>(verticesSize + 1));
    std::vector<int> degree(verticesSize + 1);

    for (std::size_t _ = 0; _ < edgesSize; _++)
    {
        id_t   u, v;
        double p;
        is >> u >> v >> p;
        if (u == v)
            continue;
        if (needGenProb)
        {
            p = 1 - exp(-p / 2.0);
        }
        edges[u].insert(v);
        edges[v].insert(u);
        proabilities[u][v] = p;
        proabilities[v][u] = p;
        ++degree[v];
        ++degree[u];
    }
    for (id_t i = 1; i <= verticesSize; i++)
    {
        vertices.insert(i);
    }
    return UncertainGraph(std::move(vertices), std::move(edges), verticesSize,
                          std::move(degree), std::move(proabilities));
}

UncertainGraph buildFromFile_uncertain(FILE *f)
{
    std::size_t verticesSize;
    std::size_t edgesSize;
    auto        readCount = fscanf(f, "%zu %zu", &verticesSize, &edgesSize);
    if (readCount != 2)
        return UncertainGraph(0);
    verticeSet_t vertices;
    vertices.reserve(verticesSize);
    edgeSet_t                        edges(verticesSize + 1);
    std::vector<std::vector<double>> proabilities(
        verticesSize + 1, std::vector<double>(verticesSize + 1));
    std::vector<int> degree(verticesSize + 1);

    for (std::size_t _ = 0; _ < edgesSize; _++)
    {
        id_t   u, v;
        double p;
        readCount = fscanf(f, "%zu %zu %lf", &u, &v, &p);
        if (readCount != 3)
            continue;
        if (u == v)
            continue;

        edges[u].insert(v);
        edges[v].insert(u);
        proabilities[u][v] = p;
        proabilities[v][u] = p;
        ++degree[v];
        ++degree[u];
    }
    for (id_t i = 1; i <= verticesSize; i++)
    {
        vertices.insert(i);
    }
    return UncertainGraph(std::move(vertices), std::move(edges), verticesSize,
                          std::move(degree), std::move(proabilities));
}

/**
 * @brief 在最小邻居数k和概率τ的限制下，点v的度数s
 *
 * @param g
 * @param deleted
 * @param v
 * @param k
 * @param tau
 * @return int
 */
static inline int tauDegreeAndDelete(UncertainGraph &g, vector<bool> &deleted,
                                     id_t v, size_t k, double tau)
{
    const auto &neighbours = g.getVertexNeighbors(v);
    if (neighbours.size() < k)
        return {};

    vector<id_t> curNeighbour{};
    for (auto u : neighbours)
    {
        if (!deleted[u])
            curNeighbour.push_back(u);
    }
    if (curNeighbour.size() < k)
        return {};

    sort(curNeighbour.begin(), curNeighbour.end(),
         [&g, &v](id_t a, id_t b) -> bool
         { return g.proabilities[v][a] > g.proabilities[v][b]; });

    auto topk_1 = 1.0;
    auto it     = curNeighbour.begin();
    for (int i = k - 2; i >= 0; i--)
    {
        topk_1 *= g.proabilities[v][*it];
        it++;
    }
    auto p     = topk_1;
    auto count = k - 1;
    for (; it != curNeighbour.end(); ++it)
    {
        p *= g.proabilities[v][*it];
        if (p < tau)
            break;
        count++;
    }

    auto target = tau / topk_1;
    for (; it != curNeighbour.end(); ++it)
    {
        if (g.getEdgeProbability(v, *it) < target)
            g.deleteEdge(v, *it);
    }

    return count;
}

static inline int tauDegree(UncertainGraph &g, vector<bool> &deleted, id_t v,
                            double tau)
{
    const auto &neighbours = g.getVertexNeighbors(v);

    vector<id_t> curNeighbour{};
    for (auto u : neighbours)
    {
        if (!deleted[u])
            curNeighbour.push_back(u);
    }

    sort(curNeighbour.begin(), curNeighbour.end(),
         [&g, &v](id_t a, id_t b) -> bool
         { return g.proabilities[v][a] > g.proabilities[v][b]; });

    auto count = 0;
    auto p     = 1.0;
    for (auto u : curNeighbour)
    {
        p *= g.proabilities[v][u];
        if (p < tau)
            break;
        count++;
    }
    return count;
}

static void deleteLowProbabilityEdges(UncertainGraph &g, id_t v,
                                      std::vector<id_t> &d, size_t k,
                                      double eta)
{
    auto p = 1.0;
    for (auto i = 0; i < k - 1; i++)
    {
        p *= g.proabilities[v][d[i]];
    }
    p = eta / p;
    for (auto i = k; i < d.size(); i++)
    {
        if (p > g.proabilities[v][d[i]])
        {
            auto j = i;
            for (; j < d.size(); j++)
            {
                g.deleteEdge(v, d[j]);
            }
            d.resize(i);
            break;
        }
    }
}

UncertainGraph &UncertainGraph::toTopkTauCore(size_t k, double eta)
{
    topk_tau_core_degree = vector<int>(verticesSize + 1, 0);
    vector<bool> deleted(verticesSize + 1, false);
    queue<id_t>  deleteList;

    for (auto v : vertices)
    {
        auto d = tauDegree(*this, deleted, v, eta);
        if (d < k)
        {
            deleted[v] = true;
            deleteList.push(v);
        }
        else
            topk_tau_core_degree[v] = d;
    }

    while (!deleteList.empty())
    {
        auto v = deleteList.back();
        deleteList.pop();
        for (auto u : getVertexNeighbors(v))
        {
            if (deleted[u])
                continue;
            auto d = tauDegree(*this, deleted, u, eta);
            if (d < k)
            {
                deleted[u] = true;
                deleteList.push(u);
                topk_tau_core_degree[u] = 0;
            }
            topk_tau_core_degree[u] = d;
        }
    }

    verticeSet_t topk;
    copy_if(vertices.begin(), vertices.end(), std::inserter(topk, topk.begin()),
            [&deleted](auto v) { return !deleted[v]; });
    degeneracy =
        *max_element(topk_tau_core_degree.begin(), topk_tau_core_degree.end());
    induceByVertices(topk);
    return *this;
}

vector<id_t> getDegeneracyOrder(UncertainGraph &g, double tau)
{
    vector<vector<id_t>> decompsitionOrder(g.degeneracy + 1);
    vector<id_t>         position(g.verticesSize + 1);
    auto                 tempDegree = g.topk_tau_core_degree;
    vector<bool>         deleted(g.verticesSize + 1, true);
    g.topk_tau_core_number.resize(g.verticesSize + 1);
    for (auto v : g.vertices)
    {
        auto d     = g.topk_tau_core_degree[v];
        position[v] = decompsitionOrder[d].size();
        decompsitionOrder[d].emplace_back(v);
        if (d > 0)
            deleted[v] = false;
    }

    vector<id_t> degeneracyOrder{};
    int          core_num = 1;
    while (core_num <= g.degeneracy)
    {
        if (decompsitionOrder[core_num].empty())
        {
            ++core_num;
            continue;
        }
        auto v = decompsitionOrder[core_num].back();
        degeneracyOrder.emplace_back(v);
        g.topk_tau_core_number[v] = core_num;
        decompsitionOrder[core_num].pop_back();
        deleted[v]    = true;
        tempDegree[v] = -1;
        for (auto u : g.getVertexNeighbors(v))
        {
            if (deleted[u])
                continue;
            auto  newDegree = std::max(core_num, tauDegree(g, deleted, u, tau));
            auto &d         = tempDegree[u];
            if (newDegree != d)
            {
                auto w = decompsitionOrder[d].back();
                position[w]=position[u];
                std::swap(
                    decompsitionOrder[d][position[u]],
                    decompsitionOrder[d][decompsitionOrder[d].size() - 1]);
                decompsitionOrder[d].pop_back();
                position[u] = decompsitionOrder[newDegree].size();
                decompsitionOrder[newDegree].emplace_back(u);
                d        = newDegree;
                // core_num = min(core_num, d);
            }
        }
    }

    return degeneracyOrder;
}

std::vector<int> &getColor(UncertainGraph    &g,
                           std::vector<id_t> &degeneracyOrder)
{
    g.color     = vector<int>(g.verticesSize + 1, 0);
    auto &color = g.color;
    for (auto it = degeneracyOrder.crbegin(); it != degeneracyOrder.crend();
         ++it)
    {
        auto               v = *it;
        unordered_set<int> curColor{};
        for (auto u : g.getVertexNeighbors(v))
        {
            if (color[u] == 0)
                continue;
            curColor.insert(color[u]);
        }

        auto low = 1;
        while (curColor.find(low) != curColor.end())
            low++;
        color[v] = low;
    }
    return color;
}

} // namespace GraphNameSpace