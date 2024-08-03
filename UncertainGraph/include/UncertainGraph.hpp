#pragma once

#include <string_view>
#include <vector>
#include <numeric>
#include <algorithm>

namespace GraphNameSpace
{

using vID_t = unsigned int;

struct edgeEle
{
    vID_t  v;
    double p;

    bool operator<(const edgeEle &rhs) const noexcept
    {
        return (p == rhs.p) ? v < rhs.v : p > rhs.p;
    }

    bool operator==(const edgeEle &rhs) const noexcept
    {
        return p == rhs.p && v == rhs.v;
    }
};

struct EdgeEle_hash
{
    size_t operator()(const edgeEle &e) const { return std::hash<int>()(e.v); }
};

struct EdgeEle_equal
{
    bool operator()(const edgeEle &lhs, const edgeEle &rhs) const
    {
        return lhs.v == rhs.v;
    }
};

class UncertainGraph
{
    friend UncertainGraph readFromFile(std::string_view filename);
    // friend UncertainGraph readFromFile_b(std::string_view filename);
    friend void saveToFile(const UncertainGraph &g, std::string_view filename);

public:
    enum class SortBy
    {
        sortByProbability,
        sortByVertexID
    };

    vID_t        V;
    unsigned int maxDegree;

    std::vector<std::vector<edgeEle>> edges;

    int                answerSize;
    SortBy             sortFlag;
    std::vector<vID_t> vertices;

    std::vector<unsigned int> topkTauDegree;
    std::vector<unsigned int> topkCoreNumber;
    unsigned int              degeneracy;
    std::vector<unsigned int> color;
    unsigned int              maxCore;
    unsigned int              maxColor;

    UncertainGraph() = delete;
    UncertainGraph(vID_t _V, unsigned int _maxDegree,
                   std::vector<std::vector<edgeEle>> &&_edges, int answerSize) :
        V(_V), maxDegree(_maxDegree), edges(_edges), answerSize(answerSize),
        sortFlag(SortBy::sortByProbability)
    {
        vertices.resize(V - 1);
        std::iota(vertices.begin(), vertices.end(), 1U);
        topkCoreNumber.resize(0);
    }

    auto getVertexDegree(vID_t v) const { return edges[v].size(); }

    auto &getVertexNeighbors(vID_t v) { return edges[v]; }

    auto &getVertexNeighbors(vID_t v) const { return edges[v]; }

    void deleteEdge(vID_t u, std::vector<edgeEle>::iterator it)
    {
        if (it != edges[u].end())
            it->p = -(it->p);
        return;
    }

    void inducedByVertice(std::vector<vID_t> &&verticesRemain)
    {
        std::vector<bool> remain(V, false);
        for (auto v : verticesRemain)
            remain[v] = true;

        int newMaxDegree = 0;
        for (auto i : verticesRemain)
        {
            int newDegree = 0;
            for (auto &e : edges[i])
            {
                if (remain[e.v])
                    edges[i][newDegree++] = std::move(e);
            }
            edges[i].resize(newDegree);
            newMaxDegree = std::max(newMaxDegree, newDegree);
        }
        maxDegree      = newMaxDegree;
        this->vertices = verticesRemain;
    }

    /**
     * @brief
     *
     * @param v
     * @param u
     * @return vector<edgeEle>::iterator
     * 如果u是v的邻居，则返回u在edges[v]的迭代器；否则返回edges[v].end()
     */
    constexpr std::vector<edgeEle>::iterator isNeighbor(vID_t v,
                                                        vID_t u) noexcept
    {
        // 二分搜索的效果不好
        auto it = edges[v].begin();
        auto e  = edges[v].end();
        while (it != e)
        {
            if (it->v == u)
                break;
            ++it;
        }

        return it;
    }

    constexpr std::vector<edgeEle>::const_iterator
        isNeighbor(vID_t v, vID_t u) const noexcept
    {
        return const_cast<UncertainGraph *>(this)->isNeighbor(v, u);
    }

    std::vector<edgeEle>::const_iterator
        isNeighbor_binary(vID_t v, vID_t u) const noexcept
    {
        auto it =
            std::lower_bound(edges[v].begin(), edges[v].end(), u,
                             [](const edgeEle &a, vID_t u) { return a.v < u; });

        if (it != edges[v].end() && it->v == u)
            return it;
        else
            return edges[v].end();
    }

    /**
     * @brief Get vertex u and v's common neighbors. sortFlag should be
     * sortByVertexID.
     *
     * @param u
     * @param v
     * @return std::vector<edgeEle>
     */
    std::vector<edgeEle> getCommomNeighbors(vID_t u, vID_t v) const;

    /**
     * @brief Get vertex v's top tau degree. edges[v] should be sorted in
     * descending order of probability.
     *
     * @param v
     * @param tau
     * @param deleted
     * @return std::size_t
     */
    unsigned int topTauDegree(const vID_t v, const double tau,
                              const std::vector<bool> &deleted)
    {
        unsigned int d = 0;
        auto         q = 1.0;
        for (auto [v, p] : edges[v])
        {
            if (!deleted[v])
            {
                q *= p;
                if (q < tau)
                    break;
                ++d;
            }
        }
        return d;
    }

    /**
     * @brief
     *
     * @param commonNeighbors Common neighbors are sorted in descending order of
     * probability.
     * @param p
     * @param tau
     * @return std::size_t
     */
    std::size_t toptauTriangle(std::vector<edgeEle> &commonNeighbors, double p,
                               double tau)
    {
        if (p < tau)
            return 0;
        std::size_t count = 0;
        for (auto [_, q] : commonNeighbors)
        {
            p *= q;
            if (p < tau)
                break;
            ++count;
        }
        return count;
    }

    void deleteEdge(vID_t u, vID_t v)
    {
        auto it = isNeighbor(u, v);
        if (it != edges[u].end() && it->p > 0)
            it->p = -(it->p);
        return;
    }

    /**
     * @brief Reduce the graph to (top_k, tau)-core. The edges of the graph need
     * to be sorted in descending order of probability.
     *
     * @param k
     * @param tau
     * @return std::vector<int>
     */
    void topKTauCore(std::size_t k, double tau);

    void topKTauCore_fast(std::size_t k);

    void topKtauTruss(std::size_t k, double tau);

    /**
     * @brief
     *
     * @param k
     * @param tau
     * @param vertices
     * @return std::vector<vID_t> degeneracy order
     */
    std::vector<vID_t> topKCoreDecomposition(unsigned int k, double tau,
                                             std::vector<vID_t> &vertices);

    void coloring(const std::vector<vID_t> &order);

    //! warning: This function do not define correctly!
    void toDAG(const std::vector<int> &order);

    void CTCP(const unsigned int k, const double tau);

    auto vertexUpperBound(vID_t v)
    {
        return std::min(this->topkCoreNumber[v] + 1, this->color[v]);
    }
};

UncertainGraph readFromFile(std::string_view filename);
void           saveToFile(const UncertainGraph &g, std::string_view filename);

} // namespace GraphNameSpace