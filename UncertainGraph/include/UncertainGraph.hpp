#pragma once

#include <string_view>
#include <vector>
#include <numeric>

namespace GraphNameSpace
{

struct edgeEle
{
    int    v;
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

    std::vector<std::vector<edgeEle>> edges;

    int V;

    int              maxDegree;
    int              degeneracy;
    std::vector<int> topkTauDegree;
    std::vector<int> topkCoreNumber;
    std::vector<int> color;
    int              answerSize;
    SortBy           sortFlag;
    std::vector<int> vertices;

    UncertainGraph() = default;
    UncertainGraph(int _V, int _maxDegree,
                   std::vector<std::vector<edgeEle>> &&_edges, int answerSize) :
        V(_V), maxDegree(_maxDegree), edges(_edges), answerSize(answerSize),
        sortFlag(SortBy::sortByProbability)
    {
        vertices.resize(V);
        std::iota(vertices.begin(), vertices.end(), 1);
    }

    auto &getVertexNeighbors(int v) { return edges[v]; }

    auto &getVertexNeighbors(int v) const { return edges[v]; }

    /**
     * @brief Get vertex u and v's common neighbors. sortFlag should be
     * sortByVertexID.
     *
     * @param u
     * @param v
     * @return std::vector<edgeEle>
     */
    std::vector<edgeEle> getCommomNeighbors(int u, int v) const;

    /**
     * @brief Get vertex v's top tau degree. edges[v] should be sorted in
     * descending order of probability.
     *
     * @param v
     * @param tau
     * @param deleted
     * @return int
     */
    int topTauDegree(const int v, const double tau,
                     const std::vector<bool> &deleted)
    {
        int  d = 0;
        auto q = 1.0;
        for (auto e : edges[v])
        {
            if (!deleted[e.v])
            {
                q *= e.p;
                if (q < tau)
                    break;
                ++d;
            }
        }
        return d;
    }

    int toptauTriangle(int u, int v, double tau);

    /**
     * @brief
     *
     * @param commonNeighbors Common neighbors are sorted in descending order of
     * probability.
     * @param p
     * @param tau
     * @return int
     */
    int toptauTriangle(std::vector<edgeEle> &commonNeighbors, double p,
                       double tau)
    {
        if (p < tau)
            return 0;
        int count = 0;
        for (auto [_, q] : commonNeighbors)
        {
            p *= q;
            if (p < tau)
                break;
            ++count;
        }
        return count;
    }

    auto getVertexDegree(int v) const { return edges[v].size(); }

    void deleteEdge(int u, int v)
    {
        auto it = isNeighbor(u, v);
        if (it != edges[u].end() && it->p > 0)
            it->p = -(it->p);
        return;
    }

    void deleteEdge(int u, std::vector<edgeEle>::iterator it)
    {
        if (it != edges[u].end())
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
    void topKTauCore(int k, double tau);

    void topKtauTruss(int k, double tau);

    /**
     * @brief
     *
     * @param k
     * @param tau
     * @param vertices
     * @return std::vector<int> degeneracy order
     */
    std::vector<int> topKCoreDecomposition(int k, double tau,
                                           std::vector<int> &vertices);

    //! warning: This function do not define correctly!
    void toDAG(const std::vector<int> &order);

    void coloring(const std::vector<int> &order);

    void inducedByVertice(std::vector<int> &&vertices)
    {
        std::vector<bool> deleted(V, true);
        for (auto v : vertices)
            deleted[v] = false;

        int newMaxDegree = 0;
        for (int i = 1; i < V; ++i)
        {
            // if (deleted[i])
            // {
            //     edges[i].clear();
            // }
            // else
            // {
            int newDegree = 0;
            for (auto &e : edges[i])
            {
                if (!deleted[e.v])
                    edges[i][newDegree++] = std::move(e);
            }
            edges[i].resize(newDegree);
            newMaxDegree = std::max(newMaxDegree, newDegree);
            // }
        }
        maxDegree      = newMaxDegree;
        this->vertices = vertices;
    }

    /**
     * @brief
     *
     * @param v
     * @param u
     * @return vector<edgeEle>::iterator
     * 如果u是v的邻居，则返回u在edges[v]的迭代器；否则返回edges[v].end()
     */
    constexpr std::vector<edgeEle>::iterator isNeighbor(int v, int u) noexcept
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
        isNeighbor(int v, int u) const noexcept
    {
        return const_cast<UncertainGraph *>(this)->isNeighbor(v, u);
    }
};

UncertainGraph readFromFile(std::string_view filename);
void           saveToFile(const UncertainGraph &g, std::string_view filename);

} // namespace GraphNameSpace