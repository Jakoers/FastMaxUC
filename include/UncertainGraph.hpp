#pragma once

#include <string_view>
#include <vector>
#include <numeric>
#include <algorithm>

#include <ctime>

#include <set>
#include <unordered_set>
#include <queue>

#include "utils.hpp"

namespace GraphNameSpace
{

using vID_t = unsigned int;

struct edgeEle
{
    vID_t  v;
    double p;

    bool operator<(edgeEle const &rhs) const noexcept
    {
        return (p == rhs.p) ? v < rhs.v : p > rhs.p;
    }

    bool operator==(edgeEle const &rhs) const noexcept
    {
        return p == rhs.p && v == rhs.v;
    }
};

struct EdgeEle_hash
{
    size_t operator()(edgeEle const &e) const { return std::hash<int>()(e.v); }
};

struct EdgeEle_equal
{
    bool operator()(edgeEle const &lhs, edgeEle const &rhs) const
    {
        return lhs.v == rhs.v;
    }
};

class UncertainGraph
{
    friend UncertainGraph readFromFile(std::string_view filename);
    // friend UncertainGraph readFromFile_b(std::string_view filename);
    friend void saveToFile(UncertainGraph const &g, std::string_view filename);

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

    std::vector<unsigned int> coreColor;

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
        if (it != edges[u].end()) it->p = -(it->p);
        return;
    }

    void inducedByVertice(std::vector<vID_t> &&verticesRemain)
    {
        std::vector<bool> remain(V, false);
        for (auto v : verticesRemain) remain[v] = true;

        // int newMaxDegree = 0;
        for (auto i : verticesRemain)
        {
            std::erase_if(
            edges[i], [&remain](edgeEle const &e) { return !remain[e.v]; });
            // int newDegree = 0;
            // for (auto &e : edges[i])
            // {
            //     if (remain[e.v]) edges[i][newDegree++] = std::move(e);
            // }
            // edges[i].resize(newDegree);
            // newMaxDegree = std::max(newMaxDegree, newDegree);
        }
        // maxDegree      = newMaxDegree;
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
    constexpr std::vector<edgeEle>::iterator isNeighbor(
    vID_t v, vID_t u) noexcept
    {
        // 二分搜索的效果不好
        auto it = edges[v].begin();
        auto e  = edges[v].end();
        while (it != e)
        {
            if (it->v == u) break;
            ++it;
        }

        return it;
    }

    constexpr std::vector<edgeEle>::const_iterator isNeighbor(
    vID_t v, vID_t u) const noexcept
    {
        return const_cast<UncertainGraph *>(this)->isNeighbor(v, u);
    }

    std::vector<edgeEle>::const_iterator isNeighbor_binary(
    vID_t v, vID_t u) const noexcept
    {
        auto it = std::lower_bound(edges[v].begin(), edges[v].end(), u,
        [](edgeEle const &a, vID_t u) { return a.v < u; });

        if (it != edges[v].end() && it->v == u) return it;
        else return edges[v].end();
    }

    /**
     * @brief Get vertex u and v's common neighbors. sortFlag should be
     * sortByVertexID.
     *
     * @param u
     * @param v
     * @return std::vector<edgeEle>
     */
    // std::vector<edgeEle> getCommomNeighbors(vID_t u, vID_t v) const;

    /**
     * @brief Get vertex v's top tau degree. edges[v] should be sorted in
     * descending order of probability.
     *
     * @param v
     * @param tau
     * @param deleted
     * @return std::size_t
     */
    unsigned int topTauDegree(
    vID_t const v, double const tau, std::vector<bool> const &deleted) const
    {
        auto d = 0U;
#ifdef LOGPROB
        auto q = 0.0;
#else
        auto q = 1.0;
#endif
        for (auto [v, p] : edges[v])
        {
            if (deleted[v]) continue;

#ifdef LOGPROB
            q += p;
#else
            q *= p;
#endif
            if (q < tau) break;
            ++d;
        }
        return d;
    }

    std::pair<unsigned int, double> getTopNeighbors(
    vID_t v, double tau, std::vector<bool> const &deleted)
    {
        assert(sortFlag == SortBy::sortByProbability);
        double lowProb = std::numeric_limits<double>::infinity();
        auto   d       = 0U;
#ifdef LOGPROB
        double cur = 0.0;
#else
        double cur = 1.0;
#endif
        for (auto &e : edges[v])
        {
            if (deleted[e.v]) continue;
#ifdef LOGPROB
            cur += e.p;
#else
            cur *= e.p;
#endif
            if (cur < tau) break;
            lowProb = e.p;
            d++;
        }
        return {d, lowProb};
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
    // std::size_t toptauTriangle(
    // std::vector<edgeEle> &commonNeighbors, double p, double tau)
    // {
    //     if (p < tau) return 0;
    //     std::size_t count = 0;
    //     for (auto [_, q] : commonNeighbors)
    //     {
    //         p *= q;
    //         if (p < tau) break;
    //         ++count;
    //     }
    //     return count;
    // }

    // void deleteEdge(vID_t u, vID_t v)
    // {
    //     auto it = isNeighbor(u, v);
    //     if (it != edges[u].end() && it->p > 0) it->p = -(it->p);
    //     return;
    // }

    /**
     * @brief Reduce the graph to (top_k, tau)-core. The edges of the graph need
     * to be sorted in descending order of probability, and topkTauDegree must
     * be computed first.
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
    std::vector<vID_t> topKCoreDecompose(
    unsigned int k, double tau, std::vector<vID_t> &vertices);

    void coloring(std::vector<vID_t> const &order, unsigned int coreNum = 0U);

    //! warning: This function do not define correctly!
    void toDAG(std::vector<int> const &order);

    void CTCP(unsigned int const k, double const tau);

    // auto vertexUpperBound(vID_t v)
    // {
    //     return std::min(this->topkCoreNumber[v] + 1, this->color[v]);
    // }

    unsigned int getEGOGraph(UncertainGraph &subg, vID_t const v,
    double const tau, unsigned int const lowerbound, std::vector<bool> &buff,
    std::vector<bool> const &visited) const;

    // std::vector<vID_t> mapping;

    std::vector<double> probCoff;

    // private:
    explicit UncertainGraph(vID_t V)
    {
        this->V = V;
        this->edges.resize(V);
        this->topkCoreNumber.resize(V);
        this->color.resize(V);
    }
};

UncertainGraph readFromFile(std::string_view filename);
void           saveToFile(UncertainGraph const &g, std::string_view filename);

class subUG
{
public:
    vID_t                             V;
    std::vector<vID_t>                vertices;
    std::vector<double>               maxProb;
    std::vector<std::vector<edgeEle>> edges;
    std::vector<vID_t>                backward;

    std::vector<unsigned int> coreNum;
    std::vector<unsigned int> colorNum;
    std::vector<double>       probCoff;
    unsigned int              maxColor;
    std::vector<bool>         buff;

    // vID_t const maximumV;

    /**
     * @brief Construct a new sub U G object
     *
     * @param V 子图中的最大顶点个数
     * @param maximumV 原图中顶点ID的最大值+1
     * @param probCoff
     */
    explicit subUG(vID_t V, vID_t maximumV, std::vector<double> &&probCoff) :
    V(V), probCoff(probCoff) /*, maximumV(maximumV)*/
    {
        vertices.reserve(V);
        edges.resize(V);
        for (auto &e : edges) e.reserve(V);
        backward.reserve(V);
        coreNum.resize(V);
        colorNum.resize(V);
        buff.assign(V + 1, false); // 多留一个位置，由于标记不存在的点
        foreward
        = std::vector<vID_t>(maximumV, V); // 如果被映射为V，则该点不存在
    }

    unsigned int getSubGraph(vID_t v, UncertainGraph const &g, double tau,
    unsigned int lb, std::vector<bool> const &visited);

    void topKTauCore_fast(std::size_t k)
    {
        std::vector<bool> deleted(V, true);
        std::erase_if(vertices, [&](vID_t v) { return coreNum[v] < k; });
        for (auto v : vertices) deleted[v] = false;
        for (auto &edge : edges)
            std::erase_if(
            edge, [&deleted](edgeEle const &e) { return deleted[e.v]; });
        return;
    }

private:
    std::vector<vID_t>  foreward;
    std::vector<double> edgeStack;
    std::priority_queue<double, std::vector<double>, std::greater<double>>
    topProb;
};

// subUGMatrix

extern Timer EGOtime;
extern Timer getVerticesTime;
extern Timer copyEdgeTime;
extern Timer coPrueTime;
extern Timer UBTime;
extern Timer otherTime;
} // namespace GraphNameSpace
